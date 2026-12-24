"""Score marker retention and both timing origins in the frozen target cohorts."""
from collections import Counter
import csv

import numpy as np

from benchmarks.stage_response import gata6_feedback_ramp as s
from benchmarks.stage_response.handoff_ligand_clamp_score import LABELS


def summarize_hours(values):
    good=values[values>=0]
    return dict(measured=len(good),censored=len(values)-len(good),range=[int(good.min()),int(good.max())] if len(good) else None,
                median=float(np.median(good)) if len(good) else None)


def first(mask):
    return np.where(mask.any(axis=0),mask.argmax(axis=0),-1)


def score(panel,duration):
    with np.load(s.OUT/f"{panel}_{duration}.npz") as z:
        x,ids,cells,f,anchor,prefix,chosen,hours=(z[k] for k in (
            "state","histories","targets","ligand","anchor","prior_bands","tagged","hours"))
        abrupt_error=float(z["abrupt_error"]) if duration==0 else None
    assert np.array_equal(hours,np.arange(duration+s.FOLLOW+1))
    rate=np.empty_like(x)
    for i in range(0,len(x),120):
        block=slice(i,i+120)
        g=s.gain(hours[block],duration)[:,None,None]
        rate[block]=s.feedback.rates(x[block],f[:,None],g,anchor)/s.p.BOUNDS
    assert np.isfinite(rate).all()
    bands=s.abrupt.labels(x)
    dp=(bands==2).all(axis=2)
    events,ok=s.abrupt.events(x,rate,prefix)
    final,settled=events["final"],events["settled_final"]
    elapsed=np.where(settled<0,-1,np.maximum(0,settled-duration))
    marker=(bands==final[None,:,None]).all(axis=2)
    entry=s.abrupt.persistent_hour(marker)
    leave=first(~dp)
    # Reconstruct the qualification independently, using the original endpoint scorer
    # at each hourly reading and the already observed marker history at ramp onset.
    history=np.concatenate((prefix,bands))
    final_ok=np.empty_like(ok)
    for i in range(len(x)):
        classified=s.abrupt.classify(history[i:i+s.abrupt.WINDOW],abs(rate[i]).max(axis=-1))
        assert np.array_equal((classified==2).all(axis=1),ok[i])
        final_ok[i]=(classified==final[:,None]).all(axis=1)&(final<=3)
    assert np.array_equal(s.abrupt.persistent_hour(final_ok),settled)
    assert np.array_equal(s.abrupt.persistent_hour(final_ok[duration:]),elapsed)
    rows=[]
    marked=set()
    for j,(h,c) in enumerate(zip(ids,cells,strict=True)):
        rows.append(dict(panel=panel,duration_h=duration,history=int(h),cell=int(c),abrupt_switcher=bool(chosen[j]),
                    final=LABELS[final[j]],continuous_dp=bool(dp[:,j].all()),post_full_continuous_dp=bool(dp[duration:,j].all()),
                    first_left_dp=int(leave[j]),lasting_final_band_from_start=int(entry[j]),
                    settled_from_start=int(settled[j]),wait_after_full=int(elapsed[j])))
        if chosen[j]:
            marked.add((int(h),int(c)))
    assert marked=={tuple(pair) for pair in s.read(s.PIN)["tagged"]}
    subsets={}
    preps=[]
    for name,mask in (("prior_switchers",chosen),("prior_retainers",~chosen)):
        unique=np.unique(ids[mask])
        selected_dp=(final==2)
        preps_ok=0
        for h in unique:
            members=mask&(ids==h)
            target_times=settled[members]
            preps_ok+=int(selected_dp[members].all())
            preps.append(dict(panel=panel,duration_h=duration,cohort=name,history=int(h),targets=int(members.sum()),
                         final_dp=int(selected_dp[members].sum()),continuous_dp=int(dp[:,members].all(axis=0).sum()),
                         last_final_state_from_start=int(target_times.max()) if target_times.min()>=0 else -1,
                         last_wait_after_full=int(elapsed[members].max()) if target_times.min()>=0 else -1))
        groups={}
        for code in np.unique(final[mask]):
            m=mask&(final==code)
            groups[LABELS[code]]=dict(targets=int(m.sum()),histories=np.unique(ids[m]).tolist(),
                                 marker_entry_from_start=summarize_hours(entry[m]),
                                 settlement_from_start=summarize_hours(settled[m]),wait_after_full=summarize_hours(elapsed[m]))
        subsets[name]=dict(targets=int(mask.sum()),histories=len(unique),all_dp_histories=preps_ok,
                   final_endpoints=dict(Counter(LABELS[n] for n in final[mask])),
                   continuous_dp=int(dp[:,mask].all(axis=0).sum()),
                   post_full_continuous_dp=int(dp[duration:,mask].all(axis=0).sum()),
                   dp_at_full=int(dp[duration,mask].sum()),left_during_ramp=int(np.sum((leave[mask]>=0)&(leave[mask]<=duration))),
                   settled_by_full=int(np.sum((settled[mask]>=0)&(settled[mask]<=duration))),
                   exit_among_leavers=summarize_hours(leave[mask&(leave>=0)]),
                   settled_from_start=summarize_hours(settled[mask]),wait_after_full=summarize_hours(elapsed[mask]),
                   by_final_state=groups)
    if duration==0:
        assert subsets["prior_switchers"]["final_endpoints"]=={"NANOG":27}
        assert subsets["prior_retainers"]["final_endpoints"]=={"double_positive":208}
        subsets["abrupt_max_normalized_difference"]=abrupt_error
    if panel=="rk45":
        with np.load(s.OUT/f"fine_{duration}.npz") as z:
            assert np.array_equal(z["histories"],ids) and np.array_equal(z["targets"],cells)
            other=z["state"]
            subsets["independent_hourly_bands_different"]=int(np.sum(bands!=s.abrupt.labels(other)))
            subsets["independent_max_normalized_trace_difference"]=float(np.max(abs(x-other)/s.p.BOUNDS))
    return subsets,rows,preps


def table(name,rows):
    with (s.REVIEW/name).open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    s.verify()
    run=s.read(s.OUT/"run.json")
    assert run["registration"]==s.p.digest(s.PIN)
    assert set(run["hashes"])=={f"{p}_{d}.npz" for p in s.PANELS for d in s.DURATIONS}
    for name in run["hashes"]:
        s.feedback.clamp.base.checked_source(s.OUT/name,run["hashes"])
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    output,targets,preps,reference={},{},[],{}
    for panel in s.PANELS:
        output[panel]={}
        for duration in s.DURATIONS:
            metrics,rows,per_prep=score(panel,duration)
            current={(r["history"],r["cell"]):r for r in rows}
            if panel=="fine":
                reference[duration]=current
            else:
                previous=reference[duration]
                assert previous.keys()==current.keys()
                checks={}
                for group in (True,False):
                    pairs=[(r,previous[k]) for k,r in current.items() if r["abrupt_switcher"]==group]
                    delta=[a["settled_from_start"]-b["settled_from_start"] for a,b in pairs
                           if min(a["settled_from_start"],b["settled_from_start"])>=0]
                    checks[str(group)]=dict(final_disagreements=sum(a["final"]!=b["final"] for a,b in pairs),
                                    continuous_dp_disagreements=sum(a["continuous_dp"]!=b["continuous_dp"] for a,b in pairs),
                                    settling_disagreements=sum(a["settled_from_start"]!=b["settled_from_start"] for a,b in pairs),
                                    settled_delta_range=[min(delta),max(delta)] if delta else None)
                metrics["comparison_to_fine"]=checks
            output[panel][str(duration)]=metrics
            targets[panel,duration]=rows
            preps.extend(per_prep)
    table("targets.csv",[r for batch in targets.values() for r in batch])
    table("preparations.csv",preps)
    s.p.write_json(s.REVIEW/"assessment.json",output)


if __name__=="__main__":
    main()
