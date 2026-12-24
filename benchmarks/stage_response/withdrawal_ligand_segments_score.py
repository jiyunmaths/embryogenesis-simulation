"""Compare partial replays with both uninterrupted endpoints in matched cells."""
from collections import Counter
import csv
import json

import numpy as np

from benchmarks.stage_response import withdrawal_ligand_segments as s
from benchmarks.stage_response.fresh_reverse_pulse_score import classify,OUTCOMES
from benchmarks.stage_response.withdrawal_ligand_swap_score import returns


def write_csv(path,rows):
    with path.open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_rows(origin,clock,method,style):
    rows=[]; ncontrols=0; mismatches=Counter(); ids_seen=set()
    tag=s.parent.PARENTS[origin][2]
    for path in sorted(s.OUT.glob(f"{origin}_{style}_{clock}_{method}_*.npz")):
        with np.load(path) as z:
            ids,c=z["histories"],z["targets"]
            pairs=set(zip(ids.tolist(),c.tolist()))
            assert len(pairs)==len(c) and not pairs.intersection(ids_seen)
            ids_seen.update(pairs)
            cls,drift,ends=z["classes"],z["drift"],z["ends"]
            native,nrate=z["native"],z["native_drift"]
            assert np.array_equal(s.parent.nf.activity_bands(ends[...,0],ends[...,1],s.p.BOUNDS),cls[list(s.HORIZONS)])
            calc=s.parent.target_rhs(ends,z["end_signal"][:,:,None,:])
            assert np.max(abs(np.max(abs(calc/s.p.BOUNDS),axis=-1)-drift))<1e-12
            if style=="sharp":
                # All donor-continuation arms from the same prefix share its full state at the join.
                xcut=z["splice_states"]
                for idx,(a,b,hour) in enumerate(s.SCHEDULES[2:],2):
                    pos=s.SPLITS.index(hour)
                    if np.max(abs(xcut[pos,:,:,a]-xcut[pos,:,:,idx])/s.p.BOUNDS)>1e-8:
                        raise ValueError("Prefix state differs between paired branches")
            for j,h in enumerate(s.HORIZONS):
                ref=classify(native[h-24:h+1],nrate[j])
                out=classify(cls[h-24:h+1],drift[j])
                first=returns(cls[:h+1],tag)
                valid=(ref[:,0]!=ref[:,1])&(ref<4).all(1)&(out[:,:,:2]==ref[:,None,:]).all(axis=(1,2))
                ncontrols+=len(c)*4
                mismatches[h]+=int((out[:,:,:2]!=ref[:,None,:]).sum())
                for recipient in range(2):
                    own=ref[:,recipient]; donor=ref[:,1-recipient]
                    for idx,(a,b,cut) in enumerate(s.SCHEDULES[2:],2):
                        condition="late" if a==recipient else "early"
                        for k,hist in enumerate(ids):
                            value=int(out[k,recipient,idx])
                            if not valid[k]:
                                relation="references_unqualified"
                            elif value>=4:
                                relation="unresolved"
                            elif value==donor[k]:
                                relation="full_swap"
                            elif value==own[k]:
                                relation="own"
                            else:
                                relation="third_state"
                            rows.append(dict(origin=origin,history=int(hist),cell=int(c[k]),recipient=s.parent.CONTEXT[recipient],
                                split=cut,swap=condition,horizon=h,reference_eligible=int(valid[k]),
                                own=OUTCOMES[own[k]],full_swap=OUTCOMES[donor[k]],outcome=OUTCOMES[value],
                                relation=relation,first_origin_return=int(first[k,recipient,idx])))
    count=235 if origin=="NANOG" else s.parent.low.COUNTS[clock]
    assert len(rows)==count*len(s.SPLITS)*4*3 and len(ids_seen)==count
    return rows,dict(control_rows=ncontrols,control_disagreements=dict(mismatches))


def group_key(row):
    return row["origin"],row["horizon"],row["recipient"],row["split"],row["swap"]


def summarize(rows):
    from itertools import groupby
    metrics=[]; by_prep=[]
    for group,items in groupby(sorted(rows,key=group_key),group_key):
        origin,h,recipient,cut,swap=group
        data=list(items)
        rel=Counter(r["relation"] for r in data)
        hist=[]
        for h_id,subset in groupby(sorted(data,key=lambda r:r["history"]),lambda r:r["history"]):
            subset=list(subset); freqs=Counter(r["relation"] for r in subset)
            valid=sum(r["reference_eligible"] for r in subset)
            hist.append(dict(origin=origin,horizon=h,recipient=recipient,split=cut,swap=swap,
                      history=h_id,targets=len(subset),qualified=valid,donor_matches=freqs["full_swap"],
                      settled_changes=freqs["full_swap"]+freqs["third_state"]))
        by_prep.extend(hist)
        metrics.append(dict(origin=origin,horizon=h,recipient=recipient,split=cut,swap=swap,targets=len(data),
            qualified=sum(r["reference_eligible"] for r in data),histories=len(hist),full_swap=rel["full_swap"],
            changed=rel["full_swap"]+rel["third_state"],stayed_own=rel["own"],third=rel["third_state"],
            unresolved=rel["unresolved"],endpoints=dict(Counter(r["outcome"] for r in data)),
            any_origin_return=sum(r["first_origin_return"]>=0 for r in data),
            preparations_any_full_swap=sum(r["donor_matches"]>0 for r in hist),
            preparations_all_full_swap=sum(r["donor_matches"]==r["targets"] for r in hist),
            preparations_any_change=sum(r["settled_changes"]>0 for r in hist),
            preparations_all_change=sum(r["settled_changes"]==r["targets"] for r in hist),
            mean_prep_fraction_full_swap=float(np.mean([r["donor_matches"]/r["qualified"] for r in hist if r["qualified"]])) if any(r["qualified"] for r in hist) else None))
    return metrics,by_prep


def compare(left,right):
    def index(rows):
        return {(r["horizon"],r["history"],r["cell"],r["recipient"],r["split"],r["swap"]):r for r in rows}
    a,b=index(left),index(right)
    common=a.keys()&b.keys()
    out={}
    for h in s.HORIZONS:
        keys=[k for k in common if k[0]==h]
        out[h]=dict(matched=len(keys),left_only=sum(k[0]==h for k in a.keys()-common),
               right_only=sum(k[0]==h for k in b.keys()-common),
               outcome_disagreements=sum(a[k]["outcome"]!=b[k]["outcome"] for k in keys),
               return_hour_disagreements=sum(a[k]["first_origin_return"]!=b[k]["first_origin_return"] for k in keys),
               relation_disagreements=sum(a[k]["relation"]!=b[k]["relation"] for k in keys))
    return out


def main():
    s.verify()
    manifest=s.OUT/"run.json"
    run=json.loads(manifest.read_text())
    assert run["registration"]==s.p.digest(s.PIN) and len(run["hashes"])==50
    assert all(s.p.digest(s.OUT/f)==digest for f,digest in run["hashes"].items())
    target=[]; histories=[]; metrics={}; checks={}; comps={}
    for origin in s.parent.PARENTS:
        data={}
        for clock in s.p.LEVELS:
            for method in s.cohort.METHODS:
                key=f"{origin}_{clock}_{method}_sharp"
                r,checks[key]=read_rows(origin,clock,method,"sharp")
                data[clock,method]=r
                metrics[key],preps=summarize(r)
                if clock=="fine" and method=="DOP853":
                    target.extend(r);histories.extend(preps)
            comps[f"{origin}_{clock}_solvers"]=compare(data[clock,"DOP853"],data[clock,"RK45"])
        comps[f"{origin}_formation_timesteps"]=compare(data["fine","DOP853"],data["coarse","DOP853"])
        key=f"{origin}_fine_DOP853_smooth"
        r,checks[key]=read_rows(origin,"fine","DOP853","smooth")
        metrics[key],_=summarize(r)
        comps[f"{origin}_sharp_vs_smooth"]=compare(data["fine","DOP853"],r)
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    write_csv(s.REVIEW/"targets.csv",target);write_csv(s.REVIEW/"preparations.csv",histories)
    s.p.write_json(s.REVIEW/"assessment.json",dict(results=metrics,controls=checks,comparisons=comps,
                                                    manifest_sha256=s.p.digest(manifest)))


if __name__=="__main__":
    main()
