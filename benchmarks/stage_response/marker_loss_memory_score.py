"""Diagnose hourly exits, conditional noise vulnerability, and paired pulse outcomes."""
import argparse
import csv
from collections import Counter
from itertools import groupby

import numpy as np
from scipy.stats import spearmanr

from benchmarks.stage_response import marker_loss_memory as E

B,D,W,S=E.B,E.D,E.W,E.S
LABEL=D.P.CLASSES
TRIALLEVEL=B.T.R.LEVELS


def write(name,rows):
    D.csv_write(E.REVIEW/name,rows)


def bounds(band):
    return (1,0) if band==0 else (0,1)


def runs(mask):
    return [(indices[0],indices[-1]) for value,items in groupby(enumerate(mask),key=lambda x:bool(x[1]))
            if value and (indices:=[k for k,_ in items])]


def ever_opposite(cl,band):
    return any(b-a>=4 for a,b in runs(cl==1-band))


def diagnose():
    E.verify()
    E.REVIEW.mkdir(parents=True,exist_ok=True)
    excursions,cellrows,paths,trigger_rows=[],[],[],[]
    for lv,level in enumerate(TRIALLEVEL):
        for arm,trace in E.paths(lv).items():
            classes=D.P.classify(trace)
            norm=trace[...,:2]/S.BOUNDS[:2]
            for h in E.CASES:
                for c in W.CELLS:
                    series=classes[:,h,c]
                    for t,(g,n) in enumerate(norm[:,h,c]):
                        paths.append(dict(level=level,arm=arm,history=h,cell=int(c),hour=t,
                                          g=float(g),n=float(n),band=LABEL[series[t]]))
                    band=int(series[0])
                    if band>1:
                        continue
                    own,opp=bounds(band)
                    siblings=classes[:,h]==band
                    survivors=np.logical_and.accumulate(siblings,axis=0)
                    failure=np.flatnonzero(survivors.sum(axis=1)<2)
                    failed=int(failure[0]) if len(failure) else -1
                    trigger=failed>0 and survivors[failed-1,c] and not survivors[failed,c]
                    xy=norm[:,h,c]
                    all_runs=runs(series!=band)
                    cell=dict(level=level,arm=arm,history=h,cell=int(c),origin=LABEL[band],
                        first_exit=int(all_runs[0][0]) if all_runs else -1,band_at_96=LABEL[series[-1]],
                        stayed_to_48=int(survivors[48,c]),trigger_hour=failed if trigger else -1,
                        opposite_ever_5=int(ever_opposite(series,band)),opposite_final5=int((series[-5:]==1-band).all()),
                        opposite_final25=int((series[-25:]==1-band).all()),excursions=len(all_runs))
                    cellrows.append(cell)
                    for a,b in all_runs:
                        window=xy[a:b+1]
                        def errs(z):
                            return np.maximum(.8-z[...,own],0),np.maximum(z[...,opp]-.1,0)
                        dl,ex=errs(window)
                        row=dict(level=level,arm=arm,history=h,cell=int(c),origin=LABEL[band],start=a,last_out=b,
                            outside_reads=b-a+1,return_hour=b+1 if b<96 else -1,
                            kind="censored" if b==96 else "brief" if b-a<2 else "prolonged",
                            first_own_deficit=float(dl[0]),first_opposing_excess=float(ex[0]),
                            max_own_deficit=float(dl.max()),max_opposing_excess=float(ex.max()),
                            opposite_reads=int((series[a:b+1]==1-band).sum()),opposite_5=int(ever_opposite(series[a:b+1],band)),
                            group_trigger=int(trigger and a==failed))
                        excursions.append(row)
                        if row["group_trigger"]:
                            trigger_rows.append(row)
    for filename,rows in (("cell_trajectories.csv",paths),("excursions.csv",excursions),
                          ("diagnosed_cells.csv",cellrows),("triggers.csv",trigger_rows)):
        write(filename,rows)
    return trigger_rows


def checked(name,manifest):
    path=E.OUT/f"{name}.npz"
    assert S.sha(path)==manifest["cases"][name]["sha256"]
    return np.load(path)


def risk(triggers,manifest):
    summaries,cellrows,historyrows,tagrows,refinement={},{},[],[],{}
    panels=[]
    member_panels=[]
    for lv,level in enumerate(TRIALLEVEL):
        prefix,_,_,eligible=B.parent(lv)
        trigger_tags=[r for r in triggers if r["level"]==level and r["arm"]=="staged"]
        ok_all=[]; member_all=[]
        for rep in range(-2,E.NREP):
            with checked(f"noise_{rep}_{level}",manifest) as f:
                tail=f["states"]
                np.testing.assert_array_equal(tail[0],prefix[48])
                np.testing.assert_array_equal(f["hours"],np.arange(48,97))
                cls=D.P.classify(tail)
            mask=np.stack([cls==i for i in (0,1)],axis=-1)
            retained=eligible & np.logical_and.accumulate(mask,axis=0)
            independent=eligible & mask.all(axis=0)
            np.testing.assert_array_equal(retained[-1],independent)
            passed=retained.sum(axis=2)>=2
            joint=passed[-1].all(axis=-1)
            if rep==-2:
                np.testing.assert_array_equal(tail,E.paths(lv)["staged"][48:])
                assert set(W.HISTORIES[~joint])==set(E.CASES)
            ok_all.append(joint); member_all.append(retained[-1])
            for h in W.HISTORIES:
                historyrows.append(dict(level=level,rep=rep,history=int(h),index=int(h in E.CASES),
                                        NANOG=int(passed[-1,h,0]),GATA6=int(passed[-1,h,1]),both=int(joint[h])))
            for tag in trigger_tags:
                h,c,band=tag["history"],tag["cell"],LABEL.index(tag["origin"])
                left=np.flatnonzero(~retained[:,h,c,band])
                fail=np.flatnonzero(~passed[:,h,band])
                tagrows.append(dict(level=level,rep=rep,history=h,cell=c,origin=LABEL[band],
                    exit_hour=48+int(left[0]) if len(left) else -1,
                    group_failure=bool(len(fail)),same_trigger=bool(len(left) and len(fail) and left[0]==fail[0]),
                    opposite_5=ever_opposite(cls[:,h,c],band),final=LABEL[cls[-1,h,c]]))
        ok=np.array(ok_all); mem=np.array(member_all)
        panels.append(ok); member_panels.append(mem)
        index=np.isin(W.HISTORIES,E.CASES)
        summary=dict(exact=int(ok[0].sum()),noise_free=int(ok[1].sum()),
                     fresh_pass_by_rep=ok[2:].sum(axis=1).tolist(),history_failures=(~ok[2:]).sum(axis=0).tolist(),
                     index_failures=int((~ok[2:,index]).sum()),control_failures=int((~ok[2:,~index]).sum()))
        rows=[]; corrs={}
        for i,label in enumerate(LABEL[:2]):
            start=eligible[...,i]
            fresh=(~mem[2:,...,i])
            first=fresh[:E.NREP//2].mean(axis=0)[start]
            last=fresh[E.NREP//2:].mean(axis=0)[start]
            corrs[label]=float(spearmanr(first,last).statistic)
            for h,c in zip(*np.where(start)):
                rows.append(dict(level=level,history=int(h),cell=int(c),origin=label,
                                 archive_exit=int(not mem[0,h,c,i]),no_noise_exit=int(not mem[1,h,c,i]),
                                 fresh_exits=int(fresh[:,h,c].sum()),trials=E.NREP))
        summary["split_half_cell_exit_rank"]=corrs
        summaries[level]=summary;cellrows[level]=rows
    refinement["joint_history_flips_by_rep"]=(panels[0]!=panels[1]).sum(axis=1).tolist()
    common_elig=B.parent(0)[3]&B.parent(1)[3]
    refinement["eligible_at_both_cell_flips_by_rep"]=((member_panels[0]!=member_panels[1])&common_elig).sum(axis=(1,2,3)).tolist()
    write("noise_histories.csv",historyrows)
    write("noise_trigger_cells.csv",tagrows)
    write("noise_cell_risk.csv",sum(cellrows.values(),[]))
    return dict(levels=summaries,refinement=refinement)


def late_band(cls):
    final=cls[-1].copy()
    final[(cls[-25:]!=cls[-1]).any(axis=0)]=4
    return final


def challenge(manifest):
    rows,cellrows,checks=[],[],[]
    initial=B.parent(0)[3]
    for mode in ("native","unit"):
        for arm,length in E.ARMS[1:]:
            files=[f"challenge_{mode}_{method}_" for method in E.METHODS]
            # Compare outcomes and full normalized trajectories with a tighter independent solver.
            records=[]
            for prefix in files:
                with checked(prefix+f"{arm}{length}",manifest) as f,checked(prefix+"sham0",manifest) as sham:
                    pre=f["pre"]; pulse=f["pulse"]; follow=f["follow"]; drift=f["drift"]
                    np.testing.assert_array_equal(pre,sham["pre"])
                    np.testing.assert_array_equal(pre[0],B.parent(0)[0][48])
                    np.testing.assert_array_equal(pulse[0],pre[-1]);np.testing.assert_array_equal(follow[0],pulse[-1])
                    ctrl=sham["follow"][:length+E.END+1]
                cpre,cp,cf,cs=map(D.P.classify,(pre,pulse,follow,ctrl))
                band=1 if arm=="low" else 0
                stable=initial[...,band]&(cpre==band).all(axis=0)&(cs==band).all(axis=0)
                effective=stable&(cp!=band).any(axis=0)
                opposite=effective&(cp==1-band).any(axis=0)
                end120=late_band(cf[:121]);end480=late_band(cf)
                records.append((stable,effective,opposite,end120,end480,pre,pulse,follow))
                if prefix!=files[0]:
                    continue
                names=(*LABEL,"variable")
                def tally(state):
                    return {name:int((effective&(state==i)).sum()) for i,name in enumerate(names)}
                rec=dict(gain=mode,pulse=arm,hours=length,origin=LABEL[band],initial=int(initial[...,band].sum()),
                         sham_stable=int(stable.sum()),effective=int(effective.sum()),
                         effective_histories=int(effective.any(axis=1).sum()),opposite_during=int(opposite.sum()),
                         returned=int((effective&(end480==band)).sum()),switched=int((effective&(end480==1-band)).sum()),
                         return_histories=int((effective&(end480==band)).any(axis=1).sum()),
                         switch_histories=int((effective&(end480==1-band)).any(axis=1).sum()),
                         reached_opposite_then_returned=int((opposite&(end480==band)).sum()),
                         reached_opposite_then_switched=int((opposite&(end480==1-band)).sum()),
                         final120=tally(end120),final480=tally(end480),
                         max_drift=float(drift.max()),above_drift=int((drift>1e-6).sum()))
                rows.append(rec)
                for h,c in zip(*np.where(initial[...,band])):
                    outside=np.flatnonzero(cp[:,h,c]!=band)
                    cellrows.append(dict(gain=mode,pulse=arm,hours=length,origin=LABEL[band],history=int(h),cell=int(c),
                        sham_stable=int(stable[h,c]),effective=int(effective[h,c]),opposite_during=int(opposite[h,c]),
                        first_exit=int(outside[0]) if len(outside) else -1,at_withdrawal=LABEL[cp[-1,h,c]],
                        final120=names[end120[h,c]],final480=names[end480[h,c]],drift=float(drift[h,c])))
            one,two=records
            disagreements=[int(np.count_nonzero(x!=y)) for x,y in zip(one[:5],two[:5])]
            err=max(float(np.max(np.abs(x-y)/E.NORM)) for x,y in zip(one[5:],two[5:]))
            checks.append(dict(mode=mode,arm=arm,hours=length,max_normalized_error=err,disagreements=disagreements))
    write("challenge_cells.csv",cellrows)
    return dict(arms=rows,checks=checks)


def score():
    E.verify()
    manifest=S.read(E.OUT/"runs.json")
    assert manifest["pin"]==S.sha(E.PIN)
    with (E.REVIEW/"triggers.csv").open() as f:
        tags=list(csv.DictReader(f))
    for r in tags:
        for k in ("history","cell"):
            r[k]=int(r[k])
    noise=risk(tags,manifest)
    pulse=challenge(manifest)
    files=sorted(E.REVIEW.glob("*.csv"))
    S.write(E.REVIEW/"assessment.json",dict(noise=noise,challenge=pulse,hashes={p.name:S.sha(p) for p in files},
             max_balance=max(v.get("balance",0) for v in manifest["cases"].values()),manifest=S.sha(E.OUT/"runs.json")))
    print("Verified same-cell diagnoses, paired future streams and deterministic pulse outcomes.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("diagnose","score"))
    {"diagnose":diagnose,"score":score}[parser.parse_args().action]()
