"""Report paired relaxation, marker preservation and local linear decay times."""
import argparse
from collections import Counter
import csv

import numpy as np

from benchmarks.stage_response import clamped_gata6_self_activation as s
from benchmarks.stage_response.handoff_ligand_clamp_score import LABELS, distribution

G_TIME="variable_1e-06"


def local_relaxation(x,f,gain,anchor,eps):
    """Largest real eigenvalue of the normalized four-variable fixed-input Jacobian."""
    derivatives=[]
    for step in np.eye(4)*eps*s.p.BOUNDS:
        plus=s.rates(x+step,f,gain,anchor)
        minus=s.rates(x-step,f,gain,anchor)
        derivatives.append((plus-minus)/(2*eps*s.p.BOUNDS))
    eigen=np.linalg.eigvals(np.stack(derivatives,axis=-1)).real.max(axis=-1)
    tau=np.full(eigen.shape,np.nan)
    np.divide(-s.p.CLOCK,eigen,out=tau,where=eigen<0)
    return tau


def stats(values):
    if len(values)==0:
        return None
    return dict(min=float(np.min(values)),median=float(np.median(values)),max=float(np.max(values)))


def table(path,rows):
    with path.open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def measure(panel,kind,gain,study=s):
    path=study.OUT/s.path_for(panel,kind,gain).name
    with np.load(path) as z:
        ids,cells,x,ligand=(z[k] for k in ("histories","targets","state","handoff_ligand"))
        anchor_error=float(z["intact_trace_error"])
        assert np.array_equal(z["hours"],s.HOURS)
    f=ligand[:,None]
    anchor=s.activation(x[0,...,0]) if kind=="matched" else 0.
    rate=s.rates(x,f,gain,anchor)/s.p.BOUNDS
    assert np.isfinite(rate).all()
    events=s.clamp.outcomes("NANOG",x,rate)
    bands=s.model.nf.activity_bands(x[...,0],x[...,1],s.p.BOUNDS)
    continuous=(bands==2).all(axis=(0,2))
    final_dp=(events["endpoint"]==2)
    assert np.array_equal(final_dp,events["intended"]>=0)
    mask=np.maximum.accumulate(abs(rate[...,0]).max(axis=2)[::-1],axis=0)[::-1]<1e-6
    assert np.array_equal(events[G_TIME],np.where(mask.any(axis=0),mask.argmax(axis=0),-1))
    t1=local_relaxation(x[-1],f,gain,anchor,1e-5)
    t2=local_relaxation(x[-1],f,gain,anchor,5e-6)
    valid=(np.isfinite(t1)&np.isfinite(t2)).all(axis=-1)&(events["all_rates"]>=0)
    jac_change=stats(abs((t1[valid]-t2[valid])/t2[valid]).ravel())
    cell_tau=t2.max(axis=-1)
    rows=[dict(history=int(i),cell=int(c),panel=panel,intervention=kind,remaining=gain,
               **{key:int(values[j]) for key,values in events.items()},
               continuously_double_positive=bool(continuous[j]),
               local_decay_hours=float(cell_tau[j]) if valid[j] else None)
          for j,(i,c) in enumerate(zip(ids,cells,strict=True))]
    diagnostics=dict(endpoint_local_decay_hours=stats(cell_tau[valid]),valid_local_decays=int(valid.sum()),
                     max_relative_jacobian_step_change=jac_change["max"] if jac_change else None,
                     intact_max_normalized_trace_error=anchor_error)
    return rows,diagnostics


def pair_summary(rows,reference):
    groups=sorted({r["history"] for r in rows})
    assert len(rows)==235 and len(groups)==40
    pairs=[(r,reference[r["history"],r["cell"]]) for r in rows]
    assert len(set((r["history"],r["cell"]) for r in rows))==235
    desired=[r for r in rows if r["endpoint"]==2]
    old_slow=max(ref[G_TIME] for ref in reference.values())
    slow=[r for r,ref in pairs if ref[G_TIME]==old_slow]
    delta=[r[G_TIME]-ref[G_TIME] for r,ref in pairs if r[G_TIME]>=0]
    time=[r[G_TIME] for r in rows]
    preps=[]
    for h in groups:
        subset=[(r,ref) for r,ref in pairs if r["history"]==h]
        times=[r[G_TIME] for r,_ in subset]
        full=max(times) if min(times)>=0 else -1
        old=max(ref[G_TIME] for _,ref in subset)
        preps.append(dict(history=h,panel=rows[0]["panel"],intervention=rows[0]["intervention"],remaining=rows[0]["remaining"],
                          targets=len(subset),final_double_positive=sum(r["endpoint"]==2 for r,_ in subset),
                          continuous_double_positive=sum(r["continuously_double_positive"] for r,_ in subset),
                          last_gata6=full,intact_last_gata6=old,
                          change_last_gata6=full-old if full>=0 else None))
    changes=[p["change_last_gata6"] for p in preps if p["change_last_gata6"] is not None]
    summary=dict(qualified_endpoints=dict(Counter(LABELS[r["endpoint"]] for r in rows)),
                 continuous_dp=sum(r["continuously_double_positive"] for r in rows),
                 all_dp_preparations=sum(p["targets"]==p["final_double_positive"] for p in preps),
                 all_continuous_dp_preparations=sum(p["targets"]==p["continuous_double_positive"] for p in preps),
                 gata6_time=distribution(time),settled_dp=distribution([r["intended"] for r in rows]),
                 among_final_dp_gata6=distribution([r[G_TIME] for r in desired]) if desired else None,
                 all_rates=distribution([r["all_rates"] for r in rows]),
                 faster_cells=sum(d<0 for d in delta),slower_cells=sum(d>0 for d in delta),equal_cells=delta.count(0),
                 faster_preps=sum(d<0 for d in changes),slower_preps=sum(d>0 for d in changes),equal_preps=changes.count(0),
                 paired_change_last_in_prep=stats(changes),
                 prior_slowest_gata6=distribution([r[G_TIME] for r in slow]),prior_slowest_dp=sum(r["endpoint"]==2 for r in slow),
                 prior_slowest_local_decay=stats([r["local_decay_hours"] for r in slow if r["local_decay_hours"] is not None]),
                 sensitivities={str(t):distribution([r[f"variable_{t:g}"] for r in rows]) for t in s.clamp.THRESHOLDS},
                 final_slowest_histories=sorted({r["history"] for r in rows if r[G_TIME]==max(time)}))
    return summary,preps


def main(study=s):
    study.verify()
    run=s.read(study.OUT/"run.json")
    assert run["registration"]==s.p.digest(study.PIN)
    assert set(run["hashes"])=={s.path_for(panel,kind,gain).name for panel in s.PANELS for kind,gain in study.ARMS}
    for name in run["hashes"]:
        s.clamp.base.checked_source(study.OUT/name,run["hashes"])
    panels,all_cells,all_preps={},[],[]
    fine_rows={}
    for panel in s.PANELS:
        panels[panel]={}
        for kind,gain in study.ARMS:
            key=f"{kind}_{gain:g}"
            rows,checks=measure(panel,kind,gain,study)
            by_id={(r["history"],r["cell"]):r for r in rows}
            if kind=="intact":
                reference=by_id
            result,prep=pair_summary(rows,reference)
            if kind=="intact":
                assert result["gata6_time"]["last"]==674 and result["qualified_endpoints"]=={"double_positive":235}
            if panel=="fine":
                fine_rows[key]=by_id
            else:
                assert set(fine_rows[key])==set(by_id)
                comparison={}
                for metric in (G_TIME,"intended","endpoint","continuously_double_positive"):
                    diffs=[int(r[metric])-int(fine_rows[key][i][metric]) for i,r in by_id.items()
                           if min(r[metric],fine_rows[key][i][metric])>=0]
                    comparison[metric]=dict(disagree=sum(r[metric]!=fine_rows[key][i][metric] for i,r in by_id.items()),
                                            uncensored_difference=stats(diffs))
                checks["against_fine"]=comparison
            panels[panel][key]={**result,**checks}
            all_cells.extend(rows)
            all_preps.extend(prep)
    study.REVIEW.mkdir(parents=True,exist_ok=True)
    table(study.REVIEW/"targets.csv",[{**r,"endpoint":LABELS[r["endpoint"]]} for r in all_cells])
    table(study.REVIEW/"preparations.csv",all_preps)
    s.p.write_json(study.REVIEW/"assessment.json",panels)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--followup",action="store_true")
    if parser.parse_args().followup:
        from benchmarks.stage_response import clamped_gata6_followup
        main(clamped_gata6_followup)
    else:
        main()
