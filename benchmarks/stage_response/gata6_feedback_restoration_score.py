"""Summarize retention, recovery and paired preparation settling times."""
from collections import Counter
import csv
import json

import numpy as np

from benchmarks.stage_response import gata6_feedback_restoration as s
from benchmarks.stage_response.handoff_ligand_clamp_score import LABELS,distribution

VARIABLES=("GATA6","NANOG","receptor","ERK")


def tabulate(name,rows):
    with (s.REVIEW/name).open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def measure(panel,arm):
    with np.load(s.OUT/f"{panel}_{arm}.npz") as z:
        x,r,ids,cells,prefix,base=(z[k] for k in ("state","normalized_rate","histories","targets","prior_bands","intact_endpoint"))
        before=z["rate_before"]
        error=float(z["continuation_error"]) if arm=="continue" else None
        assert np.array_equal(z["hours"],s.HOURS)
    event,passing=s.events(x,r,prefix)
    band=s.labels(x)
    # Independently check the stored event hours against the original marker/rate
    # classifier. Slice windows end at the candidate hour and include prior readings.
    all_bands=np.concatenate((prefix,band))
    for j in range(len(x)):
        scored=s.classify(all_bands[j:j+s.WINDOW],abs(r[j]).max(axis=-1))
        assert np.array_equal((scored==2).all(axis=-1),passing[j])
    assert np.array_equal(event["dp"]>=0,event["final"]==2)
    target_rows=[]
    groups=np.unique(ids)
    for j,(history,cell) in enumerate(zip(ids,cells,strict=True)):
        target_rows.append(dict(panel=panel,arm=arm,history=int(history),cell=int(cell),
                           final_marker=LABELS[event["final"][j]],continuous_dp=bool(event["continuous_dp"][j]),
                           first_dp_h=int(event["first_dp"][j]),durable_dp_h=int(event["dp"][j]),
                           gata6_h=int(event["gata6"][j]),final_state_settled_h=int(event["settled_final"][j])))
    prep_rows=[]
    for h in groups:
        members=ids==h
        times=event["dp"][members]
        prep_rows.append(dict(panel=panel,arm=arm,history=int(h),targets=int(members.sum()),
                         continuous_dp=int(event["continuous_dp"][members].sum()),
                         final_dp=int((times>=0).sum()),last_dp_h=int(times.max()) if times.min()>=0 else -1))
    targets=distribution(event["dp"].tolist())
    most_recent=targets["last"]
    limiting=[]
    if most_recent>=0:
        for j in np.flatnonzero(event["dp"]==most_recent):
            above=(abs(r[most_recent-1,j]).max(axis=0)>=1e-6) if most_recent else np.zeros(4,bool)
            limiting.append(dict(history=int(ids[j]),cell=int(cells[j]),preceding_variables=list(np.array(VARIABLES)[above])))
    summary=dict(targets=len(ids),preparations=len(groups),continuous_dp=int(event["continuous_dp"].sum()),
                 continuous_preparations=sum(g["targets"]==g["continuous_dp"] for g in prep_rows),
                 final_classes=dict(Counter(LABELS[code] for code in event["final"])),
                 final_dp_preparations=sum(g["targets"]==g["final_dp"] for g in prep_rows),
                 left_and_returned=int(np.sum((event["final"]==2)&~event["continuous_dp"])),
                 qualified_before=int(np.sum((abs(before)<1e-6).all(axis=(1,2)))),
                 qualified_immediately=int(passing[0].sum()),durable_dp=targets,
                 first_dp=distribution(event["first_dp"].tolist()),
                 any_final_state=distribution(event["settled_final"].tolist()),
                 gata6=distribution(event["gata6"].tolist()),
                 preparation_last_dp=distribution([g["last_dp_h"] for g in prep_rows]),
                 previous_hour_passing_targets=int(passing[most_recent-1].sum()) if most_recent>0 else None,
                 previous_hour_passing_preparations=sum(bool(passing[most_recent-1,ids==h].all()) for h in groups)
                        if most_recent>0 else None,
                 limiting_targets=limiting,minimum_normalized_gata6=float(x[...,0].min()/s.p.BOUNDS[0]),
                 minimum_normalized_nanog=float(x[...,1].min()/s.p.BOUNDS[1]),
                 max_normalized_gap_to_intact_endpoint=float(np.max(abs(x[-1]-base)/s.p.BOUNDS)),
                 max_normalized_change_from_checkpoint=float(np.max(abs(x[-1]-x[0])/s.p.BOUNDS)),
                 drift_sensitivity={})
    summary["by_final_marker"]={}
    for code in np.unique(event["final"]):
        members=event["final"]==code
        times=event["settled_final"][members]
        info=dict(targets=int(members.sum()),preparations=int(len(np.unique(ids[members]))),
                  settle=distribution(times.tolist()),
                  endpoint_gap_to_intact=float(np.max(abs(x[-1,members]-base[members])/s.p.BOUNDS)))
        if code<=3:
            seen=(band[:,members]==code).all(axis=2)
            info["durable_marker_entry"]=distribution(s.persistent_hour(seen).tolist())
        if min(times)>=0:
            last=int(times.max())
            last_group=members&(event["settled_final"]==last)
            info["last_histories"]=dict(Counter(map(int,ids[last_group])))
            info["prior_limiting_variables"]=[v for k,v in enumerate(VARIABLES)
                                               if last>0 and (abs(r[last-1,last_group,:,k])>=1e-6).any()]
        summary["by_final_marker"][LABELS[code]]=info
    if error is not None:
        summary["archived_continuation_max_normalized_error"]=error
    for threshold in (1e-5,1e-7):
        other,_=s.events(x,r,prefix,threshold)
        summary["drift_sensitivity"][str(threshold)]=distribution(other["dp"].tolist())
    if panel=="rk45":
        with np.load(s.OUT/f"fine_{arm}.npz") as fine:
            assert np.array_equal(ids,fine["histories"]) and np.array_equal(cells,fine["targets"])
            reference=fine["state"]
            summary["fine_trace_max_error"]=float(np.max(abs(x-reference)/s.p.BOUNDS))
            summary["fine_trace_class_mismatches"]=int(np.sum(band!=s.labels(reference)))
    return summary,target_rows,prep_rows


def main():
    s.verify()
    run=s.read(s.OUT/"run.json")
    assert run["registration"]==s.p.digest(s.PIN)
    names={f"{panel}_{arm}.npz" for panel in s.PANELS for arm in s.ARMS}
    assert set(run["hashes"])==names
    for name in names:
        s.feedback.clamp.base.checked_source(s.OUT/name,run["hashes"])
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    output,targets,preparations,reference={},{},[],{}
    for panel in s.PANELS:
        output[panel]={}
        for arm in s.ARMS:
            summary,rows,preps=measure(panel,arm)
            targets[panel,arm]=rows
            preparations.extend(preps)
            by_id={(r["history"],r["cell"]):r for r in rows}
            if panel=="fine":
                reference[arm]=by_id
            else:
                primary=reference[arm]
                assert primary.keys()==by_id.keys()
                checks={k:sum(r[k]!=primary[i][k] for i,r in by_id.items())
                        for k in ("final_marker","continuous_dp","gata6_h","durable_dp_h")}
                deltas=[r["durable_dp_h"]-primary[i]["durable_dp_h"] for i,r in by_id.items()
                        if min(r["durable_dp_h"],primary[i]["durable_dp_h"])>=0]
                checks["dp_time_difference_range"]=[min(deltas),max(deltas)] if deltas else None
                summary["comparison_to_fine"]=checks
            output[panel][arm]=summary
    tabulate("targets.csv",[r for rows in targets.values() for r in rows])
    tabulate("preparations.csv",preparations)
    (s.REVIEW/"assessment.json").write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
