"""Summarize tested persistence windows and the absolute and fractional brackets per pair."""
import csv
from pathlib import Path

import numpy as np

from benchmarks.stage_response import lower_ligand_gata6_fraction as study

NAMES = (*study.triple.NAMES, "double_positive_after_excursion")


def write_table(path, rows):
    with path.open("x",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def panel_result(panel):
    d=study.triple.load_npz(study.omission.design(panel))
    result=study.triple.load_npz(study.OUT/f"{panel}.npz")
    pair,tick,cat=result["pair_index"],result["tick"],result["category"]
    labels=study.circuit.classify(result["bands"][:,-25:].T,result["drift"])
    np.testing.assert_array_equal(labels,result["marker"])
    np.testing.assert_array_equal(cat,np.where((labels==2)&(result["bands"]!=2).any(axis=1),study.EXCURSION,labels))
    assert len(set(zip(pair,tick,strict=True)))==len(pair)
    pair_rows,windows=[],[]
    for j in range(len(d["pair"])):
        ix=np.flatnonzero(pair==j)
        ix=ix[np.argsort(tick[ix])]
        t,y=tick[ix],cat[ix]
        np.testing.assert_array_equal(t[t%study.GRID_STEP==0],np.arange(0,study.MAX_TICK+1,study.GRID_STEP))
        changes=np.flatnonzero(y[:-1]!=y[1:])
        assert (np.diff(t)[changes]==1).all() and y[0]==0 and y[-1]==2
        status=(y==2)
        switches=np.flatnonzero(status[:-1]!=status[1:])
        for k in changes:
            windows.append(dict(panel=panel,pair=int(d["pair"][j]),low_pct=t[k]/100,high_pct=t[k+1]/100,
                                low_outcome=NAMES[y[k]],high_outcome=NAMES[y[k+1]]))
        first=switches[0]
        lo,hi=int(t[first]),int(t[first+1])
        g0,g1=d["x"][:,j,0]
        pair_rows.append(dict(low_tick=lo,high_tick=hi,low_outcome=NAMES[y[first]],
                             failing_gata6=float(g0+(g1-g0)*lo/study.MAX_TICK),
                             successful_gata6=float(g0+(g1-g0)*hi/study.MAX_TICK),
                             transitions=len(switches),all_status_transitions=len(changes)))
    positive=np.array([row["high_tick"] for row in pair_rows])/100
    nonmono=sum(row["transitions"]!=1 for row in pair_rows)
    extras=(cat!=0)&(cat!=2)
    stats=dict(assignments=len(tick),nonmonotone_pairs=nonmono,other_or_unresolved_runs=int(extras.sum()),
               category_counts={NAMES[int(k)]:int(v) for k,v in zip(*np.unique(cat,return_counts=True),strict=True)},
               maximum_archive_control_error=float(np.max(result["control_error"])),
               first_success_percentiles=np.quantile(positive,[0,.25,.5,.75,1]).tolist(),
               grid_persistent_counts={int(percent):int(((tick==100*percent)&(cat==2)).sum())
                                       for percent in range(101)})
    return d,result,pair_rows,windows,stats


def compare(fine,alternate):
    _,a,aa,_,_=fine
    _,b,bb,_,_=alternate
    ka=a["pair_index"]*(study.MAX_TICK+1)+a["tick"]
    kb=b["pair_index"]*(study.MAX_TICK+1)+b["tick"]
    shared,ia,ib=np.intersect1d(ka,kb,assume_unique=True,return_indices=True)
    diff=np.array([v["high_tick"]-u["high_tick"] for u,v in zip(aa,bb,strict=True)])/100
    return dict(shared_points=len(shared),points_only_fine=len(ka)-len(shared),
                points_only_alternate=len(kb)-len(shared),
                shared_category_disagreements=int((a["category"][ia]!=b["category"][ib]).sum()),
                median_abs_bracket_shift_pp=float(np.median(abs(diff))),
                max_abs_bracket_shift_pp=float(max(abs(diff))),
                pairs_with_different_bracket=int(np.count_nonzero(diff)))


def score():
    study.parent.check(study.PIN)
    study.parent.check(study.OUT/"run.json")
    assert study.triple.double.single.read(study.OUT/"run.json")["registration"]==study.p.digest(study.PIN)
    panels={k:panel_result(k) for k in study.PANELS}
    fine,_,primary,_,_=panels["fine"]
    summary={"panels":{k:v[-1] for k,v in panels.items()},"audit":{}}
    for k in ("fine_rk45","coarse"):
        for field in study.triple.IDS:
            np.testing.assert_array_equal(fine[field],panels[k][0][field])
        summary["audit"][k]=compare(panels["fine"],panels[k])
    rows=[]
    for j,v in enumerate(primary):
        row={k:int(fine[k][j]) for k in study.triple.IDS}
        row.update(recipient_gata6=float(fine["x"][0,j,0]),donor_gata6=float(fine["x"][1,j,0]),
                   fail_pct=v["low_tick"]/100,pass_pct=v["high_tick"]/100,
                   failing_gata6=v["failing_gata6"],successful_gata6=v["successful_gata6"],
                   last_below_outcome=v["low_outcome"],persistence_transitions=v["transitions"])
        for panel in ("fine_rk45","coarse"):
            alt=panels[panel][2][j]
            row[panel+"_fail_pct"]=alt["low_tick"]/100
            row[panel+"_pass_pct"]=alt["high_tick"]/100
            row[panel+"_transitions"]=alt["transitions"]
        row["coarse_prior_both_doubles_recovered"]=bool(panels["coarse"][0]["previously_both_N"][j])
        rows.append(row)
    study.REVIEW.mkdir(exist_ok=True,parents=True)
    write_table(study.REVIEW/"pair_thresholds.csv",rows)
    write_table(study.REVIEW/"sampled_transitions.csv",[row for panel in panels.values() for row in panel[3]])
    study.p.write_json(study.REVIEW/"assessment.json",summary)


if __name__=="__main__":
    score()
