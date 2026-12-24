"""Summarize paired clamped and time-varying target trajectories."""
from collections import Counter
import csv

import numpy as np

from benchmarks.stage_response import handoff_ligand_clamp as s
from benchmarks.stage_response.fresh_reverse_pulse_score import OUTCOMES

PRIMARY="variable_1e-06"
LABELS=(*OUTCOMES,"recipient_disagreement")


def table(filename,rows):
    with (s.REVIEW/filename).open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def range_or_none(values):
    return [min(values),max(values)] if len(values) else None


def maximum(values):
    return -1 if min(values)<0 else max(values)


def distribution(values):
    measured=[v for v in values if v>=0]
    return dict(range=range_or_none(measured),last=maximum(values),censored=len(values)-len(measured),
                median=float(np.median(measured)) if measured else None)


def panel_rows(origin,panel):
    records={}
    max_error=0.
    band_disagreements=0
    for path in sorted(s.OUT.glob(f"{origin}_{panel}_*.npz")):
        with np.load(path) as z, s.reference(path.name) as control:
            ids,cells,x,r,fixed=(z[k] for k in ("histories","targets","state","normalized_rate","handoff_ligand"))
            assert np.array_equal(ids,control["histories"]) and np.array_equal(cells,control["targets"])
            assert np.array_equal(z["hours"],control["hours"])
            if panel=="fine_tissue":
                with np.load(s.OUT/path.name.replace("_fine_tissue_","_fine_focal_")) as other:
                    a=other["state"]
                    assert np.array_equal(other["histories"],ids) and np.array_equal(other["targets"],cells)
                    max_error=max(max_error,float(np.max(abs(a-x)/s.p.BOUNDS)))
                    def labels(y):
                        return s.model.nf.activity_bands(y[...,0],y[...,1],s.p.BOUNDS)
                    band_disagreements+=int(np.sum(labels(a)!=labels(x)))
            for arm,(state,rate) in dict(recorded=(control["state"],control["normalized_rate"]),held=(x,r)).items():
                events=s.outcomes(origin,state,rate)
                # Independently reconstruct durable variable times by a reverse cumulative maximum.
                remaining=np.maximum.accumulate(np.max(abs(rate[...,s.COMPONENT[origin]]),axis=2)[::-1],axis=0)[::-1]
                mask=remaining<1e-6
                assert np.array_equal(np.where(mask.any(0),mask.argmax(0),-1),events[PRIMARY])
                for j,(i,c) in enumerate(zip(ids,cells,strict=True)):
                    key=(int(i),int(c),arm)
                    assert key not in records
                    records[key]=dict(origin=origin,panel=panel,history=int(i),cell=int(c),arm=arm,
                                      handoff_ligand=float(fixed[j]),**{k:int(v[j]) for k,v in events.items()})
    return records,dict(max_normalized_state_error=max_error,hourly_marker_disagreements=band_disagreements)


def summarize(origin,panel,records):
    arm_rows={a:[r for r in records.values() if r["arm"]==a] for a in ("recorded","held")}
    control,held=arm_rows.values()
    groups=sorted({r["history"] for r in control})
    assert len(groups)==40 and len(control)==len(held)==(235 if origin=="NANOG" else 141 if panel=="coarse_focal" else 142)
    desired=s.base.previous.GOAL[origin]
    slow_reference=maximum([r["intended"] for r in control])
    assert slow_reference==(496 if origin=="NANOG" else 504)
    result={}
    for arm,rows in arm_rows.items():
        variable=[r[PRIMARY] for r in rows]
        last=maximum(variable)
        slow=[(r["history"],r["cell"]) for r in control if r["intended"]==slow_reference]
        result[arm]=dict(targets=len(rows),preparations=len(groups),variable=distribution(variable),
                         all_rates=distribution([r["all_rates"] for r in rows]),
                         intended=distribution([r["intended"] for r in rows]),
                         endpoint=dict(Counter(LABELS[r["endpoint"]] for r in rows)),
                         intended_preps=sum(all(r["intended"]>=0 for r in rows if r["history"]==i) for i in groups),
                         variable_at_least_200=sum(h>=200 for h in variable),
                         preps_with_any_at_least_200=len({r["history"] for r in rows if r[PRIMARY]>=200}),
                         final_variable_targets=[[r["history"],r["cell"]] for r in rows if r[PRIMARY]==last and last>=0],
                         previous_slowest_cells=len(slow),
                         variable_in_previous_slowest=distribution([records[i,c,arm][PRIMARY] for i,c in slow]),
                         intended_in_previous_slowest=sum(records[i,c,arm]["endpoint"]==desired for i,c in slow),
                         threshold_sensitivity={str(t):distribution([r[f"variable_{t:g}"] for r in rows]) for t in s.THRESHOLDS})
    preparations=[]
    for i in groups:
        paired={}
        for arm,rows in arm_rows.items():
            subset=[r for r in rows if r["history"]==i]
            paired[f"{arm}_last_variable"]=maximum([r[PRIMARY] for r in subset])
            paired[f"{arm}_last_intended"]=maximum([r["intended"] for r in subset])
            paired[f"{arm}_goal_count"]=sum(r["endpoint"]==desired for r in subset)
        a,b=paired["recorded_last_variable"],paired["held_last_variable"]
        preparations.append(dict(origin=origin,panel=panel,history=i,targets=len(subset),**paired,
                                 held_minus_recorded_last=b-a if min(a,b)>=0 else None))
    changes=[r["held_minus_recorded_last"] for r in preparations if r["held_minus_recorded_last"] is not None]
    delta=[r[PRIMARY]-records[r["history"],r["cell"],"recorded"][PRIMARY] for r in held
           if min(r[PRIMARY],records[r["history"],r["cell"],"recorded"][PRIMARY])>=0]
    result["paired"]=dict(prep_change_range=range_or_none(changes),prep_change_median=float(np.median(changes)) if changes else None,
                          preps_faster=sum(d<0 for d in changes),preps_equal=changes.count(0),preps_slower=sum(d>0 for d in changes),
                          cell_change_range=range_or_none(delta),cells_faster=sum(d<0 for d in delta),
                          cells_equal=delta.count(0),cells_slower=sum(d>0 for d in delta))
    return result,preparations


def main():
    s.verify()
    run=s.read(s.OUT/"run.json")
    assert run["registration"]==s.p.digest(s.PIN)
    for filename in run["hashes"]:
        s.base.checked_source(s.OUT/filename,run["hashes"])
    results,all_rows,by_prep={},[],[]
    for origin in s.base.CUT:
        results[origin]={}
        for panel in s.base.PANELS:
            records,trace_check=panel_rows(origin,panel)
            result,preps=summarize(origin,panel,records)
            all_rows.extend(records.values())
            by_prep.extend(preps)
            if panel=="fine_focal":
                primary=records
            else:
                check={}
                for arm in ("recorded","held"):
                    keys=[k for k in primary if k in records and k[2]==arm]
                    check[arm]={}
                    for metric in (PRIMARY,"all_rates","intended","endpoint"):
                        differences=[records[k][metric]-primary[k][metric] for k in keys
                                     if min(records[k][metric],primary[k][metric])>=0]
                        check[arm][metric]=dict(common=len(keys),disagree=sum(records[k][metric]!=primary[k][metric] for k in keys),
                                                measured_delta_range=range_or_none(differences))
                result["against_primary"]=check
            if panel=="fine_tissue":
                result["trace_check"]=trace_check
            results[origin][panel]=result
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    table("paired_targets.csv",[{**r,"endpoint":LABELS[r["endpoint"]]} for r in all_rows])
    table("paired_preparations.csv",by_prep)
    s.p.write_json(s.REVIEW/"assessment.json",results)


if __name__=="__main__":
    main()
