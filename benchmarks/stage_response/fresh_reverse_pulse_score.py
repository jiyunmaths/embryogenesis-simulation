"""Classify verified switches, recovery and within-preparation origin specificity."""
from collections import Counter
import csv
import json

import numpy as np

from benchmarks.stage_response import fresh_reverse_pulse as study

p = study.parent
OUTCOMES = ("NANOG","GATA6","double_positive","other","drifting","variable")
BRANCHES = (("low",24),*(("high",d) for d in study.DURATIONS))


def summarize(mask,outcome,origin,entered,held,eligible,first):
    crossed = mask & eligible & entered
    recovered = crossed & (outcome==origin)
    hits = first[crossed]
    return dict(tags=int(mask.sum()),eligible=int((eligible&mask).sum()),crossed=int(crossed.sum()),
                crossed_preps=int(crossed.any(1).sum()),held_last_five=int((mask&eligible&held).sum()),
                first_observed_hours=[int(hits.min()),float(np.median(hits)),int(hits.max())] if hits.size else None,
                outcomes={label:int(np.sum(crossed & (outcome==k))) for k,label in enumerate(OUTCOMES)},
                recovered_preps=int(recovered.any(1).sum()))


def classify(window,drift):
    uniform = (window==window[-1]).all(0)
    return np.where(drift>=1e-6,4,np.where(uniform,window[-1],5))


def compare(rows1,rows2):
    common = rows1.keys() & rows2.keys()
    return dict(common=int(len(common)),only_first=len(rows1)-len(common),only_second=len(rows2)-len(common),
                disagree=sum(rows1[k]!=rows2[k] for k in common))


def analyze(clock,method,env,detail,history_rows):
    head = f"{clock}_{method}_{env}"
    summaries,records,successes = {},{},{}
    with np.load(study.OUT/f"{head}_sham.npz") as sham:
        sham_ids,origins,sham_class,ages,sham_drift = (sham[k] for k in ("ids","origins","classes","ages","drift"))
        assert np.array_equal(study.labels(sham["end"]),sham_class[ages])
    for branch,d in BRANCHES:
        tag = f"{branch}{d}"
        with np.load(study.OUT/f"{head}_{tag}.npz") as data:
            ids,pulse,follow,drift = (data[k] for k in ("ids","pulse","follow","drift"))
            assert np.array_equal(ids,sham_ids) and np.array_equal(origins,data["origins"])
            assert np.array_equal(pulse[-1],follow[0]) and np.array_equal(pulse[-1],study.labels(data["withdrawal"]))
            assert np.array_equal(follow[list(study.HORIZONS)],study.labels(data["ends"]))
        direction = int(branch=="low")  # original GATA6 for a low pulse
        target = 1-direction
        entered = (pulse==target).any(0)
        held = (pulse[-5:]==target).all(0)
        first = np.argmax(pulse==target,axis=0)
        for j,h in enumerate(study.HORIZONS):
            eligible = (sham_class[:h+d+1]==origins).all(0) & (sham_drift[list(ages).index(h+d)]<1e-6)
            window = follow[h-24:h+1]
            outcome = classify(window,drift[j])
            intended = origins==direction
            rec = summarize(intended,outcome,direction,entered,held,eligible,first)
            support = intended & eligible & entered
            rec["stable_window_classes_before_drift_check"] = {label:int((support & (window==k).all(0)).sum())
                    for k,label in enumerate(OUTCOMES[:4])}
            rec["all_eligible_endpoints"] = {label:int((intended & eligible & (outcome==k)).sum())
                                              for k,label in enumerate(OUTCOMES)}
            rec["preparations"] = len(ids)
            successes[tag,h] = (support & (outcome==direction)).any(1)
            diffs = []
            for i,history in enumerate(ids):
                orig_n = (origins[i]==0)&eligible[i]&held[i]
                orig_g = (origins[i]==1)&eligible[i]&held[i]
                diff = None
                if branch=="high" and orig_n.any() and orig_g.any():
                    diff = float((outcome[i,orig_n]==0).mean()-(outcome[i,orig_g]==0).mean())
                    diffs.append(diff)
                if clock=="fine" and method=="DOP853":
                    history_rows.append(dict(environment=env,branch=tag,horizon=h,history=int(history),
                              primary_eligible=int(np.sum(intended[i]&eligible[i])),crossed=int(support[i].sum()),
                              recovered=int(np.sum(support[i]&(outcome[i]==direction))),
                              held_exposed_N=int(orig_n.sum()),held_exposed_G=int(orig_g.sum()),
                              NANOG_recovery_difference=diff))
                for c in np.flatnonzero(origins[i]>=0):
                    k = (tag,h,int(history),int(c),int(origins[i,c]))
                    record = (bool(eligible[i,c]),bool(entered[i,c]),bool(held[i,c]),
                              int(first[i,c]) if entered[i,c] else -1,int(outcome[i,c]))
                    records[k]=record
                    if clock=="fine" and method=="DOP853":
                        detail.append(dict(environment=env,branch=tag,horizon=h,history=int(history),cell=int(c),
                                           origin=OUTCOMES[origins[i,c]],sham_eligible=int(record[0]),
                                           first_pulse_hour_in_cued_band=record[3] if record[1] else None,
                                           cued_band_last_five=int(record[2]),endpoint=OUTCOMES[record[4]],
                                           final_hour_band=OUTCOMES[window[-1,i,c]],drift=float(drift[j,i,c])))
            if branch=="high":
                rec["within_history_NANOG_return_difference"] = dict(support=len(diffs),
                    mean=float(np.mean(diffs)) if diffs else None,
                    positive=sum(x>0 for x in diffs),negative=sum(x<0 for x in diffs))
            summaries[f"{tag}_{h}"] = rec
    for d in study.DURATIONS:
        for h in study.HORIZONS:
            summaries[f"high{d}_{h}"]["reciprocal_recovery_preps"] = int((successes[f"high{d}",h]&successes["low24",h]).sum())
    return summaries,records


def write_csv(name,rows):
    with (study.REVIEW/name).open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    study.verify()
    manifest=json.loads((study.OUT/"run.json").read_text())
    assert manifest["pin"]==p.digest(study.PIN)
    assert len(manifest["hashes"])==40 and all(p.digest(study.OUT/f)==v for f,v in manifest["hashes"].items())
    anchors=[entry for checks in manifest["anchors"].values() for entry in checks.values()]
    summary={"parent_anchor_max_error":max(x[0] for x in anchors),
             "parent_anchor_strict_mismatches":sum(x[1] for x in anchors),"branches":{},"comparisons":{}}
    summary["parent_anchor_pass"] = summary["parent_anchor_max_error"]<1e-5 and summary["parent_anchor_strict_mismatches"]==0
    detail,histories=[],[]
    for env in study.ENVS:
        records={}
        for clock in p.LEVELS:
            for method in study.METHODS:
                rows,records[clock,method]=analyze(clock,method,env,detail,histories)
                summary["branches"][f"{clock}_{method}_{env}"]=rows
            summary["comparisons"][f"solver_{clock}_{env}"]=compare(records[clock,"DOP853"],records[clock,"RK45"])
        summary["comparisons"][f"formation_clocks_{env}"]=compare(records["fine","DOP853"],records["coarse","DOP853"])
    study.REVIEW.mkdir(parents=True,exist_ok=True)
    write_csv("cells.csv",detail)
    write_csv("preparations.csv",histories)
    summary["manifest_sha256"]=p.digest(study.OUT/"run.json")
    p.write_json(study.REVIEW/"assessment.json",summary)


if __name__=="__main__":
    main()
