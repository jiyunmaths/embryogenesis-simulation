"""Reconstruct the retained cell IDs and pulse outcomes directly from the saved trajectories."""
from collections import Counter
import csv
import json

import numpy as np
from embryo.noise_formation import activity_bands
from benchmarks.stage_response import fresh_feedback_pulse as s


def labels(states):
    return activity_bands(states[...,0],states[...,1],s.BOUNDS[:2])


def marker_labels(trace):
    return labels(trace[:,:,:-1].reshape(len(trace),trace.shape[1],s.CELLS,4))


def main():
    s.verify()
    summary = json.loads((s.REVIEW/"assessment.json").read_text())
    with (s.REVIEW/"preparations.csv").open() as f:
        preparations = {(x["arm"],x["clock"],int(x["history"])):x for x in csv.DictReader(f)}
    with (s.REVIEW/"pulse_cells.csv").open() as f:
        tagged = {(x["arm"],x["clock"],x["environment"],int(x["history"]),int(x["cell"]),x["origin"]):x
                  for x in csv.DictReader(f)}
    expected = set()
    initial = np.broadcast_to(s.X0,(s.CELLS,4))
    source = {}
    for h in range(s.COUNT):
        with np.load(s.OUT/f"formation_{h:02d}.npz") as data:
            all_states = data["states"]
            assert np.all(all_states[0]==initial)
            for a,arm in enumerate(s.ARMS):
                for l,clock in enumerate(s.LEVELS):
                    windows = labels(all_states[-11:,a,l])
                    n,g = (np.where(np.all(windows==i,axis=0))[0] for i in (0,1))
                    row = preparations[arm,clock,h]
                    assert (len(n),len(g)) == (int(row["N"]),int(row["G"]))
                    formed = min(len(n),len(g))>=2
                    assert formed==bool(int(row["formed"]))
                    if formed:
                        for cells,name in ((n,"NANOG"),(g,"GATA6")):
                            for c in cells:
                                for env in ("native","common"):
                                    expected.add((arm,clock,env,h,int(c),name))
                        source[arm,clock,h] = np.r_[all_states[-1,a,l].ravel(),data["ligand"][-1,a,l]]
    assert expected==tagged.keys()
    clock_comparison = Counter()
    history_outcomes = {}
    terminal_bands = {}
    for arm in s.ARMS:
        for clock in s.LEVELS:
            if not summary["formation"][arm][clock]["formed"]:
                continue
            for env in ("native","common"):
                by_history = {}
                detail = {}
                for origin,branch,name in ((0,"high","NANOG"),(1,"low","GATA6")):
                    filename = f"{arm}_{clock}_{env}_"
                    with np.load(s.OUT/(filename+"sham.npz")) as sham, np.load(s.OUT/(filename+branch+".npz")) as op:
                        ids = op["ids"]
                        assert np.array_equal(ids,sham["ids"])
                        for k,h in enumerate(ids):
                            assert np.array_equal(source[arm,clock,h],op["pulse"][0,k])
                        stable = ((marker_labels(sham["pulse"])==origin).all(0) &
                                  (marker_labels(sham["follow"])==origin).all(0) & (sham["drift"]<1e-6))
                        pulse = marker_labels(op["pulse"])
                        end = marker_labels(op["follow"][-25:])
                        low_drift = op["drift"]<1e-6
                    terminal = Counter()
                    for i,h in enumerate(ids):
                        record = by_history.setdefault(int(h),{})
                        counts = Counter()
                        for c in range(s.CELLS):
                            key = arm,clock,env,int(h),c,name
                            if key not in expected:
                                continue
                            row = tagged[key]
                            status = "crossed" if (pulse[:,i,c]==1-origin).any() else "resisted" if (pulse[:,i,c]==origin).all() else "left_only"
                            final = "other_or_unsettled"
                            if low_drift[i,c] and (end[:,i,c]==end[0,i,c]).all() and end[0,i,c] in (0,1):
                                final = "origin" if end[0,i,c]==origin else "opposite"
                            assert (status,final,int(stable[i,c]))==(row["pulse"],row["endpoint"],int(row["sham_stable"]))
                            if int(row["sham_stable"]):
                                label = ("NANOG","GATA6","double_positive","intermediate")[end[-1,i,c]]
                                stable_band = "throughout" if (end[:,i,c]==end[-1,i,c]).all() else "intermittent"
                                drift_label = "settled" if low_drift[i,c] else "drifting"
                                terminal[f"{status}/{label}/{stable_band}/{drift_label}"] += 1
                                counts[status] += 1
                                counts[status+"_"+final] += 1
                            if clock=="fine":
                                coarse = tagged.get((arm,"coarse",env,int(h),c,name))
                                if coarse:
                                    agreement = all(row[j]==coarse[j] for j in ("sham_stable","pulse","endpoint"))
                                    clock_comparison["common_records"] += 1
                                    clock_comparison["disagree"] += int(not agreement)
                        record[name] = dict(counts)
                    detail[name] = dict(terminal)
                stats = {}
                for name in ("NANOG","GATA6"):
                    stats[name] = {q:sum(r[name].get(q,0)>0 for r in by_history.values())
                                   for q in ("crossed","crossed_origin","crossed_opposite","crossed_other_or_unsettled")}
                stats["both_recovered"] = sum(all(r[name].get("crossed_origin",0)>0 for name in ("NANOG","GATA6"))
                                              for r in by_history.values())
                assert stats["both_recovered"]==summary["recovery"][f"{arm}_{clock}_{env}"]["preparations_recovering_both"]
                history_outcomes[f"{arm}_{clock}_{env}"] = stats
                terminal_bands[f"{arm}_{clock}_{env}"] = detail
    s.write_json(s.REVIEW/"independent_audit.json",dict(preparation_rows=len(preparations),cell_rows=len(expected),
                 paired_pulse_clock_agreement=dict(clock_comparison),by_preparation=history_outcomes,
                 terminal_bands_after_pulse=terminal_bands))


if __name__=="__main__":
    main()
