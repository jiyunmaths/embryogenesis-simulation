"""Score matched preparations and the same tagged cells after pulse withdrawal."""
import csv
import json
from collections import Counter

import numpy as np
from scipy.stats import binomtest

from benchmarks.stage_response import fresh_feedback_pulse as s


def csv_file(path, rows):
    with path.open("x",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def contrast(ref, weak):
    diff = ref.astype(int) - weak.astype(int)
    plus,minus = int((diff==1).sum()),int((diff==-1).sum())
    rng = np.random.default_rng(10351)
    resamples = diff[rng.integers(0,len(diff),(50000,len(diff)))].mean(1)
    return dict(intact_only=plus,weak_only=minus,both=int((ref&weak).sum()),
                neither=int((~ref&~weak).sum()),difference=float(diff.mean()),
                paired_bootstrap95=np.quantile(resamples,[.025,.975]).tolist(),
                exact_p=float(binomtest(plus,plus+minus).pvalue) if plus+minus else 1.)


def cell_states(y):
    return y[:,:,:-1].reshape(len(y),y.shape[1],s.CELLS,4)


def pulse_score(arm,lv,env,origins,raw_rows):
    def read(branch):
        return np.load(s.OUT/f"{arm}_{lv}_{env}_{branch}.npz")
    counts = {}
    recovered = []
    with read("sham") as sham:
        ids = sham["ids"]
        assert np.array_equal(ids,np.flatnonzero((origins.sum(1)>=2).all(1)))
        sham_stable = (s.tags(cell_states(sham["pulse"])).all(0) &
                       s.tags(cell_states(sham["follow"])).all(0) &
                       (sham["drift"]<1e-6)[...,None])
        for origin,name,branch in ((0,"NANOG","high"),(1,"GATA6","low")):
            with read(branch) as pert:
                assert np.array_equal(ids,pert["ids"])
                assert np.array_equal(sham["pulse"][0],pert["pulse"][0])
                assert np.array_equal(pert["pulse"][-1],pert["follow"][0])
                pp = s.tags(cell_states(pert["pulse"]))
                end = s.tags(cell_states(pert["follow"][-25:])).all(0)
                settled = pert["drift"]<1e-6
            selected = origins[ids,:,origin]
            histories_recovered = set()
            expanded = Counter()
            for k,c in zip(*np.nonzero(selected),strict=True):
                stable = bool(sham_stable[k,c,origin])
                left = not bool(pp[:,k,c,origin].all())
                crossed = bool(pp[:,k,c,1-origin].any())
                if settled[k,c] and end[k,c,origin]:
                    outcome = "origin"
                elif settled[k,c] and end[k,c,1-origin]:
                    outcome = "opposite"
                else:
                    outcome = "other_or_unsettled"
                category = "crossed" if crossed else "left_only" if left else "resisted"
                expanded["tags"] += 1
                if stable:
                    expanded["sham_stable"] += 1
                    expanded[category] += 1
                    expanded[f"{category}_{outcome}"] += 1
                    if crossed and outcome=="origin":
                        histories_recovered.add(int(ids[k]))
                raw_rows.append(dict(arm=arm,clock=lv,environment=env,history=int(ids[k]),
                                     cell=int(c),origin=name,sham_stable=int(stable),
                                     pulse=category,endpoint=outcome,settled_drift=int(settled[k,c])))
            counts[name] = dict(expanded,preparations_recovering=len(histories_recovered))
            recovered.append(histories_recovered)
    counts["preparations_recovering_both"] = len(set.intersection(*recovered))
    counts["preparations_evaluated"] = len(ids)
    return counts


def main():
    s.verify()
    runs = json.loads((s.OUT/"run.json").read_text())
    assert runs["pin"]==s.digest(s.PIN)
    assert all(s.digest(s.OUT/file)==h for file,h in runs["files"].items())
    origins = np.zeros((len(s.ARMS),2,s.COUNT,s.CELLS,2),bool)
    timing = np.zeros((len(s.ARMS),2,s.COUNT,3),bool)
    relaxed = np.zeros_like(timing[...,0])
    tables,cell_rows = [],[]
    worst_budget,clips = 0.,np.zeros((len(s.ARMS),2),int)
    for h in range(s.COUNT):
        with np.load(s.OUT/f"formation_{h:02d}.npz") as data:
            states = data["states"]
            clips += data["totals"][...,2].astype(int)
            worst_budget = max(worst_budget,float(data["budget_error"]))
            for a,arm in enumerate(s.ARMS):
                for l,clock in enumerate(s.LEVELS):
                    x = states[:,a,l,None]
                    assert np.array_equal(x[0,0],np.broadcast_to(s.X0,(s.CELLS,4)))
                    w = s.windows(s.tags(x))[:,0]
                    ok = (w.sum(1)>=2).all(1)
                    origins[a,l,h] = w[-1]
                    timing[a,l,h] = ok[[90,140,190]]
                    relaxed[a,l,h] = (s.tags(x[-11:],.7,.2).all(0).sum(1)>=2).all()
                    first = int(np.flatnonzero(ok)[0]+10) if ok.any() else None
                    tables.append(dict(history=h,arm=arm,clock=clock,formed=int(ok[-1]),first_window_end=first,
                                       N=int(w[-1,:,0].sum()),G=int(w[-1,:,1].sum()),relaxed=int(relaxed[a,l,h]),
                                       ligand_end=float(data["ligand"][-1,a,l])))
    formed = (origins.sum(3)>=2).all(-1)
    result = dict(n=s.COUNT,budget_error=worst_budget,band_normalizers=s.BOUNDS[:2].tolist(),
                  formation={},contrasts={},recovery={},checks=runs["controls"])
    for a,arm in enumerate(s.ARMS):
        result["formation"][arm] = {}
        for l,clock in enumerate(s.LEVELS):
            trows = [r["first_window_end"] for r in tables if r["arm"]==arm and r["clock"]==clock and r["formed"]]
            result["formation"][arm][clock] = dict(formed=int(formed[a,l].sum()),
                by_window=timing[a,l].sum(0).tolist(),ever=sum(r["first_window_end"] is not None for r in tables
                    if r["arm"]==arm and r["clock"]==clock),relaxed=int(relaxed[a,l].sum()),
                first_median_if_formed=float(np.median(trows)) if trows else None,projection_events=int(clips[a,l]))
            if formed[a,l].any():
                for env in ("native","common"):
                    result["recovery"][f"{arm}_{clock}_{env}"] = pulse_score(arm,clock,env,origins[a,l],cell_rows)
        result["formation"][arm]["clock_disagreements"] = np.flatnonzero(formed[a,0]!=formed[a,1]).tolist()
        result["formation"][arm]["clock_tag_disagreements"] = int(np.any(origins[a,0]!=origins[a,1],axis=-1).sum())
        if a:
            result["contrasts"][arm] = {lv:contrast(formed[0,l],formed[a,l]) for l,lv in enumerate(s.LEVELS)}
    d = [np.sum(formed[0,l].astype(int)-formed[1,l].astype(int)) for l in (0,1)]
    result["primary_clock_gate"] = bool(np.sign(d[0])==np.sign(d[1]) and abs(d[0]-d[1])<=2)
    result["max_pulse_solver_error"] = max((x["error"] for audit in runs["solver_audits"].values() for x in audit),default=None)
    result["pin"] = s.digest(s.PIN)
    result["data_manifest_sha256"] = s.digest(s.OUT/"run.json")
    s.REVIEW.mkdir(parents=True,exist_ok=True)
    csv_file(s.REVIEW/"preparations.csv",tables)
    if cell_rows:
        csv_file(s.REVIEW/"pulse_cells.csv",cell_rows)
    s.write_json(s.REVIEW/"assessment.json",result)


if __name__=="__main__":
    main()
