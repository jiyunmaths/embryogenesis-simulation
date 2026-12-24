"""Compare paired recovery times, member identities and duration under imposed ligand."""
import csv

import numpy as np

from benchmarks.stage_response import four_change_recovery_ligand as R
from benchmarks.stage_response import long_kinetics_withdrawal_score as Q

L, W, S, P = R.L, R.W, R.S, Q.P
EVENTS = ("any_first", "original_first", "any_first_durable_start", "original_first_durable_start",
          "any_at_end", "original_at_end", "any_final_24h_fixed_cells", "original_final_24h_fixed_cells")


def range_median(x):
    return np.quantile(x,[0,.5,1]).tolist() if len(x) else []


def occurred(key, values):
    return values >= 0 if "first" in key else values.astype(bool)


def paired(a,b):
    d = a.astype(float) - b.astype(float)
    return dict(gained=int((a & ~b).sum()), lost=int((~a & b).sum()), difference=float(d.mean()),
                interval=np.quantile(d[P.BOOT].mean(axis=1),[.025,.975]).tolist())


def write_csv(filename, rows):
    with (R.OUT/filename).open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def run():
    R.verify()
    runs = S.read(R.OUT / "runs.json")
    assert runs["pin"] == S.sha(R.PIN)
    with np.load(W.OUT / "four.npz") as parent:
        prefix = P.classify(parent["states"][:, L.AGE, 1, :-1])
    with np.load(R.PARENT) as parent:
        initial = parent["states"][:, 1, 0]
    original_results = S.read(L.OUT / "assessment.json")["cases"]["four"]
    summary, flags, histories, cells = {}, [], [], []
    kd = S.parameters(0)[0]["Kd"]
    comparisons = {}
    for lv, level in enumerate(R.LEVELS):
        source = R.OUT/f"driver_{level}.npy"
        assert runs["drivers"][level] == S.sha(source)
        driver = np.load(source, mmap_mode="r")
        target_mean = R.equivalent_constant(driver, kd)
        for condition in R.CONDITIONS:
            name = f"{condition}_{level}"
            path = R.OUT/f"{name}.npz"
            assert runs["cases"][name]["sha256"] == S.sha(path)
            with np.load(path) as saved:
                np.testing.assert_array_equal(saved["hours"],L.HOURS)
                np.testing.assert_array_equal(saved["histories"],W.HISTORIES)
                np.testing.assert_array_equal(saved["cells"],W.CELLS)
                states = saved["states"]
                np.testing.assert_array_equal(states[0],initial[lv])
                new = P.classify(states)
                ligand = saved["ligand"]
            tags = prefix[lv,0]
            series = np.concatenate((prefix[lv],new),axis=0)
            assert not Q.group([new[0]==i for i in (0,1)]).any()
            metrics = Q.history_metrics(series,tags)
            Q.independent_history_check(series,tags,metrics)
            controls = original_results["levels"][level]["branches"]["restored"]["histories"]
            events = Q.summarize(metrics)
            if condition in ("live","replay"):
                assert events == controls
                np.testing.assert_array_equal(ligand,driver[(R.TICKS-R.TICKS[0])*(2-lv)])
            elif condition == "fixed72":
                np.testing.assert_array_equal(ligand,np.broadcast_to(driver[0],ligand.shape))
            else:
                np.testing.assert_array_equal(ligand,np.broadcast_to(target_mean,ligand.shape))
            landmarks = {}
            for hour in L.LANDMARKS:
                endpoint = series[hour]
                any_mixed = Q.group([endpoint == i for i in (0,1)])
                original_mixed = Q.group([(endpoint==i)&(tags==i) for i in (0,1)])
                dest = [np.bincount(endpoint[tags==i],minlength=4).tolist() for i in range(4)]
                counts=np.array(dest).sum(axis=0)
                np.testing.assert_array_equal(counts,np.bincount(endpoint.flatten(),minlength=4))
                landmarks[hour] = dict(any_mixed=int(any_mixed.sum()),original_mixed=int(original_mixed.sum()),
                                       classes=counts.tolist(),destinations=dest,
                                       ligand_min_median_max=range_median(ligand[hour-72]))
            comparisons[condition,level] = (metrics,new[-1].copy())
            native=comparisons["live",level][0]
            contrasts={key:paired(occurred(key,metrics[key]),occurred(key,native[key])) for key in EVENTS}
            for key in ("any_first","original_first","any_first_durable_start","original_first_durable_start"):
                both=(metrics[key]>=0)&(native[key]>=0)
                contrasts[key].update(paired_time_differences=range_median(metrics[key][both]-native[key][both]),
                                      jointly_observed=int(both.sum()))
            summary[name] = dict(events=events,landmarks=landmarks,versus_live=contrasts,
                                 ligand_median_curve=np.median(ligand,axis=1).tolist())
            if lv==0:
                for h in W.HISTORIES:
                    row=dict(condition=condition,history=int(h),ligand_at_start=float(ligand[0,h]),
                             live_exposure_matched_constant=float(target_mean[h]))
                    row.update({k:int(metrics[k][h]) for k in EVENTS})
                    histories.append(row)
                    for c in W.CELLS:
                        cells.append(dict(condition=condition,history=int(h),cell=int(c),
                                          tag_at_withdrawal=P.CLASSES[tags[h,c]],
                                          at_branch=P.CLASSES[new[0,h,c]],at_336=P.CLASSES[new[-1,h,c]]))
    refinements={}
    for condition in R.CONDITIONS:
        (a,ca),(b,cb)=(comparisons[condition,level] for level in R.LEVELS)
        flips={key:int((occurred(key,a[key])!=occurred(key,b[key])).sum()) for key in EVENTS}
        cell_diff=int((ca!=cb).sum())
        times={}
        for key in ("any_first","original_first","any_first_durable_start","original_first_durable_start"):
            both=(a[key]>=0)&(b[key]>=0)
            times[key]=range_median(np.abs(a[key][both]-b[key][both]))
        refinements[condition]=dict(membership_disagreements=flips,endpoint_cell_disagreements=cell_diff,
                                    absolute_time_differences=times)
        if max(flips.values())>2 or cell_diff/ca.size>.03:
            flags.append(condition)
    write_csv("histories.csv",histories)
    write_csv("cells.csv",cells)
    assert len(histories)==4*48 and len(cells)==4*48*16
    S.write(R.OUT / "assessment.json",dict(conditions=summary,refinements=refinements,flags=flags,runs=runs,
                                           tables={n:S.sha(R.OUT/n) for n in ("histories.csv","cells.csv")}))
    print("Completed independent group recount; refinement flags:",flags,flush=True)


if __name__=="__main__":
    run()
