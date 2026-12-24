"""Score uninterrupted same-cell persistence, endpoint recovery and the duration of returns."""
import csv

import numpy as np

from benchmarks.stage_response import long_kinetics_withdrawal as L
from benchmarks.stage_response import subset_kinetics_withdrawal_score as P

W, S = L.W, L.S


def group(cells):
    """Each argument holds masks for the two bands, time x history x cell or history x cell."""
    n, g = cells
    return (n.sum(axis=-1) >= 2) & (g.sum(axis=-1) >= 2)


def runs(events):
    counts = np.zeros_like(events, dtype=np.int32)
    counts[0] = events[0]
    for k in range(1, len(events)):
        counts[k] = np.where(events[k], counts[k-1] + 1, 0)
    return counts


def first_hour(events, hours):
    return np.where(events.any(axis=0), hours[np.argmax(events, axis=0)], -1)


def history_metrics(series, tags):
    result = {}
    for name, original_only in (("any", False), ("original", True)):
        masks = [series[73:] == i for i in (0, 1)]
        if original_only:
            masks = [mask & (tags == i) for i, mask in enumerate(masks)]
        mixed = group(masks)
        stable = group([runs(m) >= 25 for m in masks])
        hours = np.arange(73, 337)
        first = first_hour(mixed, hours)
        complete = first_hour(stable, hours)
        result.update({f"{name}_first": first,
                       f"{name}_first_durable_start": np.where(complete >= 0, complete - 24, -1),
                       f"{name}_longest_mixed_readings": runs(mixed).max(axis=0),
                       f"{name}_at_end": mixed[-1],
                       f"{name}_final_24h_fixed_cells": stable[-1]})
    original = [tags == i for i in (0, 1)]
    for start in (0, 72):
        persistent = [original[i] & (series[start:] == i).all(axis=0) for i in (0, 1)]
        result[f"original_uninterrupted_from_{start}"] = group(persistent)
    result["original_at_both_72_336_same_ids"] = group([
        original[i] & (series[72] == i) & (series[-1] == i) for i in (0, 1)])
    return result


def summarize(metrics):
    out = {}
    for field, values in metrics.items():
        if "_first" in field:
            observed = values[values >= 0]
            out[field] = dict(n=len(observed), hours=np.quantile(observed,[0,.5,1]).tolist() if len(observed) else [])
        elif field.endswith("readings"):
            out[field] = int(values.max())
        else:
            out[field] = int(values.sum())
    return out


def write_rows(name, rows):
    with (L.OUT / name).open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def independent_history_check(series, tags, metrics):
    # Independently recalculate the first mixed and first same-ID 24-hour episode for every history.
    for h in W.HISTORIES:
        for name in ("any", "original"):
            allowed = [(tags[h] == i) if name == "original" else np.ones(16, bool) for i in (0, 1)]
            bands = [(series[73:, h] == i) & allowed[i] for i in (0,1)]
            occupied = np.flatnonzero((bands[0].sum(1) >= 2) & (bands[1].sum(1) >= 2))
            first = 73 + int(occupied[0]) if occupied.size else -1
            windows = [np.lib.stride_tricks.sliding_window_view(b,25,axis=0).all(axis=-1) for b in bands]
            stable = np.flatnonzero((windows[0].sum(1) >= 2) & (windows[1].sum(1) >= 2))
            first_stable = 73 + int(stable[0]) if stable.size else -1
            assert first == metrics[f"{name}_first"][h] and first_stable == metrics[f"{name}_first_durable_start"][h]


def cell_rows(label, series, tags):
    for h in W.HISTORIES:
        for c in W.CELLS:
            tag = tags[h,c]
            row = dict(set=label,history=int(h),cell=int(c),original=P.CLASSES[tag])
            for bi, branch in enumerate(W.BRANCHES):
                path = series[bi,:,h,c]
                for hour in L.LANDMARKS:
                    row[f"{branch}_{hour}"] = P.CLASSES[path[hour]]
                departures = np.flatnonzero(path != tag)
                row[f"{branch}_first_departure"] = int(departures[0]) if departures.size else -1
                row[f"{branch}_uninterrupted_72_336"] = int((path[72:] == tag).all())
                row[f"{branch}_final_24h"] = int((path[-25:] == tag).all())
            yield row


def run():
    L.verify()
    runs_record = S.read(L.OUT / "runs.json")
    assert runs_record["pin"] == S.sha(L.PIN)
    prior = S.read(W.OUT / "assessment.json")
    summary, flags, history_rows, cells = {}, [], [], []
    for label in W.MASKS:
        path = L.OUT / f"{label}.npz"
        assert S.sha(path) == runs_record["arms"][label]["sha256"]
        with np.load(path) as fresh, np.load(W.OUT / f"{label}.npz") as parent:
            np.testing.assert_array_equal(fresh["hours"], L.HOURS)
            np.testing.assert_array_equal(fresh["gains"],parent["gains"])
            old = P.classify(parent["states"][:,L.AGE])
            new = P.classify(fresh["states"])
            np.testing.assert_array_equal(old[:,:,-1],new[:,:,0])
            classes = np.concatenate((old[:,:,:-1],new),axis=2)
        assert classes.shape == (2,2,337,48,16)
        levels = {}
        events = {}
        for lv, level in enumerate(("fine","coarse")):
            series = classes[lv]
            tags = series[0,0]
            np.testing.assert_array_equal(tags, series[1,0])
            landmarks = {}
            for hour in L.LANDMARKS:
                landmarks[hour] = dict(tags={P.CLASSES[i]: P.comparison(tags, series, i, hour) for i in (0,1)},
                                       groups=P.populations(tags,series,hour))
            assert landmarks[72]["groups"] == prior["cases"][f"{label}-40"][level]["72"]["populations"]
            assert landmarks[72]["tags"] == prior["cases"][f"{label}-40"][level]["72"]["tags"]
            branches = {}
            for bi, branch in enumerate(W.BRANCHES):
                metrics = history_metrics(series[bi],tags)
                events[level,branch] = metrics
                independent_history_check(series[bi],tags,metrics)
                cell_metrics = {}
                for i, tag in enumerate(P.CLASSES[:2]):
                    original = tags == i
                    at72 = original & (series[bi,72] == i)
                    matched_end = at72 & (series[bi,-1] == i)
                    cell_metrics[tag] = dict(original=int(original.sum()), eligible_at_72=int(at72.sum()),
                              at_both=int(matched_end.sum()), uninterrupted_extension=int((at72 & (series[bi,72:] == i).all(axis=0)).sum()),
                              uninterrupted_total=int((original & (series[bi] == i).all(axis=0)).sum()),
                              original_final_24h=int((original & (series[bi,-25:] == i).all(axis=0)).sum()))
                branches[branch] = dict(histories=summarize(metrics),cells=cell_metrics)
                if level == "fine":
                    for h in W.HISTORIES:
                        history_rows.append(dict(set=label,branch=branch,history=int(h),
                                           **{key:int(arr[h]) for key,arr in metrics.items()}))
            if level == "fine":
                cells.extend(cell_rows(label, series, tags))
            levels[level] = dict(landmarks=landmarks,branches=branches)
        refinements = {}
        for bi, branch in enumerate(W.BRANCHES):
            aa,bb = events["fine",branch],events["coarse",branch]
            flips = {}
            for key in aa:
                if key.endswith("readings"):
                    continue
                a,b = aa[key],bb[key]
                if "_first" in key:
                    a,b = a>=0,b>=0
                flips[key]=int((a!=b).sum())
            diffs=[]
            for tag in P.CLASSES[:2]:
                a,b = (levels[level]["landmarks"][336]["tags"][tag] for level in ("fine","coarse"))
                diffs.append(abs(a[branch]["kept"]/a["cells"] - b[branch]["kept"]/b["cells"]))
            class_flips=int((classes[0,bi,-1]!=classes[1,bi,-1]).sum())
            failed = [key for key,count in flips.items() if count>2]
            if failed or class_flips/768>.03 or max(diffs)>.03:
                flags.append(dict(set=label, branch=branch, group_fields=failed, cell_flags=class_flips/768>.03 or max(diffs)>.03))
            refinements[branch] = dict(group_flips=flips, endpoint_cell_disagreements=class_flips,
                                        max_retention_rate_difference=max(diffs))
        summary[label] = dict(levels=levels,refinement=refinements)
    write_rows("cells.csv",cells)
    write_rows("histories.csv",history_rows)
    assert len(cells)==3*48*16 and len(history_rows)==3*2*48
    S.write(L.OUT / "assessment.json", dict(cases=summary, runs=runs_record, flags=flags,
                                            csv_sha256={n:S.sha(L.OUT/n) for n in ("cells.csv","histories.csv")}))
    print("Completed independent recovery recount; refinement flags:",flags,flush=True)


if __name__ == "__main__":
    run()
