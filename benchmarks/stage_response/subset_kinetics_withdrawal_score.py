"""Read the saved states, classify cells independently and retain paired cell and history outcomes."""
import csv

import numpy as np

from benchmarks.stage_response import subset_kinetics_withdrawal as W

S = W.S
CLASSES = ("NANOG", "GATA6", "coactive", "intermediate")
BOOT = np.random.default_rng(20261203).integers(0, 48, (10_000, 48))


def classify(x):
    g, n = (x[..., :2] / S.BOUNDS[:2]).transpose((-1,) + tuple(range(x.ndim - 1)))
    c = np.full(g.shape, 3, np.int8)
    c[(g >= .25) & (n >= .25)] = 2
    c[(g >= .8) & (n <= .1)] = 1
    c[(n >= .8) & (g <= .1)] = 0
    np.testing.assert_array_equal(c, S.classify(x))
    return c


def comparison(base, classes, tag, hour):
    eligible = base == tag
    denominators = eligible.sum(axis=1)
    total = int(denominators.sum())
    if not total:
        raise ValueError("No eligible cells for registered comparison")
    counts = []
    kept_per_history = []
    for series in classes:
        end = series[hour]
        kept = eligible & (end == tag)
        persistent = eligible & (series[:hour + 1] == tag).all(axis=0)
        late = eligible & (series[hour - 8:hour + 1] == tag).all(axis=0)
        destinations = np.bincount(end[eligible], minlength=4)
        assert destinations.sum() == total and int(destinations[tag]) == int(kept.sum())
        counts.append(dict(destinations=destinations.tolist(), kept=int(kept.sum()),
                           uninterrupted=int(persistent.sum()), late_window=int(late.sum()),
                           left_then_returned=int((kept & ~persistent).sum())))
        kept_per_history.append(kept.sum(axis=1))
    difference = kept_per_history[1] - kept_per_history[0]
    boot_difference = difference[BOOT].sum(axis=1) / denominators[BOOT].sum(axis=1)
    return dict(cells=total, eligible_histories=int((denominators > 0).sum()),
                maintained=counts[0], restored=counts[1],
                delta=float(difference.sum() / total), delta_ci=np.quantile(boot_difference, [.025, .975]).tolist())


def populations(base, classes, hour):
    initially_mixed = ((base == 0).sum(1) >= 2) & ((base == 1).sum(1) >= 2)
    result = {"initially_mixed": int(initially_mixed.sum())}
    for name, series in zip(W.BRANCHES, classes, strict=True):
        end = series[hour]
        endpoint = ((end == 0).sum(1) >= 2) & ((end == 1).sum(1) >= 2)
        same_tags = (((end == 0) & (base == 0)).sum(1) >= 2) & (((end == 1) & (base == 1)).sum(1) >= 2)
        assert (same_tags <= initially_mixed).all()
        result[name] = dict(mixed=int(endpoint.sum()), initially_mixed_still_mixed=int((endpoint & initially_mixed).sum()),
                            original_tags=int(same_tags.sum()))
    return result


def cell_records(label, age, classes):
    base = classes[0, 0]
    for h in W.HISTORIES:
        for c in W.CELLS:
            start = base[h, c]
            row = dict(set=label, withdrawal_hour=age, history=int(h), cell=int(c), initial=CLASSES[start])
            for name, series in zip(W.BRANCHES, classes, strict=True):
                trace = series[:, h, c]
                for hour in (24, 48, 72):
                    row[f"{name}_plus_{hour}h"] = CLASSES[trace[hour]]
                exits = np.flatnonzero(trace != start)
                row[f"{name}_first_exit_hour"] = int(exits[0]) if exits.size else ""
                row[f"{name}_same_last_8h"] = int((trace[-9:] == start).all())
            yield row


def run():
    W.verify()
    runs = S.read(W.OUT / "runs.json")
    assert runs["registration"] == S.sha(W.PIN)
    result, flags, rows = {}, [], []
    for label in W.MASKS:
        path = W.OUT / f"{label}.npz"
        assert S.sha(path) == runs["arms"][label]["sha256"]
        with np.load(path) as data:
            np.testing.assert_array_equal(data["histories"], W.HISTORIES)
            np.testing.assert_array_equal(data["cells"], W.CELLS)
            np.testing.assert_array_equal(data["hours"], W.HOURS)
            np.testing.assert_array_equal(data["branches"], W.BRANCHES)
            np.testing.assert_array_equal(data["dt"], [W.H.FINE, W.COARSE])
            classes = classify(data["states"])
        assert classes.shape == (2, 2, 2, 73, 48, 16)
        for ai, age in enumerate(W.AGES):
            key = f"{label}-{age}"
            by_level = []
            for lv in (0, 1):
                series = classes[lv, ai]
                base = series[0, 0]
                np.testing.assert_array_equal(base, series[1, 0])
                by_level.append({str(hour): dict(populations=populations(base, series, hour),
                                                  tags={CLASSES[tag]: comparison(base, series, tag, hour) for tag in (0, 1)})
                                 for hour in (24, 48, 72)})
            primary, coarse = (level["72"] for level in by_level)
            disag = dict(start=int((classes[0, ai, 0, 0] != classes[1, ai, 0, 0]).sum()))
            rate_diff = {}
            for b, branch in enumerate(W.BRANCHES):
                disag[branch] = int((classes[0, ai, b, -1] != classes[1, ai, b, -1]).sum())
                for tag in CLASSES[:2]:
                    a, z = primary["tags"][tag], coarse["tags"][tag]
                    rate_diff[f"{tag}_{branch}"] = abs(a[branch]["kept"] / a["cells"] - z[branch]["kept"] / z["cells"])
            if max(disag.values()) / (48 * 16) > .03 or max(rate_diff.values()) > .03:
                flags.append(key)
            result[key] = dict(fine=by_level[0], coarse=by_level[1], class_disagreements=disag,
                               endpoint_retention_fraction_discrepancies=rate_diff)
            rows.extend(cell_records(label, age, classes[0, ai]))
    assert len(rows) == 3 * 2 * 48 * 16
    out = W.OUT / "cell_transitions.csv"
    with out.open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    # Independently recount from the cell-level deliverable, including branch destinations and excursions.
    with out.open(newline="") as f:
        records = list(csv.DictReader(f))
    assert len({(r["set"],r["withdrawal_hour"],r["history"],r["cell"]) for r in records}) == len(rows)
    for label in W.MASKS:
        for age in W.AGES:
            for tag in CLASSES[:2]:
                selected = [r for r in records if (r["set"], r["withdrawal_hour"], r["initial"]) == (label, str(age), tag)]
                for hour in (24, 48, 72):
                    estimates = result[f"{label}-{age}"]["fine"][str(hour)]["tags"][tag]
                    assert estimates["cells"] == len(selected)
                    for branch in W.BRANCHES:
                        destinations = [r[f"{branch}_plus_{hour}h"] for r in selected]
                        assert estimates[branch]["destinations"] == [destinations.count(v) for v in CLASSES]
                        uninterrupted = sum(r[f"{branch}_first_exit_hour"] == "" or
                                            int(r[f"{branch}_first_exit_hour"]) > hour for r in selected)
                        assert estimates[branch]["uninterrupted"] == uninterrupted
                        if hour == 72:
                            assert estimates[branch]["late_window"] == sum(int(r[f"{branch}_same_last_8h"]) for r in selected)
    S.write(W.OUT / "assessment.json", dict(cases=result, runs=runs, flags=flags, cell_table_sha256=S.sha(out)))
    print("Recount complete. Refinement flags:", flags, flush=True)


if __name__ == "__main__":
    run()
