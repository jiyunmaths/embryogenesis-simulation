"""Score each absolute concentration against observed hourly marker trajectories."""
import csv
import json

import numpy as np

from benchmarks.stage_response import lower_ligand_gata6_absolute as study
from benchmarks.stage_response.lower_ligand_gata6_fraction_score import NAMES, write_table

prior = study.prior


def panel_result(panel, ticks, rows):
    design = prior.triple.load_npz(prior.omission.design(panel))
    raw = prior.triple.load_npz(study.OUT / f"{panel}.npz")
    np.testing.assert_array_equal(raw["tick"], ticks)
    for key in prior.triple.IDS:
        np.testing.assert_array_equal(raw[key], [int(row[key]) for row in rows])
    bands = raw["bands"]
    assert bands.shape == (len(ticks), len(rows), prior.parent.END+1)
    assert np.all(bands[:, :, 0] == 2) and np.isfinite(raw["drift"]).all()
    marker = prior.circuit.classify(np.moveaxis(bands[:, :, -25:], -1, 0), raw["drift"])
    outcome = np.where((marker == 2) & (bands != 2).any(axis=-1), prior.EXCURSION, marker)
    levels = ticks / study.SCALE
    lo, hi = study.old_brackets(panel, design, rows)
    # The fractional experiment predicts outcomes only outside its measured brackets.
    inconsistent = ((levels[:, None] <= lo) & (outcome != 0) |
                    (levels[:, None] >= hi) & (outcome != 2))
    unanimous_n = levels[(outcome == 0).all(axis=1)]
    unanimous_dp = levels[(outcome == 2).all(axis=1)]
    mixed = (outcome == 0).any(axis=1) & (outcome == 2).any(axis=1)
    summary = dict(
        runs=outcome.size, outcome_counts={NAMES[i]: int((outcome == i).sum()) for i in range(len(NAMES))},
        n_mixed_levels=int(mixed.sum()),
        mixed_range=levels[mixed][[0, -1]].tolist() if mixed.any() else [],
        highest_all_nanog=float(unanimous_n[-1]) if unanimous_n.size else None,
        lowest_all_double_positive=float(unanimous_dp[0]) if unanimous_dp.size else None,
        outside_old_brackets=int(((levels[:, None] <= lo) | (levels[:, None] >= hi)).sum()),
        disagreements_outside_old_brackets=int(inconsistent.sum()))
    return design, outcome, summary


def score():
    prior.parent.check(study.PIN)
    manifest = study.OUT / "run.json"
    prior.parent.check(manifest)
    assert json.loads(manifest.read_text())["registration"] == prior.p.digest(study.PIN)
    ticks = np.array(json.loads(study.PIN.read_text())["common_ticks"])
    with study.PAIR_TABLE.open() as stream:
        inputs = list(csv.DictReader(stream))
    panels = {panel: panel_result(panel, ticks, inputs) for panel in prior.PANELS}
    fine, primary, _ = panels["fine"]
    thresholds = [{key: int(fine[key][j]) for key in prior.triple.IDS} for j in range(len(inputs))]
    level_rows = []
    for panel, (design, outcome, summary) in panels.items():
        y0 = design["x"][0]
        for j, row in enumerate(thresholds):
            y = outcome[:, j]
            changes = np.flatnonzero(np.diff(y) != 0)
            simple = len(changes) == 1 and y[0] == 0 and y[-1] == 2
            if panel == "fine":
                row.update(start_nanog=y0[j, 1], start_receptor=y0[j, 2], start_erk=y0[j, 3])
            row[panel+"_transitions"] = len(changes)
            for key, offset in (("last_nanog", 0), ("first_persistent", 1)):
                row[panel+"_"+key] = f"{ticks[changes[0]+offset]/study.SCALE:.6f}" if simple else ""
        for tick, y in zip(ticks, outcome, strict=True):
            row = dict(panel=panel, gata6=f"{tick/study.SCALE:.6f}")
            for code in (0, 2):
                row[NAMES[code]+"_count"] = int((y == code).sum())
                row[NAMES[code]+"_pair_ids"] = " ".join(map(str, design["pair"][y == code]))
            row["other_pairs_and_outcomes"] = " ".join(
                f"{pair}={NAMES[code]}" for pair, code in zip(design["pair"], y, strict=True)
                if code not in (0, 2))
            level_rows.append(row)
        summary["single_N_to_DP_transitions"] = sum(bool(r[panel+"_first_persistent"]) for r in thresholds)
        summary["assignments_differing_from_fine"] = int((outcome != primary).sum())
        summary["pairs_differing_from_fine"] = int((outcome != primary).any(axis=0).sum())
    study.REVIEW.mkdir(parents=True, exist_ok=True)
    write_table(study.REVIEW/"pair_thresholds.csv", thresholds)
    write_table(study.REVIEW/"outcomes_by_level.csv", level_rows)
    prior.p.write_json(study.REVIEW/"assessment.json",
                       dict(common_levels=len(ticks), pairs=len(inputs),
                            panels={name: info[2] for name, info in panels.items()}))


if __name__ == "__main__":
    score()
