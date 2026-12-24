"""Bound double-positive founder outcomes using published, cross-sectional ICM counts."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from benchmarks.stage_response import stage_inhibition_pulse as source
from benchmarks.stage_response.late_marker_order import GROUPS as LATE_GROUPS


CLASSES = ["NANOG_only", "GATA6_only", "double_positive"]
DP = CLASSES.index("double_positive")
GROUPS = {**LATE_GROUPS, "start_4h": source.TRAIN["early_vehicle"],
          "pulse_4h": source.TEST["late_inhib"]}
PRIOR = source.ROOT / "archive/study-reviews/2026-11-21-late-two-hour-pulse"


def conditional_bounds(start, end):
    """Check sharp bounds against linear optimization over all joint distributions."""
    n = len(CLASSES)
    row_totals = np.kron(np.eye(n), np.ones(n))
    column_totals = np.tile(np.eye(n), (1, n))
    constraints = np.vstack((row_totals, column_totals))
    dp = start[DP]
    if dp <= 0:
        raise ValueError("Starting cohort has no double-positive cells")
    results = {}
    for j, label in enumerate(CLASSES):
        cost = np.zeros((n, n))
        cost[DP, j] = 1
        limits = [max(0., dp + end[j] - 1.) / dp, min(dp, end[j]) / dp]
        tables = []
        for sign, expected in zip((1, -1), limits, strict=True):
            fit = linprog(sign * cost.ravel(), A_eq=constraints, b_eq=np.r_[start, end],
                          bounds=(0, None), method="highs")
            if not fit.success:
                raise ValueError(fit.message)
            table = fit.x.reshape(n, n)
            np.testing.assert_allclose(table.sum(axis=1), start, rtol=0, atol=1e-12)
            np.testing.assert_allclose(table.sum(axis=0), end, rtol=0, atol=1e-12)
            np.testing.assert_allclose(table[DP, j] / dp, expected, rtol=0, atol=1e-12)
            if table.min() < -1e-12:
                raise ValueError("Negative probability in joint distribution")
            tables.append(table.tolist())
        results[label] = dict(bounds=limits, joint_at_min=tables[0], joint_at_max=tables[1])
    return results


def run(workbook):
    if source.sha(workbook) != source.WORKBOOK_SHA:
        raise ValueError("Unexpected workbook revision")
    counts = source.read_groups(workbook, GROUPS)
    fractions = {key: rows[:, :3] / rows[:, 3, None] for key, rows in counts.items()}
    means = {key: values.mean(axis=0) for key, values in fractions.items()}
    groups = {key: dict(embryos=len(rows), total_icm=int(rows[:, 3].sum()),
                        pooled_counts=rows[:, :3].sum(axis=0).tolist(),
                        embryo_mean_fraction=means[key].tolist())
              for key, rows in counts.items()}
    contrasts = {"two_hour_pulse": ("start", "pulse"), "two_hour_vehicle": ("start", "vehicle"),
                 "four_hour_pulse": ("start_4h", "pulse_4h")}
    ranges = {name: dict(start=a, end=b, profiles=conditional_bounds(means[a], means[b]))
              for name, (a, b) in contrasts.items()}
    # Vary each independent cross-sectional sample by resampling whole embryos.
    # This interval describes the estimated lower bound, not a fate probability.
    rng = np.random.default_rng(20261126)
    draws = 20000
    entry = fractions["start_4h"][:, DP]
    nanog_end = fractions["pulse_4h"][:, CLASSES.index("NANOG_only")]
    p = rng.choice(entry, size=(draws, len(entry)), replace=True).mean(axis=1)
    q = rng.choice(nanog_end, size=(draws, len(nanog_end)), replace=True).mean(axis=1)
    valid = p > 0
    lower = np.maximum(0., p[valid] + q[valid] - 1.) / p[valid]
    ranges["four_hour_pulse"]["NANOG_only_lower_bound_bootstrap"] = dict(
        seed=20261126, draws=draws, valid_draws=int(valid.sum()),
        percentile_95=np.quantile(lower, [.025, .975]).tolist())

    # Reuse the previously sealed population forecast. Evaluate all three exclusive
    # classes per embryo. This comparison has no pretreatment cell identities.
    forecast_file = PRIOR / "forecast.json"
    prior_score = json.loads((PRIOR / "score.json").read_text())
    if source.sha(forecast_file) != prior_score["forecast_sha256"]:
        raise ValueError("Historical forecast differs from its recorded score")
    forecast = json.loads(forecast_file.read_text())["forecast"]["models"]["sequential"]["fraction"]
    g_pos, dp = forecast["GATA6_positive"], forecast["double_positive"]
    predictions = {"sequential_population_rates": np.array([1 - g_pos, g_pos - dp, dp]),
                   "pretreatment_stage_composition": means["start"],
                   "age_matched_vehicle_composition": means["vehicle"]}
    errors = {}
    for name, predicted in predictions.items():
        tv = .5 * np.abs(fractions["pulse"] - predicted).sum(axis=1)
        errors[name] = dict(predicted_fractions=predicted.tolist(),
                            per_embryo_total_variation=tv.tolist(), mean_total_variation=float(tv.mean()))
    return dict(public_workbook_sha256=source.WORKBOOK_SHA, historical_forecast_sha256=source.sha(forecast_file),
                classes=CLASSES, groups=groups, founder_bounds=ranges,
                two_hour_all_icm_retrospective_scores=errors,
                held_out_founder_prediction={"status": "unscorable_no_linked_pretreatment_cells",
                                            "circuit_score": None, "stage_latest_markers_score": None})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = run(args.workbook)
    args.output.parent.mkdir(exist_ok=True, parents=True)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
