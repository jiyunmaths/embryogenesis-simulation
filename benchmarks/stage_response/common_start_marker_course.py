"""Recount fixed-embryo marker fractions at common treatment and fixation ages."""
import argparse
import json
from pathlib import Path

import numpy as np

import stage_inhibition_pulse as source


# Inclusive embryo rows in Bessonnard et al., Table S1. Hour zero is one shared
# untreated collection. Each later row describes different embryos.
GROUPS = {
    "start": ("Fig. 2C", "E3.25 t=0", 5, 12),
    "vehicle2": ("Fig. 2C", "t=2h", 19, 27),
    "vehicle4": source.TRAIN["early_vehicle"],
    "vehicle6": ("Fig. 2C", "t=6h", 50, 57),
    "vehicle8": source.TRAIN["eight_vehicle"],
    "inhib2": ("Fig.3C", "t=2 hours", 5, 12),
    "inhib4": source.TRAIN["early_inhib"],
    "inhib6": ("Fig.3C", "t=6 hours", 33, 43),
    "inhib8": source.TRAIN["eight_inhib"],
}
MARKERS = ("NANOG_positive", "GATA6_positive", "double_positive")


def embryo_fractions(rows):
    double = rows[:, 2] / rows[:, 3]
    values = np.column_stack((source.marker_fractions(rows), double))
    # Every ICM cell is in exactly one of the three published marker classes.
    np.testing.assert_allclose(values[:, 0] + values[:, 1] - double, 1.)
    return values


def named(values):
    return dict(zip(MARKERS, map(float, values), strict=True))


def analyze(inputs):
    if source.sha(inputs) != source.WORKBOOK_SHA:
        raise ValueError("Unexpected workbook revision")
    groups = source.read_groups(inputs, GROUPS)
    values = {key: embryo_fractions(rows) for key, rows in groups.items()}
    summaries = {}
    for key, rows in groups.items():
        summaries[key] = {
            "embryos": len(rows),
            "ICM_cells": int(rows[:, 3].sum()),
            "counts_N_only_G_only_both": rows[:, :3].sum(axis=0).tolist(),
            "mean_embryo_fraction": named(values[key].mean(axis=0)),
        }

    rng = np.random.default_rng(20261121)
    contrasts = {}
    for hours in (2, 4, 6, 8):
        treated = values[f"inhib{hours}"]
        vehicle = values[f"vehicle{hours}"]

        def resample(arm):
            idx = rng.integers(len(arm), size=(10000, len(arm)))
            return arm[idx].mean(axis=1)

        diff = 100 * (treated.mean(axis=0) - vehicle.mean(axis=0))
        draws = 100 * (resample(treated) - resample(vehicle))
        lo, hi = np.quantile(draws, [0.025, 0.975], axis=0)
        contrasts[hours] = {"treated_minus_vehicle_pp": named(diff),
                            "embryo_bootstrap_95_pp": [named(lo), named(hi)]}
    return {"workbook_sha256": source.WORKBOOK_SHA, "groups": summaries,
            "contrasts": contrasts, "unit": "embryo", "bootstrap_seed": 20261121,
            "resamples": 10000, "within_cell_marker_order_identifiable": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("result", type=Path)
    args = parser.parse_args()
    result = analyze(args.workbook)
    args.result.parent.mkdir(exist_ok=True, parents=True)
    with args.result.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")
