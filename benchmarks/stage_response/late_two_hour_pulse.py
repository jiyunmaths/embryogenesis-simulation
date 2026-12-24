"""Predict a late two-hour pulse from separate pretreatment and four-hour groups."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

import stage_inhibition_pulse as source

PROTOCOL = source.ROOT / "docs/late_two_hour_pulse_protocol.md"
TRAIN = {
    "start4": source.TRAIN["early_vehicle"],
    "start6": ("Fig. 2C", "t=6h", 50, 57),
    "vehicle": source.TEST["late_vehicle"],
    "pulse4": source.TEST["late_inhib"],
}
TARGET = {"pulse2": ("Fig. 4C", "FGF/ERK inhibition-b", 19, 25)}
N_TEST = TARGET["pulse2"][3] - TARGET["pulse2"][2] + 1
MARKERS = ("GATA6_positive", "double_positive")


def class_fractions(rows):
    # Project workbook reader orders count columns as NANOG-only, G-only, both, ICM.
    return (rows[:, [1, 2, 0]] / rows[:, 3, None]).mean(axis=0)


def generator(k1, k2, sequential):
    return np.array([[-k1, 0, 0], [k1 if sequential else 0, -k2, 0],
                     [0 if sequential else k1, k2, 0]])


def fit_propagator(start, end, sequential):
    if not 0 < end[0] <= start[0] or not (start[1] > 0 and end[1] > 0):
        raise ValueError("Training endpoints incompatible with a finite clearance-rate fit")
    k1 = np.log(start[0] / end[0]) / 4
    if sequential:
        def mismatch(k2):
            return (expm(4 * generator(k1, k2, True)) @ start)[1] - end[1]

        hi = 1.
        while hi < 2**16 and mismatch(hi) > 0:
            hi *= 2
        k2 = brentq(mismatch, 0., hi, xtol=1e-14)
    else:
        if end[1] > start[1]:
            raise ValueError("Double-positive fraction increases under independent clearance")
        k2 = np.log(start[1] / end[1]) / 4
    return generator(k1, k2, sequential)


def advance(matrix, start, duration):
    endpoint = expm(duration * matrix) @ start
    ode = solve_ivp(lambda t, state: matrix @ state, (0, duration), start, method="DOP853",
                    atol=1e-13, rtol=1e-12)
    if not ode.success:
        raise RuntimeError(ode.message)
    np.testing.assert_allclose(endpoint, ode.y[:, -1], atol=1e-11, rtol=0)
    np.testing.assert_allclose(endpoint.sum(), 1., atol=1e-13)
    if np.min(endpoint) < -1e-13:
        raise ValueError("Negative class fraction")
    return endpoint


def named(values):
    return dict(zip(MARKERS, map(float, values), strict=True))


def make_forecast(groups):
    states = {k: class_fractions(v) for k, v in groups.items()}
    sizes = {k: float(v[:, 3].mean()) for k, v in groups.items()}
    expected_size = (sizes["vehicle"] + sizes["pulse4"]) / 2
    predictions, rates = {}, {}
    for name, sequential in [("sequential", True), ("direct", False)]:
        matrix = fit_propagator(states["start4"], states["pulse4"], sequential)
        np.testing.assert_allclose(advance(matrix, states["start4"], 4.), states["pulse4"], atol=1e-12, rtol=0)
        predictions[name] = advance(matrix, states["start6"], 2.)
        rates[name] = [-matrix[0, 0], -matrix[1, 1]]
    predictions["linear_midpoint"] = (states["vehicle"] + states["pulse4"]) / 2
    predictions["vehicle"] = states["vehicle"]
    predictions["complete_conversion"] = np.array([0., 0., 1.])
    readouts = {}
    for name, (g, both, _) in predictions.items():
        fractions = np.array([g + both, both])
        readouts[name] = {"fraction": named(fractions), "cells_per_embryo": named(fractions * expected_size),
                          "total_cells": named(fractions * expected_size * N_TEST)}
    return {"training_embryos": {k: len(v) for k, v in groups.items()},
            "training_compositions_G_only_both_N_only": {k: v.tolist() for k, v in states.items()},
            "training_mean_ICM": sizes, "rates_per_hour": rates, "test_embryos_by_layout": N_TEST,
            "expected_ICM_per_embryo": expected_size, "models": readouts}


def score(rows, forecast):
    if len(rows) != N_TEST:
        raise ValueError("Test arm size differs from source layout")
    counts = np.column_stack((rows[:, 1] + rows[:, 2], rows[:, 2]))
    fractions = counts / rows[:, 3, None]
    mean = fractions.mean(axis=0)
    rng = np.random.default_rng(20261121)
    draws = fractions[rng.integers(len(rows), size=(10_000, len(rows)))].mean(axis=1)
    evaluation = {}
    for model, pred in forecast["models"].items():
        error = 100 * (np.array([pred["fraction"][k] for k in MARKERS]) - mean)
        evaluation[model] = {"predicted_minus_observed_pp": named(error),
                             "both_within_10pp": bool(np.all(np.abs(error) <= 10))}
    return {"observed_fraction": named(mean), "embryos": len(rows), "total_ICM": int(rows[:, 3].sum()),
            "total_cells": dict(zip(MARKERS, map(int, counts.sum(axis=0)), strict=True)),
            "cells_per_embryo": named(counts.mean(axis=0)), "fraction_pooled_by_cell": named(counts.sum(axis=0) / rows[:, 3].sum()),
            "embryo_fraction_bootstrap_95": {k: np.quantile(draws[:, i], [.025, .975]).tolist() for i, k in enumerate(MARKERS)},
            "rows_G_positive_both_ICM": np.column_stack([counts, rows[:, 3]]).tolist(), "evaluation": evaluation}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=["forecast", "score"])
    parser.add_argument("workbook", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    if source.sha(args.workbook) != source.WORKBOOK_SHA:
        raise ValueError("Source workbook revision differs")
    forecast = make_forecast(source.read_groups(args.workbook, TRAIN))
    record = {"forecast": forecast, "sha256": {Path(p).name: source.sha(p)
              for p in (PROTOCOL, __file__, source.__file__, args.workbook)}}
    args.directory.mkdir(exist_ok=True, parents=True)
    frozen = args.directory / "forecast.json"
    output = frozen
    if args.phase == "score":
        if json.loads(frozen.read_text()) != record:
            raise ValueError("The frozen forecast, code or inputs have changed")
        rows = source.read_groups(args.workbook, TARGET)["pulse2"]
        record = {"forecast_sha256": source.sha(frozen), **score(rows, forecast)}
        output = args.directory / "score.json"
    with output.open("x") as stream:
        json.dump(record, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(output)


if __name__ == "__main__":
    main()
