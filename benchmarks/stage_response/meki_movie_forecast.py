"""Forecast on-treatment marker profiles and compare by leave-one-treated-embryo-out."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize
from scipy.special import logsumexp, softmax

from embryo.tristable import TristableCircuit
from benchmarks.stage_response.calibrated_formation import ANCHORS
from live_reporter_matio_v2 import extract
from live_reporter_plain import validate_nodes_edges

ROOT = Path(__file__).resolve().parents[2]
REG = ROOT / "archive/study-launches/2026-11-26-meki-movie-forecast/registration.json"
CAL = ROOT / "archive/study-reviews/2026-11-23-icm-daughter-formation/result.json"
KINETICS = ROOT / "docs/fresh_identity_protocol.json"
NAMES = ["double_low", "NANOG_only", "GATA6_only", "double_positive"]
HOURS = (8, 16)
MODES = ("transported", "raw")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_new(path, record):
    with path.open("x") as stream:
        json.dump(record, stream, indent=2, allow_nan=False)
        stream.write("\n")


def marker_class(x):
    return (x[..., 0] >= .5).astype(int) + 2 * (x[..., 1] >= .5).astype(int)


def scale(raw, transform):
    return (raw - transform["low"]) / (np.array(transform["high"]) - transform["low"])


def load_movie(path):
    cols, edges, _, _ = extract(path)
    names = cols["Name"]
    graph = validate_nodes_edges(names, edges, {k: v for k, v in cols.items() if k != "Name"})
    if graph["gap_edges"]:
        raise ValueError("Unexpected temporal gap")
    frames = np.array([int(s.split("_")[0]) for s in names])
    raw = np.column_stack((cols["Nanog_raw"], cols["Gata6_raw"]))
    valid = np.isfinite(raw).all(axis=1)
    entry = frames[valid].min()
    enrolled = np.flatnonzero((frames == entry) & valid)
    return names, frames, edges, raw, int(entry), enrolled


def transform_from_entry(entry, ref, mode):
    low, high = (np.array([ref["diagnostics"][c][group + "_median"] for c in ("NANOG", "GATA6")])
                 for group in ("negative", "positive"))
    if mode == "transported":
        q1, med, q3 = np.quantile(entry, [.25, .5, .75], axis=0)
        iqr = q3 - q1
        if np.any(iqr <= 0):
            raise ValueError("No baseline interquartile range for transfer")
        ratio = iqr / ref["baseline_iqr"]
        low, high = [med + (v - ref["baseline_median"]) * ratio for v in (low, high)]
        cutoff = med + iqr * ref["standardized_cutoffs"]
    else:
        cutoff = ref["raw_cutoffs"]
    np.testing.assert_allclose((low + high) / 2, cutoff, atol=1e-11, rtol=0)
    return {"low": low.tolist(), "high": high.tolist(), "cutoffs": np.asarray(cutoff).tolist()}


def circuit_forecasts(readings, config):
    cell = TristableCircuit(config["parameters"], config["common_signal"])
    # The NG anchors are in reporter order. The cell RHS takes G, N, R, E.
    mapped = ANCHORS[0] + readings * (ANCHORS[1] - ANCHORS[0])
    bounded = np.clip(mapped, 0, cell.upper_bounds[[1, 0]])
    clipped = np.any(mapped != bounded, axis=1)
    times = np.array(HOURS) * np.log(2) / 2.3
    ends = {}
    max_difference = 0.
    for condition, erk in (("circuit", 0.), ("residual_erk", config["initial_cell"][3])):
        solutions = []
        for n, g in bounded:
            start = [g, n, config["initial_cell"][2], erk]
            markers = []
            for method in ("DOP853", "Radau"):
                sol = solve_ivp(lambda t, y: cell.rhs(y, 0.), (0., times[-1]), start,
                                t_eval=times, method=method, atol=2e-10, rtol=2e-8)
                if not sol.success or np.any(sol.y < -1e-8) or np.any(sol.y.T > cell.upper_bounds + 1e-8):
                    raise ValueError(f"Invalid circuit solution with {method}")
                markers.append((sol.y[[1, 0]].T - ANCHORS[0]) / (ANCHORS[1] - ANCHORS[0]))
            difference = float(np.max(np.abs(markers[0] - markers[1])))
            max_difference = max(max_difference, difference)
            np.testing.assert_allclose(markers[0], markers[1], rtol=0, atol=1e-6)
            np.testing.assert_array_equal(marker_class(markers[0]), marker_class(markers[1]))
            solutions.append(markers[0])
        ends[condition] = np.asarray(solutions)
    return clipped, ends, max_difference


def forecast(source, out, reg):
    config = json.loads(KINETICS.read_text())
    ref = json.loads(CAL.read_text())["thresholds"]
    records = {}
    for filename in reg["movies"]:
        names, frames, _, raw, first, idx = load_movie(source / filename)
        stage = int(np.count_nonzero(frames == first))
        result = dict(entry=first, stage=stage, founder_names=names[idx].tolist(), entry_raw=raw[idx].tolist())
        for mode in MODES:
            transform = transform_from_entry(raw[idx], ref, mode)
            readings = scale(raw[idx], transform)
            clipped, predictors, difference = circuit_forecasts(readings, config)
            result[mode] = dict(transform=transform, readings=readings.tolist(), clipped=clipped.tolist(),
                                max_solver_difference=difference,
                                predictions={k: v.tolist() for k, v in predictors.items()})
        records[filename] = result
    write_new(out / "entry_forecasts.json", {"registration_sha256": sha(REG), "runner_sha256": sha(Path(__file__)),
                                             "horizons": HOURS, "classes": NAMES, "movies": records})


def endpoint_rows(source, filename, saved):
    names, frames, edges, raw, entry, idx = load_movie(source / filename)
    if entry != saved["entry"] or names[idx].tolist() != saved["founder_names"]:
        raise ValueError("Entry roster changed")
    np.testing.assert_array_equal(raw[idx], saved["entry_raw"])
    children = [[] for _ in names]
    for a, b in edges:
        if frames[a] > frames[b]:
            a, b = b, a
        children[a].append(b)
    live = {node: (i, 1.) for i, node in enumerate(idx)}
    lost = 0.
    rows, coverage = {}, {}
    for frame in range(entry + 1, entry + 4 * max(HOURS) + 1):
        next_gen = {}
        for parent, (founder, weight) in live.items():
            if not children[parent]:
                lost += weight
            for daughter in children[parent]:
                next_gen[daughter] = (founder, weight / len(children[parent]))
        live = next_gen
        if (frame - entry) not in [4 * h for h in HOURS]:
            continue
        h = (frame - entry) // 4
        seen = []
        missing = 0.
        for node, (founder, w) in live.items():
            if frames[node] != frame:
                raise ValueError("Lineage timed incorrectly")
            if np.isfinite(raw[node]).all():
                seen.append(dict(node=names[node], founder=founder, weight=w, raw=raw[node].tolist()))
            else:
                missing += w
        included = sum(row["weight"] for row in seen)
        np.testing.assert_allclose(included + missing + lost, len(idx), atol=1e-12)
        rows[h] = seen
        coverage[h] = dict(enrolled_founders=len(idx), observed_descendants=len(seen),
                           observed_founder_weight=included, lost_weight=lost, missing_marker_weight=missing)
    return rows, coverage


def make_examples(rows, saved, h, mode):
    founders = np.array([r["founder"] for r in rows])
    weight = np.array([r["weight"] for r in rows])
    obs = marker_class(scale(np.array([r["raw"] for r in rows]), saved[mode]["transform"]))
    markers = np.array(saved[mode]["readings"])[founders]
    x = np.column_stack((np.ones(len(rows)), np.full(len(rows), np.log2(saved["stage"] / 16)), markers))
    pred = {k: np.asarray(v)[founders, HOURS.index(h)] for k, v in saved[mode]["predictions"].items()}
    return dict(x=x, obs=obs, w=weight, pred=pred, initial=marker_class(markers))


def stage_model(train, test, augmented):
    def features(a):
        if augmented:
            return np.column_stack((a["x"], a["pred"]["circuit"]))
        return a["x"]
    x = np.concatenate([features(a) for a in train])
    y = np.eye(4)[np.concatenate([a["obs"] for a in train])]
    w = np.concatenate([a["w"] / a["w"].sum() / len(train) for a in train])

    def objective(flat):
        coef = flat.reshape(x.shape[1], 4)
        logits = x @ coef
        loss = w @ (logsumexp(logits, axis=1) - (y * logits).sum(axis=1))
        loss += .025 * np.sum(coef[1:] ** 2) + .01 * (logsumexp(coef[0]) - coef[0].mean())
        grad = x.T @ (w[:, None] * (softmax(logits, axis=1) - y))
        grad[0] += .01 * (softmax(coef[0]) - .25)
        grad[1:] += .05 * coef[1:]
        return loss, grad.ravel()
    fit = minimize(objective, np.zeros(x.shape[1] * 4), method="L-BFGS-B", jac=True,
                   options={"gtol": 1e-9, "ftol": 1e-13, "maxiter": 1000})
    if not fit.success or np.max(np.abs(fit.jac)) > 1e-5:
        raise ValueError(f"Baseline fit failed: {fit.message}")
    return np.argmax(features(test) @ fit.x.reshape(x.shape[1], 4), axis=1)


def tally(y, w):
    return np.bincount(y, weights=w, minlength=4)


def score_calls(obs, pred, w):
    actual, predicted = tally(obs, w), tally(pred, w)
    return dict(error=float(np.average(obs != pred, weights=w)),
                composition_tv=float(np.abs(actual - predicted).sum() / (2 * w.sum())),
                predicted_weights=predicted.tolist(),
                predicted_descendant_counts=np.bincount(pred, minlength=4).tolist())


def score(source, out):
    file = out / "entry_forecasts.json"
    entries = json.loads(file.read_text())
    if entries["registration_sha256"] != sha(REG) or entries["runner_sha256"] != sha(Path(__file__)):
        raise ValueError("Forecast pins changed")
    movies = entries["movies"]
    rows, cov = {}, {}
    for name, saved in movies.items():
        rows[name], cov[name] = endpoint_rows(source, name, saved)
    scores = {}
    for mode in MODES:
        scores[mode] = {}
        for h in HOURS:
            data = {m: make_examples(rows[m][h], movies[m], h, mode) for m in movies}
            per_movie = {}
            for name, test in data.items():
                train = [a for m, a in data.items() if m != name]
                counts = np.mean([tally(a["obs"], a["w"]) / a["w"].sum() for a in train], axis=0)
                calls = {k: marker_class(v) for k, v in test["pred"].items()}
                calls.update(stage_markers=stage_model(train, test, False),
                             stage_markers_plus_circuit=stage_model(train, test, True),
                             persistence=test["initial"], frequency=np.full(len(test["obs"]), counts.argmax()))
                groups = {}
                for group, mask in (("all", np.ones(len(test["obs"]), bool)), ("initial_DP", test["initial"] == 3)):
                    obs, w = test["obs"][mask], test["w"][mask]
                    groups[group] = dict(descendant_counts=np.bincount(obs, minlength=4).tolist(),
                                         observed_weights=tally(obs, w).tolist(),
                                         models={k: score_calls(obs, p[mask], w) for k, p in calls.items()} if len(obs) else {})
                per_movie[name] = groups
            scores[mode][h] = per_movie
    write_new(out / "score.json", dict(forecast_sha256=sha(file), classes=NAMES, coverage=cov, scores=scores))
    write_new(out / "linked_endpoints.json", rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("forecast", "score"))
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    reg = json.loads(REG.read_text())
    for path, pin in reg["inputs"].items():
        if sha(ROOT / path) != pin:
            raise ValueError(f"Changed registered input: {path}")
    for filename, pin in reg["movies"].items():
        if sha(args.source / filename) != pin:
            raise ValueError(f"Changed movie: {filename}")
    args.out.mkdir(exist_ok=True, parents=True)
    if args.phase == "forecast":
        forecast(args.source, args.out, reg)
    else:
        score(args.source, args.out)


if __name__ == "__main__":
    main()
