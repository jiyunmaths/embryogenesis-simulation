"""Score the frozen on-treatment circuit on continuous changes in linked descendants."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
PARENT = ROOT / "archive/study-reviews/2026-11-26-meki-movie-forecast"
REG = ROOT / "archive/study-launches/2026-11-26-meki-continuous-change/registration.json"
OUT = ROOT / "archive/study-reviews/2026-11-26-meki-continuous-change"
MARKERS = ("NANOG", "GATA6")
MODELS = ("circuit", "stage_markers", "no_change", "constant_endpoint")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def make_data(movie, observations, mode, hour_index):
    transform = movie[mode]["transform"]
    low, high = (np.array(transform[k]) for k in ("low", "high"))
    founders = np.asarray([r["founder"] for r in observations])
    weights = np.asarray([r["weight"] for r in observations])
    entry = np.asarray(movie[mode]["readings"])[founders]
    entry_raw = np.asarray(movie["entry_raw"])[founders]
    np.testing.assert_allclose(entry, (entry_raw - low) / (high - low), rtol=0, atol=1e-12)
    endpoint = (np.asarray([r["raw"] for r in observations]) - low) / (high - low)
    idx = np.arange(len(movie["founder_names"]))
    np.testing.assert_array_equal(np.unique(founders), idx)
    np.testing.assert_allclose(np.bincount(founders, weights=weights), np.ones(len(idx)))
    circuit = np.asarray(movie[mode]["predictions"]["circuit"])[founders, hour_index]
    name = np.asarray(movie["founder_names"])[founders]
    return dict(founders=founders, names=name, nodes=[r["node"] for r in observations],
                stage=movie["stage"], weights=weights, entry=entry, end=endpoint,
                y=endpoint - entry, circuit=circuit - entry, clipped=np.asarray(movie[mode]["clipped"])[founders],
                x=np.column_stack((np.ones(len(founders)), np.full(len(founders), np.log2(movie["stage"] / 16)), entry)))


def predictions(test, train):
    x = np.vstack([d["x"] for d in train])
    y = np.vstack([d["y"] for d in train])
    w = np.concatenate([d["weights"] / (len(train) * d["weights"].sum()) for d in train])
    coeff = np.linalg.solve(x.T @ (w[:, None] * x) + np.diag([0., .05, .05, .05]), x.T @ (w[:, None] * y))
    end = np.average(np.vstack([d["end"] for d in train]), axis=0, weights=w)
    return dict(circuit=test["circuit"], stage_markers=test["x"] @ coeff,
                no_change=np.zeros_like(test["entry"]), constant_endpoint=end - test["entry"]), coeff


def rank(a, b):
    a, b = np.round(a, 6), np.round(b, 6)
    if len(a) < 3 or min(len(np.unique(a)), len(np.unique(b))) < 2:
        return None
    return float(spearmanr(a, b).statistic)


def score_group(d, calls, mask):
    if not mask.any():
        return None
    w = d["weights"][mask]
    founders, inverse = np.unique(d["founders"][mask], return_inverse=True)
    group_weight = np.bincount(inverse, weights=w)

    def average_branches(values):
        return np.column_stack([np.bincount(inverse, weights=w * v) / group_weight for v in values[mask].T])

    obs_change = average_branches(d["y"])
    obs_end = average_branches(d["end"])
    metrics = {}
    for model, change in calls.items():
        mae = np.average(np.abs(change[mask] - d["y"][mask]), axis=0, weights=w)
        pred_change = average_branches(change)
        pred_end = average_branches(d["entry"] + change)
        metrics[model] = {k: dict(mae=float(mae[j]), rho_change=rank(pred_change[:, j], obs_change[:, j]),
                                  rho_end=rank(pred_end[:, j], obs_end[:, j]))
                          for j, k in enumerate(MARKERS)}
    result = dict(founders=len(founders), descendants=int(mask.sum()), metrics=metrics)
    result["gain"] = {k: metrics["stage_markers"][k]["mae"] - metrics["circuit"][k]["mae"] for k in MARKERS}
    return result


def main(out):
    reg = json.loads(REG.read_text())
    for filename, digest in reg["inputs"].items():
        if sha(ROOT / filename) != digest:
            raise ValueError(f"Registered source changed: {filename}")
    entries = json.loads((PARENT / "entry_forecasts.json").read_text())
    observed = json.loads((PARENT / "linked_endpoints.json").read_text())
    scores, summaries, records = {}, {}, []
    for mode in ("transported", "raw"):
        scores[mode], summaries[mode] = {}, {}
        for index, hour in enumerate(entries["horizons"]):
            data = {m: make_data(t, observed[m][str(hour)], mode, index) for m, t in entries["movies"].items()}
            scores[mode][hour] = {}
            for movie, d in data.items():
                calls, coef = predictions(d, [v for m, v in data.items() if m != movie])
                masks = dict(all=np.ones(len(d["y"]), dtype=bool), clipped=d["clipped"], unclipped=~d["clipped"])
                scores[mode][hour][movie] = dict(groups={g: score_group(d, calls, q) for g, q in masks.items()},
                                                 regression_coefficients=coef.tolist())
                for i, end_node in enumerate(d["nodes"]):
                    for j, marker in enumerate(MARKERS):
                        records.append(dict(calibration=mode, hours=hour, movie=movie.split("_")[0],
                                            founder=d["names"][i], descendant=end_node, stage=d["stage"],
                                            weight=d["weights"][i], marker=marker, clipped=int(d["clipped"][i]),
                                            entry=d["entry"][i, j], endpoint=d["end"][i, j], observed_change=d["y"][i, j],
                                            **{m: val[i, j] for m, val in calls.items()}))
            summaries[mode][hour] = {}
            for group in masks:
                items = [r["groups"][group] for r in scores[mode][hour].values() if r["groups"][group]]
                summaries[mode][hour][group] = {
                    k: dict(mean_mae={m: float(np.mean([r["metrics"][m][k]["mae"] for r in items])) for m in MODELS},
                            gain=float(np.mean([r["gain"][k] for r in items])),
                            paired_gains=[r["gain"][k] for r in items]) for k in MARKERS}
    out.mkdir(parents=True, exist_ok=True)
    with (out / "branch_predictions.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    with (out / "score.json").open("x") as stream:
        json.dump(dict(registration_sha256=sha(REG), runner_sha256=sha(Path(__file__)),
                       branch_table_sha256=sha(out / "branch_predictions.csv"), marker_order=MARKERS,
                       movie_order=list(entries["movies"]), summaries=summaries, scores=scores),
                  stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    main(parser.parse_args().output)
