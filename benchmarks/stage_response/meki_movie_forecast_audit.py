"""Recount endpoint ancestry backwards and refit stage baselines with a second optimizer."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp

from benchmarks.stage_response.meki_movie_forecast import HOURS, MODES, sha, write_new
from live_reporter_matio_v2 import extract


def reference_calls(train, test, augmented):
    def features(d):
        return d["augmented"] if augmented else d["base"]

    def loss(coef):
        w = coef.reshape(features(test).shape[1], 4)
        objective = .025 * np.square(w[1:]).sum() + .01 * (logsumexp(w[0]) - w[0].mean())
        for d in train:
            logits = features(d) @ w
            errors = logsumexp(logits, axis=1) - logits[np.arange(len(logits)), d["labels"]]
            objective += np.average(errors, weights=d["weights"]) / len(train)
        return objective

    fit = minimize(loss, np.zeros(features(test).shape[1] * 4), method="BFGS",
                   options={"gtol": 2e-7, "maxiter": 700})
    if np.max(np.abs(fit.jac)) > 1e-6:
        raise ValueError(f"Reference optimization failed: {fit.message}")
    return (features(test) @ fit.x.reshape(-1, 4)).argmax(axis=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    out = args.out
    forecasts = json.loads((out / "entry_forecasts.json").read_text())["movies"]
    score = json.loads((out / "score.json").read_text())
    linked = json.loads((out / "linked_endpoints.json").read_text())
    datasets = {}
    path_counts = {}
    for name, forecast in forecasts.items():
        c, edge, _, _ = extract(args.source / name)
        node = c["Name"]
        frames = np.array([int(s.split("_")[0]) for s in node])
        edges = sorted((min((i, j), key=frames.__getitem__), max((i, j), key=frames.__getitem__)) for i, j in edge)
        parent = {j: i for i, j in edges}
        child_count = np.bincount([i for i, j in edges], minlength=len(node))
        root_ids = {n: i for i, n in enumerate(forecast["founder_names"])}
        path_counts[name] = {}
        for h in HOURS:
            rows = {r["node"]: r for r in linked[name][str(h)]}
            raw, ids, weights = [], [], []
            for j in np.flatnonzero(frames == forecast["entry"] + 4 * h):
                val = np.array([c["Nanog_raw"][j], c["Gata6_raw"][j]])
                if not np.isfinite(val).all():
                    continue
                i, weight = j, 1.
                while frames[i] > forecast["entry"] and i in parent:
                    i = parent[i]
                    weight /= child_count[i]
                if node[i] not in root_ids:
                    continue
                founder = root_ids[node[i]]
                saved = rows.pop(node[j])
                assert saved["weight"] == weight and saved["founder"] == founder
                np.testing.assert_array_equal(val, saved["raw"])
                ids.append(founder)
                weights.append(weight)
                raw.append(val)
            assert not rows
            path_counts[name][h] = len(ids)
            ids, weights, raw = map(np.asarray, (ids, weights, raw))
            for mode in MODES:
                f = forecast[mode]
                threshold = np.asarray(f["transform"]["cutoffs"])
                masks = raw >= threshold
                y = masks[:, 0].astype(int) + 2 * masks[:, 1].astype(int)
                x = np.asarray(f["readings"])[ids]
                base = np.column_stack((np.ones(len(ids)), np.full(len(ids), np.log2(forecast["stage"] / 16)), x))
                sim = np.asarray(f["predictions"]["circuit"])[ids, HOURS.index(h)]
                datasets[mode, h, name] = dict(base=base, augmented=np.column_stack((base, sim)),
                                               labels=y, weights=weights, sim=sim, founders=ids)
    checks = 0
    summary = {}
    for mode in MODES:
        summary[mode] = {}
        for h in HOURS:
            errors = {}
            for name in forecasts:
                test = datasets[mode, h, name]
                train = [datasets[mode, h, m] for m in forecasts if m != name]
                calls = {k: reference_calls(train, test, aug) for k, aug in
                         (("stage_markers", False), ("stage_markers_plus_circuit", True))}
                calls["circuit"] = (test["sim"] >= .5).astype(int) @ [1, 2]
                masks = {"all": np.ones(len(test["weights"]), dtype=bool),
                         "initial_DP": np.all(test["base"][:, 2:] >= .5, axis=1)}
                for g, m in masks.items():
                    expected = score["scores"][mode][str(h)][name][g]
                    np.testing.assert_array_equal(np.bincount(test["labels"][m], minlength=4), expected["descendant_counts"])
                    if not m.any():
                        assert expected["models"] == {}
                        continue
                    for k, selected in calls.items():
                        prob = expected["models"][k]
                        weights = test["weights"][m]
                        err = np.average(selected[m] != test["labels"][m], weights=weights)
                        np.testing.assert_allclose(err, prob["error"], atol=1e-12, rtol=0)
                        count = np.bincount(selected[m], minlength=4, weights=weights)
                        np.testing.assert_allclose(count, prob["predicted_weights"], atol=1e-12, rtol=0)
                        np.testing.assert_array_equal(np.bincount(selected[m], minlength=4), prob["predicted_descendant_counts"])
                        checks += 1
                        if g == "all":
                            errors.setdefault(k, []).append(err)
            summary[mode][h] = {k: np.mean(v) for k, v in errors.items()}
    write_new(out / "audit.json", dict(checked_score_groups=checks, verified_descendant_paths=path_counts,
                                       mean_error=summary, score_sha256=sha(out / "score.json")))


if __name__ == "__main__":
    main()
