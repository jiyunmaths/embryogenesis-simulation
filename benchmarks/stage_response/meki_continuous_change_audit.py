"""Audit changes against native measurements and a separate founder-level ridge fit."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from statistics import correlation

import numpy as np
from scipy.stats import rankdata

from benchmarks.stage_response.meki_continuous_change import OUT, PARENT, REG, ROOT
from live_reporter_matio_v2 import extract


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_rank(a, b, expected):
    a, b = (np.round(q, 6) for q in (a, b))
    if len(a) < 3 or len(set(a)) == 1 or len(set(b)) == 1:
        assert expected is None
    else:
        np.testing.assert_allclose(correlation(rankdata(a), rankdata(b)), expected, atol=1e-12)


def audit(source, out):
    score = json.loads((out / "score.json").read_text())
    assert score["branch_table_sha256"] == digest(out / "branch_predictions.csv")
    assert score["registration_sha256"] == digest(REG)
    old = json.loads((PARENT / "entry_forecasts.json").read_text())
    pins = json.loads((ROOT / "archive/study-launches/2026-11-26-meki-movie-forecast/registration.json").read_text())
    endpoint_links = {}
    for filename, movie in old["movies"].items():
        assert digest(source / filename) == pins["movies"][filename]
        c, edges, _, _ = extract(source / filename)
        names = c["Name"]
        frame = np.array([int(n.split("_")[0]) for n in names])
        ng = np.column_stack((c["Nanog_raw"], c["Gata6_raw"]))
        children = np.zeros(len(names), dtype=int)
        parent = {}
        for i, j in edges:
            if frame[i] > frame[j]:
                i, j = j, i
            parent[j] = i
            children[i] += 1
        ids = {n: i for i, n in enumerate(movie["founder_names"])}
        for h in old["horizons"]:
            for leaf in np.flatnonzero(frame == movie["entry"] + 4 * h):
                i, w = leaf, 1.
                while frame[i] > movie["entry"] and i in parent:
                    i = parent[i]
                    w /= children[i]
                if names[i] in ids and np.isfinite(ng[leaf]).all():
                    endpoint_links[filename.split("_")[0], h, names[leaf]] = (names[i], w, ng[i], ng[leaf])
    with (out / "branch_predictions.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    groups = defaultdict(list)
    for r in rows:
        h = int(r["hours"])
        filename = next(f for f in old["movies"] if f.split("_")[0] == r["movie"])
        movie = old["movies"][filename]
        m = 0 if r["marker"] == "NANOG" else 1
        founder, w, entry, end = endpoint_links[r["movie"], h, r["descendant"]]
        assert r["founder"] == founder and float(r["weight"]) == w
        mode = r["calibration"]
        t = movie[mode]["transform"]
        low, high = t["low"][m], t["high"][m]
        observed = (end[m] - entry[m]) / (high - low)
        x0 = (entry[m] - low) / (high - low)
        root_id = movie["founder_names"].index(founder)
        fixed = movie[mode]["predictions"]["circuit"][root_id][old["horizons"].index(h)][m]
        np.testing.assert_allclose([float(r["entry"]), float(r["observed_change"]), float(r["circuit"])],
                                   [x0, observed, fixed - x0], rtol=0, atol=1e-12)
        groups[mode, h, filename, r["marker"]].append(r)
    assert len(rows) == len(endpoint_links) * 4
    checks = 0
    for (mode, h, filename, marker), fold in groups.items():
        xtrain, ytrain, weight = [], [], []
        for other, movie in old["movies"].items():
            if other == filename:
                continue
            founders = defaultdict(list)
            for r in groups[mode, h, other, marker]:
                founders[r["founder"]].append(r)
            for root_id, name in enumerate(movie["founder_names"]):
                rr = founders[name]
                ww = [float(r["weight"]) for r in rr]
                xtrain.append([1., np.log2(movie["stage"] / 16), *movie[mode]["readings"][root_id]])
                ytrain.append(np.average([float(r["observed_change"]) for r in rr], weights=ww))
                weight.append(sum(ww) / (2 * len(founders)))
        penalty = np.diag([0., .05**.5, .05**.5, .05**.5])
        design = np.vstack((np.sqrt(weight)[:, None] * xtrain, penalty))
        target = np.r_[np.sqrt(weight) * ytrain, np.zeros(4)]
        beta = np.linalg.lstsq(design, target, rcond=None)[0]
        movie = old["movies"][filename]
        for r in fold:
            entry = movie[mode]["readings"][movie["founder_names"].index(r["founder"])]
            np.testing.assert_allclose(np.dot(beta, [1., np.log2(movie["stage"] / 16), *entry]),
                                       float(r["stage_markers"]), rtol=0, atol=1e-11)
        for stratum in ("all", "clipped", "unclipped"):
            selected = [r for r in fold if stratum == "all" or bool(int(r["clipped"])) == (stratum == "clipped")]
            ref = score["scores"][mode][str(h)][filename]["groups"][stratum]
            for model in ("circuit", "stage_markers", "constant_endpoint", "no_change"):
                if not selected:
                    assert ref is None
                    continue
                vals = ref["metrics"][model][marker]
                by_id = defaultdict(list)
                error, mass = 0., 0.
                for r in selected:
                    w = float(r["weight"])
                    error += abs(float(r[model]) - float(r["observed_change"])) * w
                    mass += w
                    x = float(r["entry"])
                    by_id[r["founder"]].append((w, [float(r[model]), float(r["observed_change"]), x + float(r[model]), float(r["endpoint"])]))
                np.testing.assert_allclose(error / mass, vals["mae"], atol=1e-12)
                levels = [np.average([v for _, v in group], axis=0, weights=[w for w, _ in group])
                          for group in by_id.values()]
                a, b, c, d = np.asarray(levels).T
                check_rank(a, b, vals["rho_change"])
                check_rank(c, d, vals["rho_end"])
                checks += 1
    with (out / "audit.json").open("x") as f:
        json.dump(dict(native_descendant_paths=len(endpoint_links), matched_table_rows=len(rows),
                       checked_mae_and_rank_pairs=checks, score_sha256=digest(out / "score.json"),
                       audit_sha256=digest(Path(__file__))), f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--output", type=Path, default=OUT)
    args = parser.parse_args()
    audit(args.source, args.output)
