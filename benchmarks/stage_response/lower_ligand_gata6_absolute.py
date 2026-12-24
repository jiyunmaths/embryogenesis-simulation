"""Apply a common absolute GATA6 concentration series to the selected pairs."""
import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import lower_ligand_gata6_fraction as prior

p, circuit = prior.p, prior.circuit
NAME = "2026-11-26-lower-ligand-gata6-absolute"
LAUNCH = p.ROOT / "archive/study-launches" / NAME
REVIEW = p.ROOT / "archive/study-reviews" / NAME
OUT = prior.OUT.parent / "lower-ligand-gata6-absolute-v1"
PIN = LAUNCH / "registration.json"
SCALE = 1_000_000
PAIR_TABLE = prior.REVIEW / "pair_thresholds.csv"


def old_brackets(panel, design, rows):
    prefix = "" if panel == "fine" else panel + "_"
    g0, g1 = design["x"][:, :, 0]
    np.testing.assert_array_equal(design["pair"], [int(r["pair"]) for r in rows])
    percentages = np.array([[float(r[prefix + key]) for r in rows]
                            for key in ("fail_pct", "pass_pct")])
    return g0 + percentages / 100 * (g1 - g0)


def register():
    prior.parent.check(prior.PIN)
    prior.parent.check(prior.OUT / "run.json")
    with PAIR_TABLE.open() as stream:
        rows = list(csv.DictReader(stream))
    ticks = set(range(722700, 725301, 10))
    paths = [Path(__file__), p.ROOT / "docs/lower_ligand_gata6_absolute_protocol.md",
             PAIR_TABLE, prior.PIN, prior.OUT / "run.json", Path(circuit.model.__file__),
             Path(circuit.model.nf.__file__), Path(circuit.feedback.__file__),
             Path(circuit.classify.__code__.co_filename), Path(prior.parent.restoration.__file__)]
    for panel in prior.PANELS:
        path = prior.omission.design(panel)
        design = prior.triple.load_npz(path)
        for key in prior.triple.IDS:
            np.testing.assert_array_equal(design[key], [int(r[key]) for r in rows])
        assert len(set(design["pair"])) == len(rows) == 56
        assert np.all(design["f"] == 0.05790566688642863)
        np.testing.assert_array_equal(design["x"][0, :, 1:], design["x"][1, :, 1:])
        lo, hi = old_brackets(panel, design, rows)
        for lower, upper in zip(lo, hi, strict=True):
            ticks.update(range(int(np.floor(lower*SCALE))-1, int(np.ceil(upper*SCALE))+2))
        paths.append(path)
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), scale=SCALE,
                           common_ticks=sorted(ticks), hashes=circuit.hashes(paths)))


def evaluate(panel):
    design = prior.triple.load_npz(prior.omission.design(panel))
    ticks = np.array(json.loads(PIN.read_text())["common_ticks"])
    x = design["x"][0]
    ligand = design["f"]
    method = "RK45" if panel == "fine_rk45" else "DOP853"

    def rate(state):
        if method == "RK45":
            return circuit.feedback.independent_rates(state, ligand, 1., 0.)
        return circuit.model.target_rhs(state, ligand)

    times = np.arange(prior.parent.END+1) / p.CLOCK
    traces, drifts, endpoints = [], [], []
    for start in range(0, len(ticks), 4):
        levels = ticks[start:start+4] / SCALE
        initial = np.broadcast_to(x, (len(levels), *x.shape)).copy()
        initial[:, :, 0] = levels[:, None]
        trace = circuit.model.solve(initial, lambda t, state: rate(state), method, times)
        if trace[..., 3].max() > 1+1e-8:
            raise ValueError("ERK exceeds the activity bound")
        bands = prior.parent.restoration.labels(trace)
        assert (bands[0] == 2).all()
        traces.append(np.moveaxis(bands, 0, -1))
        drifts.append(np.max(abs(rate(trace[-1])/p.BOUNDS), axis=-1))
        endpoints.append(trace[-1].copy())
    p.save(OUT / f"{panel}.npz", tick=ticks, bands=np.concatenate(traces),
           drift=np.concatenate(drifts), endpoint=np.concatenate(endpoints),
           **{key: design[key] for key in prior.triple.IDS})
    print(f"{panel} completed {len(ticks)} common levels for {len(x)} pairings", flush=True)


def run():
    prior.parent.check(PIN)
    OUT.mkdir(exist_ok=False, parents=True)
    with ProcessPoolExecutor(max_workers=len(prior.PANELS)) as workers:
        list(workers.map(evaluate, prior.PANELS))
    p.write_json(OUT / "run.json", dict(utc=datetime.now(timezone.utc).isoformat(),
                 registration=p.digest(PIN),
                 hashes=circuit.hashes([OUT / f"{panel}.npz" for panel in prior.PANELS])))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("register", "run"))
    {"register": register, "run": run}[parser.parse_args().action]()
