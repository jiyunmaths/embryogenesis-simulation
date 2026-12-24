"""Extend the initial ERK sweep to zero with donor 1025's receptor."""
import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import starting_erk_donor_cross as native

p, circuit = native.p, native.circuit
NAME = "2026-11-26-below-range-erk-recovery"
PIN = p.ROOT / "archive/study-launches" / NAME / "registration.json"
REVIEW = p.ROOT / "archive/study-reviews" / NAME
OUT = native.OUT.parent / "below-range-erk-recovery-v1"
ARMS = ((1025, 1025), (1041, 1025))
SCALES = (10_000, 1_000_000, 100_000_000)


def register():
    manifest = native.OUT / "run.json"
    native.prior.parent.check(native.PIN)
    native.prior.parent.check(manifest)
    old = json.loads(native.PIN.read_text())
    assert json.loads(manifest.read_text())["registration"] == p.digest(native.PIN)
    indices = [old["donors"].index(list(arm)) for arm in ARMS]
    panels = {}
    paths = [Path(__file__), Path(native.__file__), native.PIN, manifest,
             Path(circuit.model.__file__), Path(circuit.feedback.__file__),
             Path(circuit.classify.__code__.co_filename)]
    for panel, spec in old["panels"].items():
        base = np.array(spec["base"])[indices]
        assert np.all(base[:, 0] == 0.724500) and base[0, 2] == base[1, 2]
        panels[panel] = dict(base=base.tolist(), ceiling=min(spec["observed_erk"]))
        paths.append(native.OUT/f"{panel}.npz")
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), arms=ARMS, panels=panels,
                 ligand=old["ligand"], hours=old["hours"], scales=SCALES,
                 sampling="From zero through the observed minimum. At each refinement, fill every interval with different endpoint classes at either NANOG value. Retain all observed transitions.",
                 scoring="Use the previous hourly persistence, final 25 readings and terminal drift criteria. Reproduce both archived upper controls, and compare solvers and coarser formation inputs.",
                 hashes=circuit.hashes(paths)))


def integrate(panel, levels, base, ligand, times):
    if panel == "fine_rk45":
        method = "RK45"
        def rate(x):
            return circuit.feedback.independent_rates(x, ligand, 1., 0.)
    else:
        method = "DOP853"
        def rate(x):
            return circuit.model.target_rhs(x, ligand)
    bands, endpoints, drifts = [], [], []
    for start in range(0, len(levels), 96):
        batch = levels[start:start+96]
        initial = np.empty((len(batch), len(base), 4))
        initial[:, :, :3] = base
        initial[:, :, 3] = batch[:, None]
        trace = circuit.model.solve(initial, lambda t, x: rate(x), method, times)
        labels = native.prior.parent.restoration.labels(trace)
        drift = np.max(abs(rate(trace[-1])/p.BOUNDS), axis=-1)
        assert trace[..., 3].max() <= 1+1e-8 and np.all(labels[0] == 2) and np.isfinite(drift).all()
        bands.append(np.moveaxis(labels, 0, -1))
        endpoints.append(trace[-1].copy())
        drifts.append(drift)
    return dict(level=levels, bands=np.concatenate(bands), end=np.concatenate(endpoints),
                drift=np.concatenate(drifts))


def run_panel(panel):
    pin = json.loads(PIN.read_text())
    spec = pin["panels"][panel]
    ceiling = spec["ceiling"]
    args = (np.array(spec["base"]), pin["ligand"], np.arange(pin["hours"]+1)/p.CLOCK)
    levels = np.union1d(native.grid(0, ceiling, SCALES[0]), [ceiling])
    data = integrate(panel, levels, *args)
    for scale in SCALES[1:]:
        levels = data["level"]
        outcome = native.classify(data["bands"], data["drift"])
        changes = np.flatnonzero(np.any(outcome[:-1] != outcome[1:], axis=1))
        if not changes.size:
            break
        fill = np.concatenate([native.grid(levels[i], levels[i+1], scale) for i in changes])
        new = np.setdiff1d(fill, levels)
        if new.size:
            extra = integrate(panel, new, *args)
            order = np.argsort(np.r_[levels, new])
            data = {k: np.concatenate((data[k], extra[k]))[order] for k in data}
    with np.load(native.OUT/f"{panel}.npz") as old:
        inds = [old["donors"].tolist().index(list(arm)) for arm in ARMS]
        assert data["level"][0] == 0 and data["level"][-1] == old["level"][0] == ceiling
        np.testing.assert_array_equal(data["bands"][-1], old["bands"][0, inds])
        np.testing.assert_allclose(data["end"][-1]/p.BOUNDS, old["end"][0, inds]/p.BOUNDS,
                                   atol=1e-7, rtol=0)
    p.save(OUT/f"{panel}.npz", **data, donors=ARMS)
    print(f"{panel} finished {len(data['level'])} levels per arm", flush=True)


def run():
    native.prior.parent.check(PIN)
    OUT.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(max_workers=len(native.prior.PANELS)) as workers:
        list(workers.map(run_panel, native.prior.PANELS))
    p.write_json(OUT/"run.json", dict(registration=p.digest(PIN),
                 hashes=circuit.hashes([OUT/f"{panel}.npz" for panel in native.prior.PANELS])))


def score():
    native.prior.parent.check(PIN)
    native.prior.parent.check(OUT/"run.json")
    assert json.loads((OUT/"run.json").read_text())["registration"] == p.digest(PIN)
    report = {}
    REVIEW.mkdir(parents=True, exist_ok=True)
    with (REVIEW/"outcomes.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["panel", "starting_erk", "nanog_donor", "receptor_donor", "outcome"])
        for panel in native.prior.PANELS:
            with np.load(OUT/f"{panel}.npz") as raw:
                levels = raw["level"]
                np.testing.assert_array_equal(raw["donors"], ARMS)
                assert (np.diff(levels) > 0).all()
                classes = native.classify(raw["bands"], raw["drift"])
                panel_rows = []
                for j, (nanog, receptor) in enumerate(ARMS):
                    y = classes[:,j]
                    for level, code in zip(levels, y, strict=True):
                        writer.writerow((panel, level, nanog, receptor, native.LABELS[code]))
                    changes = np.flatnonzero(y[:-1] != y[1:])
                    assert np.all(np.diff(levels)[changes] <= (1+1e-8)/SCALES[-1])
                    panel_rows.append(dict(nanog=nanog, receptor=receptor,
                        counts={native.LABELS[k]: int((y == k).sum()) for k in np.unique(y)},
                        transitions=[dict(lower=levels[i], upper=levels[i+1],
                                          before=native.LABELS[y[i]], after=native.LABELS[y[i+1]])
                                     for i in changes]))
                report[panel] = dict(ceiling=levels[-1], levels=len(levels), arms=panel_rows)
    p.write_json(REVIEW/"assessment.json", report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("register", "run", "score"))
    {"register": register, "run": run, "score": score}[parser.parse_args().action]()
