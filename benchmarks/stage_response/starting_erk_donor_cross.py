"""Sweep initial active ERK for four fixed NANOG/receptor assignments."""
import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import seven_recipient_donor_swaps as cohort

p, circuit, prior = cohort.p, cohort.circuit, cohort.prior
arms = cohort.reference.ARMS
NAME = "2026-11-26-starting-erk-donor-cross"
PIN = p.ROOT / "archive/study-launches" / NAME / "registration.json"
REVIEW = p.ROOT / "archive/study-reviews" / NAME
OUT = cohort.OUT.parent / "starting-erk-donor-cross-v1"
COARSE_SCALE, FINE_SCALE = 10**6, 10**8
EXCURSION = 6
LABELS = (*prior.triple.NAMES, "double_positive_after_excursion")


def grid(lower, upper, scale):
    return np.arange(int(np.ceil(lower*scale)), int(np.floor(upper*scale))+1) / scale


def register():
    manifest = cohort.OUT / "run.json"
    prior.parent.check(cohort.PIN)
    prior.parent.check(manifest)
    assert json.loads(manifest.read_text())["registration"] == p.digest(cohort.PIN)
    paths = [Path(__file__), p.ROOT / "docs/starting_erk_donor_cross_protocol.md", cohort.PIN, manifest,
             Path(circuit.model.__file__), Path(circuit.model.nf.__file__), Path(circuit.feedback.__file__),
             Path(circuit.classify.__code__.co_filename), Path(prior.parent.restoration.__file__)]
    pools = {}
    for panel in prior.PANELS:
        path = cohort.OUT / f"{panel}.npz"
        paths.append(path)
        with np.load(path) as old:
            initial = old["trace"][0]
            base = initial[0, :, :3]
            erk = initial[:, 0, 3]
            assert np.all(initial[:, :, :3] == base) and np.all(initial[:, :, 3] == erk[:, None])
            assert (base[:, 0] == cohort.reference.GATA6).all()
            np.testing.assert_array_equal(old["donors"], arms)
            np.testing.assert_array_equal(old["histories"], cohort.HISTORIES)
            levels = np.union1d(erk, grid(erk.min(), erk.max(), COARSE_SCALE))
            pools[panel] = dict(base=base.tolist(), observed_erk=erk.tolist(), levels=levels.tolist())
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), donors=arms, panels=pools,
                 histories=cohort.HISTORIES, hours=prior.parent.END, ligand=cohort.reference.LIGAND,
                 refined_scale=FINE_SCALE, hashes=circuit.hashes(paths)))


def classify(bands, drift):
    marker = circuit.classify(np.moveaxis(bands[..., -25:], -1, 0), drift)
    return np.where((marker == 2) & (bands != 2).any(axis=-1), EXCURSION, marker)


def integrate(panel, levels, base, ligand, hours):
    if panel == "fine_rk45":
        method = "RK45"
        def rate(x):
            return circuit.feedback.independent_rates(x, ligand, 1., 0.)
    else:
        method = "DOP853"
        def rate(x):
            return circuit.model.target_rhs(x, ligand)
    bands, ends, drifts = [], [], []
    for i in range(0, len(levels), 48):
        batch = levels[i:i+48]
        initial = np.empty((len(batch), len(arms), 4))
        initial[:, :, :3] = base
        initial[:, :, 3] = batch[:, None]
        trace = circuit.model.solve(initial, lambda t, x: rate(x), method, hours/p.CLOCK)
        if trace[..., 3].max() > 1+1e-8:
            raise ValueError("ERK exceeded its activity bound")
        band = prior.parent.restoration.labels(trace)
        drift = np.max(abs(rate(trace[-1])/p.BOUNDS), axis=-1)
        assert np.all(band[0] == 2) and np.isfinite(drift).all()
        bands.append(np.moveaxis(band, 0, -1))
        ends.append(trace[-1].copy())
        drifts.append(drift)
    return dict(level=np.asarray(levels), bands=np.concatenate(bands), end=np.concatenate(ends),
                drift=np.concatenate(drifts))


def run_panel(panel):
    pin = json.loads(PIN.read_text())
    spec = pin["panels"][panel]
    scouts = np.array(spec["levels"])
    args = (np.array(spec["base"]), pin["ligand"], np.arange(pin["hours"]+1))
    data = integrate(panel, scouts, *args)
    outcomes = classify(data["bands"], data["drift"])
    changes = np.flatnonzero((outcomes[:-1] != outcomes[1:]).any(axis=1))
    if changes.size:
        local = np.concatenate([grid(scouts[i], scouts[i+1], FINE_SCALE) for i in changes])
        new = np.setdiff1d(local, scouts)
        if new.size:
            extra = integrate(panel, new, *args)
            order = np.argsort(np.r_[scouts, new])
            data = {k: np.concatenate((data[k], extra[k]))[order] for k in data}
    observed = np.array(spec["observed_erk"])
    rows = np.searchsorted(data["level"], observed)
    np.testing.assert_array_equal(data["level"][rows], observed)
    with np.load(cohort.OUT/f"{panel}.npz") as old:
        np.testing.assert_array_equal(data["bands"][rows], np.moveaxis(old["bands"], 0, -1))
        np.testing.assert_allclose(data["end"][rows]/p.BOUNDS, old["trace"][-1]/p.BOUNDS, rtol=0, atol=1e-7)
    p.save(OUT/f"{panel}.npz", **data, donors=arms)
    print(f"{panel}: {len(data['level'])} ERK levels, all 32 recipient controls reproduced", flush=True)


def run():
    prior.parent.check(PIN)
    OUT.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(max_workers=len(prior.PANELS)) as workers:
        list(workers.map(run_panel, prior.PANELS))
    p.write_json(OUT/"run.json", dict(registration=p.digest(PIN),
                 hashes=circuit.hashes([OUT/f"{panel}.npz" for panel in prior.PANELS])))


def score():
    prior.parent.check(PIN)
    prior.parent.check(OUT/"run.json")
    assert json.loads((OUT/"run.json").read_text())["registration"] == p.digest(PIN)
    report = {}
    REVIEW.mkdir(parents=True, exist_ok=True)
    with (REVIEW/"outcomes.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["panel", "starting_erk", "nanog_donor", "receptor_donor", "outcome"])
        for panel in prior.PANELS:
            with np.load(OUT/f"{panel}.npz") as data:
                levels = data["level"]
                np.testing.assert_array_equal(data["donors"], arms)
                outcome = classify(data["bands"], data["drift"])
                assert (np.diff(levels) > 0).all()
                summaries = []
                for j, (nanog, receptor) in enumerate(arms):
                    y = outcome[:, j]
                    for level, code in zip(levels, y, strict=True):
                        writer.writerow([panel, level, nanog, receptor, LABELS[code]])
                    transitions = [dict(lower=float(levels[i]), upper=float(levels[i+1]),
                                        before=LABELS[y[i]], after=LABELS[y[i+1]])
                                   for i in np.flatnonzero(y[:-1] != y[1:])]
                    assert all(t["upper"]-t["lower"] <= (1+1e-8)/FINE_SCALE for t in transitions)
                    summaries.append(dict(nanog=nanog, receptor=receptor, transitions=transitions,
                                     counts={LABELS[i]: int((y == i).sum()) for i in np.unique(y)}))
                report[panel] = dict(minimum=float(levels[0]), maximum=float(levels[-1]),
                                     levels=len(levels), arms=summaries)
    p.write_json(REVIEW/"assessment.json", report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("register", "run", "score"))
    {"register": register, "run": run, "score": score}[parser.parse_args().action]()
