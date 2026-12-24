"""Cross the starting NANOG and receptor values of donors 1025 and 1041."""
import argparse
import itertools
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import lower_ligand_gata6_absolute as absolute

p, circuit, prior = absolute.p, absolute.circuit, absolute.prior
NAME = "2026-11-26-recipient-1022-donor-swaps"
PIN = p.ROOT / "archive/study-launches" / NAME / "registration.json"
REVIEW = p.ROOT / "archive/study-reviews" / NAME
OUT = absolute.OUT.parent / "recipient-1022-donor-swaps-v1"
DONORS = (1025, 1041)
ARMS = tuple(itertools.product(DONORS, repeat=2))
GATA6 = 0.724500
LIGAND = 0.05790566688642863


def design(panel):
    data = prior.triple.load_npz(prior.omission.design(panel))
    indices = []
    for donor in DONORS:
        (index,) = np.flatnonzero((data["recipient_history"] == 1022) &
                                  (data["recipient_cell"] == 3) & (data["donor_history"] == donor))
        indices.append(index)
    np.testing.assert_array_equal(data["pair"][indices], [66, 73])
    np.testing.assert_array_equal(data["donor_cell"][indices], [4, 2])
    assert (data["f"][indices] == LIGAND).all()
    source = dict(zip(DONORS, data["x"][0, indices], strict=True))
    erk = source[1025][3]
    assert source[1041][3] == erk
    return np.array([[GATA6, source[nanog][1], source[receptor][2], erk] for nanog, receptor in ARMS])


def register():
    manifest = absolute.OUT / "run.json"
    prior.parent.check(absolute.PIN)
    prior.parent.check(manifest)
    assert json.loads(manifest.read_text())["registration"] == p.digest(absolute.PIN)
    paths = [Path(__file__), absolute.PIN, manifest, Path(circuit.model.__file__),
             Path(circuit.feedback.__file__), Path(circuit.classify.__code__.co_filename)]
    for panel in prior.PANELS:
        paths.extend([prior.omission.design(panel), absolute.OUT / f"{panel}.npz"])
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), recipient=[1022, 3],
                 nanog_receptor_donors=ARMS, ligand=LIGAND,
                 initial_states={panel: design(panel).tolist() for panel in prior.PANELS},
                 hours=int(prior.parent.END), endpoint_window=25, normalized_drift_limit=1e-6,
                 double_positive_requires_all_hourly_readings=True, hashes=circuit.hashes(paths)))


def run():
    prior.parent.check(PIN)
    pin = json.loads(PIN.read_text())
    OUT.mkdir(parents=True, exist_ok=False)
    hours = np.arange(pin["hours"]+1)
    for panel in prior.PANELS:
        initial = np.array(pin["initial_states"][panel])
        np.testing.assert_array_equal(initial, design(panel))
        if panel == "fine_rk45":
            method = "RK45"
            def rate(x):
                return circuit.feedback.independent_rates(x, LIGAND, 1., 0.)
        else:
            method = "DOP853"
            def rate(x):
                return circuit.model.target_rhs(x, LIGAND)
        trace = circuit.model.solve(initial, lambda t, x: rate(x), method, hours/p.CLOCK)
        bands = prior.parent.restoration.labels(trace)
        drift = np.max(abs(rate(trace[-1])/p.BOUNDS), axis=-1)
        assert (bands[0] == 2).all() and trace[..., 3].max() <= 1+1e-8 and np.isfinite(drift).all()
        with np.load(absolute.OUT / f"{panel}.npz") as reference:
            (level,) = np.flatnonzero(reference["tick"] == round(GATA6 * absolute.SCALE))
            for arm, pair_id in ((0, 66), (3, 73)):
                (pair,) = np.flatnonzero(reference["pair"] == pair_id)
                np.testing.assert_array_equal(bands[:, arm], reference["bands"][level, pair])
                np.testing.assert_allclose(trace[-1, arm]/p.BOUNDS, reference["endpoint"][level, pair]/p.BOUNDS,
                                           rtol=0, atol=1e-7)
        p.save(OUT / f"{panel}.npz", hours=hours, donors=ARMS, trace=trace, bands=bands, drift=drift)
    p.write_json(OUT / "run.json", dict(registration=p.digest(PIN),
                 hashes=circuit.hashes([OUT / f"{panel}.npz" for panel in prior.PANELS])))


def score():
    prior.parent.check(PIN)
    manifest = OUT / "run.json"
    prior.parent.check(manifest)
    assert json.loads(manifest.read_text())["registration"] == p.digest(PIN)
    results = {}
    for panel in prior.PANELS:
        with np.load(OUT / f"{panel}.npz") as raw:
            bands, drift = raw["bands"], raw["drift"]
            np.testing.assert_array_equal(raw["donors"], ARMS)
            np.testing.assert_array_equal(raw["trace"][0], design(panel))
            np.testing.assert_array_equal(bands, prior.parent.restoration.labels(raw["trace"]))
            marker = circuit.classify(bands[-25:], drift)
            arms = []
            for i, (nanog, receptor) in enumerate(ARMS):
                outside_nanog = raw["hours"][bands[:, i] != 0]
                arms.append(dict(nanog_donor=nanog, receptor_donor=receptor,
                                 endpoint=prior.triple.NAMES[marker[i]],
                                 continuously_double_positive=bool((bands[:, i] == 2).all() and marker[i] == 2),
                                 sustained_nanog_from_hour=int(outside_nanog[-1]+1) if marker[i] == 0 else None,
                                 terminal_drift=float(drift[i])))
            results[panel] = arms
    p.write_json(REVIEW / "outcomes.json", results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("register", "run", "score"))
    {"register": register, "run": run, "score": score}[parser.parse_args().action]()
