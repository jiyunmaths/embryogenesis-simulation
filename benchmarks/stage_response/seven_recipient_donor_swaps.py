"""Repeat the registered 1025/1041 donor cross in the other seven recipients."""
import argparse
import csv
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import recipient_1022_donor_swaps as reference

p, circuit, prior = reference.p, reference.circuit, reference.prior
absolute = reference.absolute
NAME = "2026-11-26-seven-recipient-donor-swaps"
PIN = p.ROOT / "archive/study-launches" / NAME / "registration.json"
REVIEW = p.ROOT / "archive/study-reviews" / NAME
OUT = reference.OUT.parent / "seven-recipient-donor-swaps-v1"
HISTORIES = (1003, 1008, 1028, 1030, 1032, 1042, 1044, 1022)


def design(panel):
    pool = prior.triple.load_npz(prior.omission.design(panel))
    donor_cross = reference.design(panel)
    cells, pairs, initial = [], [], []
    for history in HISTORIES:
        (row,) = np.flatnonzero((pool["recipient_history"] == history) & (pool["donor_history"] == 1041))
        assert pool["donor_cell"][row] == 2 and pool["f"][row] == reference.LIGAND
        cell = donor_cross.copy()
        cell[:, 3] = pool["x"][0, row, 3]
        np.testing.assert_array_equal(cell[-1, 1:], pool["x"][0, row, 1:])
        initial.append(cell)
        cells.append(int(pool["recipient_cell"][row]))
        pairs.append(int(pool["pair"][row]))
    np.testing.assert_array_equal(initial[-1], donor_cross)
    return dict(cells=cells, previous_1041_pairs=pairs, initial=np.array(initial).tolist())


def register():
    paths = [Path(__file__), Path(circuit.model.__file__), Path(circuit.feedback.__file__),
             Path(circuit.model.nf.__file__), Path(circuit.classify.__code__.co_filename),
             Path(prior.parent.restoration.__file__)]
    for study in (reference, absolute):
        manifest = study.OUT / "run.json"
        prior.parent.check(study.PIN)
        prior.parent.check(manifest)
        assert json.loads(manifest.read_text())["registration"] == p.digest(study.PIN)
        paths.extend([study.PIN, manifest])
    for panel in prior.PANELS:
        paths.extend([prior.omission.design(panel), reference.OUT/f"{panel}.npz", absolute.OUT/f"{panel}.npz"])
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), new_histories=HISTORIES[:-1],
                 control_history=HISTORIES[-1], donors=reference.ARMS, ligand=reference.LIGAND,
                 panels={panel: design(panel) for panel in prior.PANELS}, end_hour=prior.parent.END,
                 scoring="Final 25 hourly bands and normalized drift below 1e-6. Persistent double positivity requires all readings. Compare the first hour of lasting NANOG dominance only when both NANOG assignments recover at the same receptor.",
                 hashes=circuit.hashes(paths)))


def run():
    prior.parent.check(PIN)
    pin = json.loads(PIN.read_text())
    hours = np.arange(pin["end_hour"]+1)
    OUT.mkdir(parents=True, exist_ok=False)
    for panel in prior.PANELS:
        spec = pin["panels"][panel]
        assert spec == design(panel)
        initial = np.array(spec["initial"])
        if panel == "fine_rk45":
            method = "RK45"
            def rate(x):
                return circuit.feedback.independent_rates(x, reference.LIGAND, 1., 0.)
        else:
            method = "DOP853"
            def rate(x):
                return circuit.model.target_rhs(x, reference.LIGAND)
        trace = circuit.model.solve(initial, lambda t, state: rate(state), method, hours/p.CLOCK)
        bands = prior.parent.restoration.labels(trace)
        drift = np.max(abs(rate(trace[-1])/p.BOUNDS), axis=-1)
        assert (bands[0] == 2).all() and trace[..., 3].max() <= 1+1e-8 and np.isfinite(drift).all()
        with np.load(reference.OUT/f"{panel}.npz") as old:
            np.testing.assert_array_equal(bands[:, -1], old["bands"])
            np.testing.assert_allclose(trace[-1,-1]/p.BOUNDS, old["trace"][-1]/p.BOUNDS, atol=1e-7, rtol=0)
        with np.load(absolute.OUT/f"{panel}.npz") as old:
            (level,) = np.flatnonzero(old["tick"] == round(reference.GATA6*absolute.SCALE))
            lookup = {int(pair): i for i, pair in enumerate(old["pair"])}
            rows = [lookup[pair] for pair in spec["previous_1041_pairs"]]
            np.testing.assert_array_equal(bands[:, :, -1], old["bands"][level, rows].T)
            np.testing.assert_allclose(trace[-1,:,-1]/p.BOUNDS, old["endpoint"][level,rows]/p.BOUNDS, atol=1e-7, rtol=0)
        p.save(OUT/f"{panel}.npz", hours=hours, histories=HISTORIES, donors=reference.ARMS,
               cells=spec["cells"], trace=trace, bands=bands, drift=drift)
    p.write_json(OUT/"run.json", dict(registration=p.digest(PIN),
                 hashes=circuit.hashes([OUT/f"{panel}.npz" for panel in prior.PANELS])))


def score():
    prior.parent.check(PIN)
    prior.parent.check(OUT/"run.json")
    assert json.loads((OUT/"run.json").read_text())["registration"] == p.digest(PIN)
    rows = []
    for panel in prior.PANELS:
        with np.load(OUT/f"{panel}.npz") as raw:
            bands = raw["bands"]
            np.testing.assert_array_equal(bands, prior.parent.restoration.labels(raw["trace"]))
            marker = circuit.classify(bands[-25:], raw["drift"])
            for j, history in enumerate(raw["histories"]):
                for arm, (nanog, receptor) in enumerate(raw["donors"]):
                    settled = marker[j,arm]
                    non_nanog = np.flatnonzero(bands[:, j, arm] != 0)
                    rows.append(dict(panel=panel, history=int(history), cell=int(raw["cells"][j]),
                                     is_replay=bool(history == 1022), starting_erk=raw["trace"][0,j,arm,3],
                                     nanog_donor=int(nanog), receptor_donor=int(receptor),
                                     endpoint=prior.triple.NAMES[settled],
                                     always_double_positive=bool(settled == 2 and (bands[:,j,arm] == 2).all()),
                                     lasting_nanog_hour=int(non_nanog[-1]+1) if settled == 0 else None,
                                     terminal_drift=raw["drift"][j,arm]))
    REVIEW.mkdir(parents=True, exist_ok=True)
    with (REVIEW/"outcomes.csv").open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("register", "run", "score"))
    {"register": register, "run": run, "score": score}[parser.parse_args().action]()
