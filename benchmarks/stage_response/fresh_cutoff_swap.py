"""Freeze forecasts before swapping fixed ligand between fresh hour-169 checkpoints."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from benchmarks.stage_response import restoration_fresh_validation as fresh

parent = fresh.study
p = parent.p
read = parent.cross.read
NAME = "2026-11-25-fresh-cutoff-swap"
LAUNCH = p.ROOT / "archive/study-launches" / NAME
REVIEW = p.ROOT / "archive/study-reviews" / NAME
OUT = parent.OUT.parent / "fresh-cutoff-swap-v1"
PIN = LAUNCH / "registration.json"
THRESHOLD = parent.REVIEW / "posthoc_native_threshold.json"
PANELS = ("fine", "fine_rk45", "coarse")


def design_path(level):
    return LAUNCH / f"{level}_predictions.npz"


def source(level):
    file = parent.OUT / ("focal_0.npz" if level == "fine" else "focal_1.npz")
    if p.digest(file) != read(parent.OUT / "run.json")["hashes"][file.name]:
        raise ValueError(f"Checkpoint hash mismatch for {level}")
    with np.load(file) as z:
        selected = np.flatnonzero(z["ready"] == 2)
        return {name: z[name][selected] for name in ("history", "cell", "x", "ligand")} | {"index": selected}


def members(src, cutoff, gap):
    offset = np.abs(src["ligand"] - cutoff)
    candidates = np.flatnonzero(offset <= 2 * gap)
    state, donor = np.meshgrid(candidates, candidates, indexing="ij")
    keep = (src["history"][state] != src["history"][donor]) | (state == donor)
    state, donor = state[keep], donor[keep]
    near = (offset[state] <= gap) & (offset[donor] <= gap)
    return state, donor, near


def save_predictions(level, src, state, donor, near, fine_row, cutoff):
    feature = np.column_stack((src["x"][state], src["ligand"][donor]))
    selected = read(parent.FORECAST)["selected"]
    assert selected == 15
    joint = parent.predict(feature, selected, True)
    simple = np.where(feature[:, -1] <= cutoff, 0, 2)
    with np.load(parent.OUT / "training.npz") as z:
        train = z["x"]
        scale = np.ptp(train, axis=0)
        distance, _ = cKDTree(train / scale).query(feature / scale)
    p.save(design_path(level), state_index=src["index"][state], donor_index=src["index"][donor],
           state_history=src["history"][state], state_cell=src["cell"][state],
           donor_history=src["history"][donor], donor_cell=src["cell"][donor],
           feature=feature, native_ligand=src["ligand"][state], joint=joint, cutoff=simple,
           near=near, native=state==donor, fine_row=fine_row, training_distance=distance)
    return dict(rows=len(state), primary_crosses=int(np.count_nonzero(near & (state!=donor))),
                primary_disagreements=int(np.count_nonzero(near & (state!=donor) & (joint!=simple))))


def register():
    parent.check(parent.FORECAST)
    parent.check(fresh.PIN)
    if PIN.exists() or any(design_path(level).exists() for level in ("fine","coarse")):
        raise FileExistsError("A frozen design already exists")
    threshold = read(THRESHOLD)
    cutoff = threshold["threshold"]
    gap = threshold["native_lowest_retainer"] - threshold["native_highest_switch"]
    assert gap > 0 and cutoff == (threshold["native_lowest_retainer"] + threshold["native_highest_switch"]) / 2
    fine, coarse = source("fine"), source("coarse")
    state, donor, near = members(fine, cutoff, gap)
    keys = list(zip(fine["history"], fine["cell"], strict=True))
    coarse_keys = list(zip(coarse["history"], coarse["cell"], strict=True))
    assert len(set(keys)) == len(keys) and len(set(coarse_keys)) == len(coarse_keys)
    lookup = {key: i for i, key in enumerate(coarse_keys)}
    mapped = np.array([lookup.get(key, -1) for key in keys])
    valid = (mapped[state] >= 0) & (mapped[donor] >= 0)
    LAUNCH.mkdir(parents=True, exist_ok=True)
    counts = {"fine": save_predictions("fine", fine, state, donor, near, np.arange(len(state)), cutoff),
              "coarse": save_predictions("coarse", coarse, mapped[state[valid]], mapped[donor[valid]],
                                         near[valid], np.flatnonzero(valid), cutoff)}
    files = [Path(__file__), p.ROOT/"docs/fresh_cutoff_swap_protocol.md", fresh.PIN, parent.FORECAST,
             THRESHOLD, parent.OUT/"run.json", parent.OUT/"focal_0.npz", parent.OUT/"focal_1.npz",
             Path(parent.__file__), Path(parent.model.__file__), Path(fresh.feedback.__file__),
             Path(fresh.classify.__code__.co_filename), Path(parent.model.nf.__file__),
             parent.OUT/"training.npz", design_path("fine"), design_path("coarse")]
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), cutoff=cutoff, gap=gap, counts=counts,
                           hashes={str(path):p.digest(path) for path in files}))
    print(counts, flush=True)


def solve_panel(panel):
    fine = panel != "coarse"
    level = "fine" if fine else "coarse"
    method = "RK45" if panel == "fine_rk45" else "DOP853"
    with np.load(design_path(level)) as design:
        features = design["feature"]
        native = design["native"]
        source_indices = design["state_index"][native]
    classes, ends, drifts = [], [], []
    for begin in range(0, len(features), 512):
        chunk = features[begin:begin+512]
        x, ligand = chunk[:, :4].copy(), chunk[:, 4]
        if method == "RK45":
            def rhs(y):
                return fresh.feedback.independent_rates(y, ligand, 1., 0.)
        else:
            def rhs(y):
                return parent.model.target_rhs(y, ligand)
        marker, end, drift = parent.final_window(x, rhs, method)
        classes.append(marker)
        ends.append(end)
        drifts.append(drift)
    marker, end, drift = map(np.concatenate, (classes, ends, drifts))
    with np.load(parent.OUT / f"focal_{0 if fine else 1}.npz") as old:
        np.testing.assert_array_equal(marker[native], old["classes"][0, source_indices])
        error = float(np.max(abs(end[native]-old["endpoint"][0, source_indices])/p.BOUNDS))
    if error >= 1e-5 or not np.isfinite(drift).all():
        raise ValueError(f"Failed numerical audit for {panel}, native error {error}")
    p.save(OUT/f"{panel}.npz", marker=marker, endpoint=end, drift=drift, native_error=error)
    print(f"{panel}: {len(marker)} assignments including {native.sum()} verified native controls", flush=True)


def run():
    parent.check(PIN)
    OUT.mkdir(parents=True, exist_ok=True)
    token = OUT/"registration.sha256"
    if token.exists() and token.read_text().strip() != p.digest(PIN):
        raise ValueError("Output belongs to another registration")
    token.write_text(p.digest(PIN)+"\n")
    with ProcessPoolExecutor(max_workers=3) as workers:
        list(workers.map(solve_panel, PANELS))
    p.write_json(OUT/"run.json", dict(registration=p.digest(PIN),
                 hashes={f"{k}.npz":p.digest(OUT/f"{k}.npz") for k in PANELS}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
