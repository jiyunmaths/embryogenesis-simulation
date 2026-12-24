"""Resume both copies of the 40 h withdrawal from exact saved states and Gaussian streams."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from benchmarks.stage_response import subset_kinetics_withdrawal as W

S = W.S
ROOT = W.ROOT
STUDY = "2026-11-24-long-kinetics-withdrawal"
PIN = ROOT / "archive/study-launches" / STUDY / "registration.json"
REVIEW = ROOT / "archive/study-reviews" / STUDY
OUT = W.H.OUTROOT / "long-kinetics-withdrawal-v1"
HOURS = np.arange(72, 337)
LANDMARKS = (72, 96, 120, 168, 240, 336)
AGE = W.AGES.index(40)
SAVED_HOUR = 71


def register():
    W.verify()
    runs = S.read(W.OUT / "runs.json")
    assert runs["registration"] == S.sha(W.PIN)
    files = [Path(__file__), Path(__file__).with_name("long_kinetics_withdrawal_score.py"),
             ROOT / "docs/long_kinetics_withdrawal_protocol.md", W.PIN, W.OUT / "runs.json",
             W.OUT / "assessment.json"]
    for label in W.MASKS:
        parent = W.OUT / f"{label}.npz"
        assert runs["arms"][label]["sha256"] == S.sha(parent)
        files.append(parent)
    S.write(PIN, dict(protocol_time=datetime.now(timezone.utc).isoformat(),
                      files={str(p): S.sha(p) for p in files}))


def verify():
    W.verify()
    for filename, sha in S.read(PIN)["files"].items():
        if S.sha(Path(filename)) != sha:
            raise ValueError(f"Registered input changed: {filename}")


def noise_generators(start_tick):
    generators = []
    for h in W.HISTORIES:
        row = []
        for c in W.CELLS:
            rng = np.random.default_rng([S.SEED, 7, int(h), int(c)])
            # Rejection sampling consumes a variable number of raw PCG steps per normal.
            rng.standard_normal((2 * start_tick, 3))
            row.append(rng)
        generators.append(row)
    return generators


def run_set(label):
    mask = W.MASKS[label]
    with np.load(W.OUT / f"{label}.npz") as parent:
        assert int(parent["mask"]) == mask
        np.testing.assert_array_equal(parent["hours"], W.HOURS)
        np.testing.assert_array_equal(parent["branches"], W.BRANCHES)
        np.testing.assert_array_equal(parent["histories"], W.HISTORIES)
        np.testing.assert_array_equal(parent["cells"], W.CELLS)
        states = parent["states"][:, AGE, :, SAVED_HOUR:SAVED_HOUR + 2].copy()
        pool = parent["ligand"][:, AGE, :, SAVED_HOUR:SAVED_HOUR + 2].copy()
        gains = parent["gains"]
    start_tick = W.START[40] + W.OFFSETS[SAVED_HOUR]
    ticks = W.START[40] + np.rint(HOURS / (W.CLOCK * W.COARSE)).astype(int)
    assert ticks[0] == W.START[40] + W.OFFSETS[-1]
    histories = len(W.HISTORIES)
    trace = np.empty((2, 2, len(HOURS), histories, 16, 4))
    ligand = np.empty(trace.shape[:-2])
    enabled = np.ones(histories, dtype=bool)
    batches = []
    for lv, dt in enumerate((W.H.FINE, W.COARSE)):
        copies = []
        for bi, params in enumerate((S.parameters(mask), S.parameters(0))):
            batch = W.H.Batch(*params, states[lv, bi, 0], 0., gains, np.zeros_like(gains), dt, True)
            batch.F = pool[lv, bi, 0].copy()
            batch.F0 = batch.F.copy()
            copies.append(batch)
        batches.append(copies)
    generators = noise_generators(start_tick)
    capture = {int(t): i for i, t in enumerate(ticks)}
    for begin in range(start_tick, int(ticks[-1]), 100):
        count = min(100, int(ticks[-1]) - begin)
        z = np.empty((2 * count, histories, 16, 3))
        for h, row in enumerate(generators):
            for c, rng in enumerate(row):
                z[:, h, c] = rng.standard_normal((2 * count, 3))
        increments = (z[::2] + z[1::2]) / np.sqrt(2)
        for i, xi in enumerate(increments):
            tick = begin + i
            t = tick * W.COARSE
            for batch in batches[0]:
                batch.step(t, "abrupt", z[2*i], enabled)
                batch.step(t + W.H.FINE, "abrupt", z[2*i+1], enabled)
            for batch in batches[1]:
                batch.step(t, "abrupt", xi, enabled)
            if tick + 1 in capture:
                j = capture[tick + 1]
                for lv, copies in enumerate(batches):
                    for bi, batch in enumerate(copies):
                        if j == 0:
                            np.testing.assert_array_equal(batch.x, states[lv, bi, 1])
                            np.testing.assert_array_equal(batch.F, pool[lv, bi, 1])
                        trace[lv, bi, j] = batch.x
                        ligand[lv, bi, j] = batch.F
    budget = max(float(b.max_budget.max()) for pair in batches for b in pair)
    assert budget < 1e-10 and np.isfinite(trace).all() and np.isfinite(ligand).all()
    assert (trace >= 0).all() and (trace[..., 3] <= 1).all() and (ligand >= 0).all()
    path = OUT / f"{label}.npz"
    temp = path.with_suffix(".partial.npz")
    with temp.open("xb") as f:
        np.savez_compressed(f, states=trace, ligand=ligand, hours=HOURS,
                            elapsed_hours=(ticks-W.START[40])*W.CLOCK*W.COARSE,
                            histories=W.HISTORIES, cells=W.CELLS, branches=W.BRANCHES,
                            mask=mask, dt=[W.H.FINE,W.COARSE], gains=gains)
    temp.rename(path)
    print(f"{label}: exact +72 h replay, completed +336 h", flush=True)
    return label, dict(sha256=S.sha(path), exact_restart=True, max_ligand_budget=budget)


def run():
    verify()
    OUT.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(3, mp_context=get_context("spawn")) as pool:
        records = dict(pool.map(run_set, W.MASKS))
    S.write(OUT / "runs.json", dict(pin=S.sha(PIN), arms=records))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["register", "run"])
    {"register": register, "run": run}[parser.parse_args().action]()
