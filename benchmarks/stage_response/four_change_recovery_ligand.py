"""Counterfactual shared-ligand inputs during recovery of four-change preparations."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from benchmarks.stage_response import long_kinetics_withdrawal as L

W, S = L.W, L.S
STUDY = "2026-11-24-four-change-recovery-ligand"
OUT = W.H.OUTROOT / "four-change-recovery-ligand-v1"
REVIEW = L.ROOT / "archive/study-reviews" / STUDY
PIN = L.ROOT / "archive/study-launches" / STUDY / "registration.json"
PARENT = L.OUT / "four.npz"
CONDITIONS = ("live", "fixed72", "replay", "matched")
LEVELS = ("fine", "coarse")
TICKS = W.START[40] + np.rint(L.HOURS / (W.CLOCK * W.COARSE)).astype(int)


def register():
    L.verify()
    runs = S.read(L.OUT / "runs.json")
    assert runs["pin"] == S.sha(L.PIN) and runs["arms"]["four"]["sha256"] == S.sha(PARENT)
    files = [PARENT, L.PIN, L.OUT / "runs.json", L.OUT / "assessment.json", Path(__file__),
             Path(__file__).with_name("four_change_recovery_ligand_score.py"),
             L.ROOT / "docs/four_change_recovery_ligand_protocol.md"]
    S.write(PIN, dict(utc=datetime.now(timezone.utc).isoformat(),
                      inputs={str(p): S.sha(p) for p in files}))


def verify():
    L.verify()
    for path, expected in S.read(PIN)["inputs"].items():
        if expected != S.sha(Path(path)):
            raise ValueError(f"Registered input changed: {path}")


def equivalent_constant(path, kd):
    before_step = path[:-1]
    average = (before_step / (kd + before_step)).mean(axis=0)
    constant = kd * average / (1 - average)
    np.testing.assert_allclose(constant / (kd + constant), average, rtol=0, atol=1e-14)
    return constant


def noise_blocks(level):
    generators = L.noise_generators(TICKS[0])
    for start in range(TICKS[0], TICKS[-1], 100):
        count = min(100, TICKS[-1] - start)
        fine = np.empty((2 * count, len(W.HISTORIES), len(W.CELLS), 3))
        for h, row in enumerate(generators):
            for c, rng in enumerate(row):
                fine[:, h, c] = rng.standard_normal((2 * count, 3))
        yield fine if level == 0 else (fine[::2] + fine[1::2]) / np.sqrt(2)


def simulate(task):
    condition, level = task
    dt = (W.H.FINE, W.COARSE)[level]
    multiplier = (2, 1)[level]
    steps = (TICKS - TICKS[0]) * multiplier
    level_name = LEVELS[level]
    read_trace = OUT / f"driver_{level_name}.npy"
    pars, ligand_pars = S.parameters(0)
    with np.load(PARENT) as saved:
        assert int(saved["mask"]) == W.MASKS["four"]
        np.testing.assert_array_equal(saved["branches"], W.BRANCHES)
        np.testing.assert_array_equal(saved["hours"], L.HOURS)
        ref_states = saved["states"][level, 1]
        ref_ligand = saved["ligand"][level, 1]
        gains = saved["gains"]
    initial = ref_ligand[0]
    constant = None
    if condition == "live":
        driver = np.empty((steps[-1] + 1, len(initial)))
        driver[0] = initial
    else:
        driver = np.load(read_trace, mmap_mode="r")
        assert driver.shape == (steps[-1] + 1, len(initial))
        np.testing.assert_array_equal(driver[steps], ref_ligand)
        if condition == "matched":
            constant = equivalent_constant(driver, pars["Kd"])
        elif condition == "fixed72":
            constant = initial
        elif condition != "replay":
            raise ValueError(condition)
    imposed_start = constant if constant is not None else initial
    batch = W.H.Batch(pars, ligand_pars, ref_states[0], 0., gains, np.zeros_like(gains), dt, True)
    batch.F0 = initial.copy()
    batch.F = imposed_start.copy()
    external = (imposed_start - initial).copy()
    throughput = np.abs(external)
    states = np.empty_like(ref_states)
    pool = np.empty_like(ref_ligand)
    states[0], pool[0] = batch.x, batch.F
    enabled = np.ones(len(initial), bool)
    max_residual = 0.
    k, j = 0, 1
    for block in noise_blocks(level):
        for xi in block:
            batch.step(TICKS[0] * W.COARSE + k * dt, "abrupt", xi, enabled)
            k += 1
            if condition == "live":
                driver[k] = batch.F
            else:
                imposed = constant if constant is not None else driver[k]
                correction = imposed - batch.F
                external += correction
                throughput += np.abs(correction)
                batch.F = imposed
            if k == steps[j]:
                states[j], pool[j] = batch.x, batch.F
                residual = batch.F - initial - batch.Pint + batch.Dint - external
                scale = np.maximum.reduce((initial, batch.Pint, batch.Dint, throughput))
                max_residual = max(max_residual, float((np.abs(residual) / scale).max()))
                j += 1
    assert j == len(steps) and k == steps[-1]
    assert np.isfinite(states).all() and (states >= 0).all() and (states[..., 3] <= 1).all()
    assert np.isfinite(pool).all() and (pool >= 0).all() and max_residual < 1e-10
    if condition in ("live", "replay"):
        np.testing.assert_array_equal(pool, ref_ligand)
        np.testing.assert_array_equal(states, ref_states)
    else:
        np.testing.assert_array_equal(pool, np.broadcast_to(constant, pool.shape))
    if condition == "live":
        assert batch.max_budget.max() < 1e-10
        with read_trace.open("xb") as f:
            np.save(f, driver)
    name = f"{condition}_{level_name}"
    path = OUT / f"{name}.npz"
    with path.with_suffix(".partial.npz").open("xb") as f:
        np.savez_compressed(f, states=states, ligand=pool, hours=L.HOURS, histories=W.HISTORIES,
                            cells=W.CELLS, imposed_external=external, absolute_external=throughput)
    path.with_suffix(".partial.npz").rename(path)
    print(f"Completed {condition}, {level_name}", flush=True)
    return name, dict(sha256=S.sha(path), max_balance_residual=max_residual,
                      exact_native=condition in ("live","replay"))


def run():
    verify()
    OUT.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(4, mp_context=get_context("spawn")) as pool:
        cases = dict(pool.map(simulate, [("live", level) for level in (0,1)]))
        drivers = {name:S.sha(OUT/f"driver_{name}.npy") for name in LEVELS}
        tasks = [(condition, level) for condition in CONDITIONS[1:] for level in (0,1)]
        cases.update(pool.map(simulate, tasks))
    S.write(OUT / "runs.json", dict(pin=S.sha(PIN), drivers=drivers, cases=cases))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
