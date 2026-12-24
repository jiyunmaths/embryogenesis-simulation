"""Paired stochastic continuation of identified cells through two kinetic withdrawals."""
import argparse
import copy
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from benchmarks.stage_response import candidate1_subsets as S

H = S.parent.H
ROOT = S.ROOT
OUT = H.OUTROOT / "subset-kinetics-withdrawal-v1"
STUDY = "2026-11-24-subset-kinetics-withdrawal"
REVIEW = ROOT / "archive/study-reviews" / STUDY
PIN = ROOT / "archive/study-launches" / STUDY / "registration.json"
PROTOCOL = ROOT / "docs/subset_kinetics_withdrawal_protocol.md"
MASKS = {"two": 65600, "three": 65604, "four": 66113}
AGES = (24, 40)
HOURS = np.arange(73)
HISTORIES = np.arange(48)
CELLS = np.arange(16)
COARSE = 2 * H.FINE
CLOCK = 2.3 / np.log(2)
START = {age: round(age / (CLOCK * COARSE)) for age in AGES}
OFFSETS = np.rint(HOURS / (CLOCK * COARSE)).astype(int)
BRANCHES = ("maintained", "restored")


def register():
    S.verify()
    slate = S.read(S.DATA / "selection.json")["nominations"]
    assert list(MASKS.values()) == [slate[k] for k in ("size2_h24", "size3_h24", "smallest_joint_on_path")]
    files = [PROTOCOL, Path(__file__), S.PIN, S.DATA / "selection.json", S.DATA / "audit.json",
             Path(__file__).with_name("subset_kinetics_withdrawal_score.py")]
    audit = S.read(S.DATA / "audit.json")
    for mask in MASKS.values():
        path = S.DATA / "confirmed" / f"{mask}.npz"
        assert S.sha(path) == audit["arms"][str(mask)]["sha256"]
        files.append(path)
    S.write(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), masks=MASKS,
                      actual_switch_hours={k: v * COARSE * CLOCK for k, v in START.items()},
                      inputs={str(p): S.sha(p) for p in files}))


def verify():
    S.verify()
    for path, sha in S.read(PIN)["inputs"].items():
        if S.sha(Path(path)) != sha:
            raise ValueError(f"Changed registered input: {path}")


def run_set(label):
    mask = MASKS[label]
    gains = np.stack([S.parent.gain_vector("b", int(h), S.SEED) for h in HISTORIES])
    original = S.parameters(0)
    changed = S.parameters(mask)
    enabled = np.ones(len(gains), dtype=bool)
    # Axes: timestep, withdrawal age, branch, elapsed hour, history, cell, species.
    states = np.full((2, 2, 2, len(HOURS), 48, 16, 4), np.nan)
    ligands = np.full(states.shape[:-2], np.nan)
    max_replay_error = 0.
    max_budget = 0.
    captures = {}
    for ai, age in enumerate(AGES):
        for j, offset in enumerate(OFFSETS):
            captures.setdefault(START[age] + offset, []).append((ai, j))
    end = max(captures)
    with np.load(S.DATA / "confirmed" / f"{mask}.npz") as parent:
        old_classes = parent["cls"]
        old_markers = parent["markers_at_deadlines"]
        np.testing.assert_array_equal(gains, parent["gains"])
    for lv, dt in enumerate((H.FINE, COARSE)):
        held = H.Batch(*changed, S.START["state"], S.START["F"], gains, np.zeros_like(gains), dt, True)
        restored = {}
        generators = [[np.random.default_rng([S.SEED, 7, int(h), int(c)]) for c in CELLS] for h in HISTORIES]
        # Advance in short blocks; each cell consumes the same absolute-time stream in every arm.
        def record(tick):
            nonlocal max_replay_error
            if tick <= 4800 and tick % 50 == 0:
                j = tick // 50
                np.testing.assert_array_equal(S.classify(held.x), old_classes[lv, :, j])
                if j in (S.H24, S.H40):
                    k = (S.H24, S.H40).index(j)
                    err = np.max(np.abs(held.x[..., :2] - old_markers[lv, :, k]))
                    max_replay_error = max(max_replay_error, float(err))
            for ai, j in captures.get(tick, []):
                if j == 0:
                    branch = copy.deepcopy(held)
                    branch.p, branch.l = original
                    restored[ai] = branch
                for bi, batch in enumerate((held, restored[ai])):
                    states[lv, ai, bi, j] = batch.x
                    ligands[lv, ai, bi, j] = batch.F

        record(0)
        for begin in range(0, end, 100):
            count = min(end - begin, 100)
            noise = np.empty((2 * count, 48, 16, 3))
            for h, generators_h in enumerate(generators):
                for c, rng in enumerate(generators_h):
                    noise[:, h, c] = rng.standard_normal((2 * count, 3))
            increments = noise if lv == 0 else (noise[::2] + noise[1::2]) / np.sqrt(2)
            steps_per_tick = 2 if lv == 0 else 1
            for k, xi in enumerate(increments):
                t = begin * COARSE + k * dt
                held.step(t, "abrupt", xi, enabled)
                for branch in restored.values():
                    branch.step(t, "abrupt", xi, enabled)
                if (k + 1) % steps_per_tick == 0:
                    tick = begin + (k + 1) // steps_per_tick
                    record(tick)
                    for ai, age in enumerate(AGES):
                        if tick == START[age] + OFFSETS[-1]:
                            max_budget = max(max_budget, float(restored.pop(ai).max_budget.max()))
        assert not restored
        max_budget = max(max_budget, float(held.max_budget.max()))
    if max_replay_error >= 1e-8 or max_budget >= 1e-10:
        raise ValueError((label, max_replay_error, max_budget))
    assert np.isfinite(states).all() and np.isfinite(ligands).all()
    assert (states >= 0).all() and (states[..., 3] <= 1).all() and (ligands >= 0).all()
    np.testing.assert_array_equal(states[:, :, 0, 0], states[:, :, 1, 0])
    np.testing.assert_array_equal(ligands[:, :, 0, 0], ligands[:, :, 1, 0])
    target = OUT / f"{label}.npz"
    temp = OUT / f"{label}.partial.npz"
    with temp.open("xb") as stream:
        np.savez_compressed(stream, states=states, ligand=ligands, gains=gains, histories=HISTORIES,
                            cells=CELLS, hours=HOURS, elapsed_hours=OFFSETS * COARSE * CLOCK,
                            switch_hours=[START[a] * COARSE * CLOCK for a in AGES], branches=BRANCHES,
                            dt=[H.FINE, COARSE], mask=mask)
    temp.rename(target)
    result = dict(sha256=S.sha(target), parent_max_marker_error=max_replay_error, max_ligand_budget=max_budget)
    print(f"{label}: matched parent, wrote both withdrawals and controls", flush=True)
    return label, result


def run():
    verify()
    OUT.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(3, mp_context=get_context("spawn")) as pool:
        arms = dict(pool.map(run_set, MASKS))
    S.write(OUT / "runs.json", dict(registration=S.sha(PIN), arms=arms))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["register", "run"])
    {"register": register, "run": run}[parser.parse_args().action]()
