"""Titrate fixed shared ligand using identical paired post-plateau continuations."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from benchmarks.stage_response import ligand_plateau_duration as T
from benchmarks.stage_response import ligand_plateau_duration_score as D

S, W = T.S, T.W
STUDY = "2026-11-24-ligand-maintenance-level"
OUT = W.H.OUTROOT / "ligand-maintenance-level-v1"
PIN = T.L.ROOT / "archive/study-launches" / STUDY / "registration.json"
REVIEW = T.L.ROOT / "archive/study-reviews" / STUDY
HOLD, FOLLOW = 120, 24
SCALES = {"absolute": 100000, "fraction": 1000}
GRIDS = {"absolute": [0, 1000, 2000, *range(3000, 10001, 200)],
         "fraction": list(range(0, 1001, 100))}
TARGETS = (24, 44, 48)


def register():
    T.verify()
    runs = S.read(T.OUT / "runs.json")
    assert runs["pin"] == S.sha(T.PIN)
    files = [T.PIN, T.OUT / "runs.json", Path(__file__),
             Path(__file__).with_name("ligand_maintenance_level_score.py"),
             T.L.ROOT / "docs/ligand_maintenance_level_protocol.md"]
    for level in T.R.LEVELS:
        for branch in ("held", f"hold{HOLD}"):
            name = f"{branch}_{level}"
            path = T.OUT / f"{name}.npz"
            assert S.sha(path) == runs["cases"][name]["sha256"]
            files.append(path)
    S.write(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), grids=GRIDS, scale=SCALES,
                      targets=TARGETS, hold_hours=HOLD, follow_hours=FOLLOW,
                      inputs={str(p):S.sha(p) for p in files}))


def verify():
    T.verify()
    for name, expected in S.read(PIN)["inputs"].items():
        if S.sha(Path(name)) != expected:
            raise ValueError(f"Registered input changed: {name}")


@lru_cache(maxsize=2)
def parent(lv):
    level = T.R.LEVELS[lv]
    with np.load(T.OUT / f"hold{HOLD}_{level}.npz") as f:
        for name, expected in (("histories",W.HISTORIES),("cells",W.CELLS),
                               ("relative_hours",np.arange(T.FOLLOW+1))):
            np.testing.assert_array_equal(f[name],expected)
        release, baseline, high = (f[k] for k in ("release","baseline","high"))
        np.testing.assert_array_equal(release, f["arrival"]+HOLD)
        baseline_path = f["states"][:FOLLOW+1]
    with np.load(T.OUT / f"held_{level}.npz") as f:
        np.testing.assert_array_equal(release,f["arrival"]+HOLD)
        ages = release + np.arange(FOLLOW+1)[:,None]
        indices = np.searchsorted(f["hours"], ages)
        np.testing.assert_array_equal(f["hours"][indices], ages)
        high_path = f["states"][indices,T.INDEX]
    np.testing.assert_array_equal(high_path[0],baseline_path[0])
    with np.load(T.R.PARENT) as f:
        gains = f["gains"]
    return release, baseline, high, gains, baseline_path, high_path


def concentration(axis, value, baseline, high):
    if axis == "absolute":
        return np.full_like(high, value / SCALES[axis])
    if axis != "fraction":
        raise ValueError(axis)
    if value == SCALES[axis]:
        return high.copy()
    return baseline + (value / SCALES[axis]) * (high-baseline)


def name(axis, value, lv):
    return f"{axis}_{value:05d}_{T.R.LEVELS[lv]}"


def simulate(task):
    axis, value, lv = task
    release, baseline, high, gains, base_path, high_path = parent(lv)
    clamp = concentration(axis, value, baseline, high)
    states, error = T.integrate(high_path[0], gains, high, clamp, release, FOLLOW, lv)
    if axis == "fraction" and value in (0,SCALES["fraction"]):
        np.testing.assert_array_equal(states, base_path if value == 0 else high_path)
    classes = D.P.classify(states)
    both = np.logical_and.reduce([((classes==i).all(axis=0).sum(axis=-1)>=2) for i in (0,1)])
    key = name(*task)
    path = OUT / f"{key}.npz"
    tmp = path.with_suffix(".partial.npz")
    with tmp.open("xb") as f:
        np.savez_compressed(f, states=states, ligand=clamp, baseline=baseline, high=high,
                            release=release, relative_hours=np.arange(FOLLOW+1), histories=W.HISTORIES,
                            cells=W.CELLS, axis=axis, value=value)
    tmp.rename(path)
    return key, dict(sha256=S.sha(path), retained=int(both.sum()), max_balance_residual=error)


def refinement(runs):
    extra = {}
    for axis, grid in GRIDS.items():
        intervals = set()
        for lv in range(2):
            n = np.array([runs[name(axis, v, lv)]["retained"] for v in grid])
            for target in TARGETS:
                hits = np.flatnonzero(n>=target)
                if len(hits):
                    if hits[0]>0:
                        intervals.add(int(hits[0])-1)
                else:
                    peak = int(n.argmax())
                    intervals.update(i for i in (peak-1,peak) if 0<=i<len(grid)-1)
        pieces = 8 if axis=="absolute" else 10
        extra[axis] = sorted({v for i in intervals for v in
                              range(grid[i],grid[i+1],(grid[i+1]-grid[i])//pieces)}-set(grid))
    return extra


def run():
    verify()
    OUT.mkdir(parents=True, exist_ok=False)
    runs = {}
    with ProcessPoolExecutor(6, mp_context=get_context("spawn")) as pool:
        def execute(grids):
            tasks = [(axis,v,lv) for axis,grid in grids.items() for v in grid for lv in range(2)]
            for i,(key,record) in enumerate(pool.map(simulate,tasks),1):
                runs[key] = record
                if i%12==0 or i==len(tasks):
                    print(f"Verified {i}/{len(tasks)} trajectories in this pass",flush=True)
        execute(GRIDS)
        extra = refinement(runs)
        S.write(OUT / "refinement.json",extra)
        execute(extra)
    S.write(OUT / "runs.json",dict(pin=S.sha(PIN), refinement=extra, cases=runs))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
