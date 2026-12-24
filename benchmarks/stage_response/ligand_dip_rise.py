"""Factorial replay of each history's dip and rise on the original stochastic clock."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from benchmarks.stage_response import four_change_recovery_ligand as R

S, L, W = R.S, R.L, R.W
STUDY = "2026-11-24-ligand-dip-rise"
OUT = W.H.OUTROOT / "ligand-dip-rise-v1"
REVIEW = L.ROOT / "archive/study-reviews" / STUDY
PIN = L.ROOT / "archive/study-launches" / STUDY / "registration.json"
ARMS = ("flat", "dip", "rise", "sequence")


def split_indices(source):
    base = source[0]
    trough = source.argmin(axis=0)
    index = np.arange(len(source))[:, None]
    returning = (index > trough) & (source >= base)
    assert np.all(trough > 0) and returning.any(axis=0).all()
    crossing = returning.argmax(axis=0)
    assert np.all(np.where(index < crossing, source <= base, source >= base))
    return trough, crossing


def stimulus(source, arm):
    if arm == "flat":
        return np.broadcast_to(source[0], source.shape)
    if arm == "dip":
        return np.minimum(source, source[0])
    if arm == "rise":
        return np.maximum(source, source[0])
    if arm == "sequence":
        return source
    raise ValueError(arm)


def register():
    R.verify()
    runs = S.read(R.OUT / "runs.json")
    assert runs["pin"] == S.sha(R.PIN)
    files = [Path(__file__), Path(__file__).with_name("ligand_dip_rise_score.py"),
             L.ROOT / "docs/ligand_dip_rise_protocol.md", R.PIN, R.OUT / "runs.json",
             R.OUT / "assessment.json"]
    for level in R.LEVELS:
        for arm in ("replay", "fixed72"):
            path = R.OUT / f"{arm}_{level}.npz"
            assert runs["cases"][path.stem]["sha256"] == S.sha(path)
            files.append(path)
        path = R.OUT / f"driver_{level}.npy"
        assert runs["drivers"][level] == S.sha(path)
        source = np.load(path, mmap_mode="r")
        _, crossing = split_indices(source)
        early = np.arange(len(source))[:, None] < crossing
        combined = np.where(early, stimulus(source,"dip"), stimulus(source,"rise"))
        np.testing.assert_array_equal(combined, source)
        files.append(path)
    S.write(PIN,dict(utc=datetime.now(timezone.utc).isoformat(), inputs={str(p):S.sha(p) for p in files}))


def verify():
    R.verify()
    for path, expected in S.read(PIN)["inputs"].items():
        if S.sha(Path(path)) != expected:
            raise ValueError(f"Registered input changed: {path}")


def run_case(task):
    arm, lv = task
    level = R.LEVELS[lv]
    dt = (W.H.FINE, W.COARSE)[lv]
    hourly_steps = (R.TICKS - R.TICKS[0]) * (2 - lv)
    source = np.load(R.OUT / f"driver_{level}.npy", mmap_mode="r")
    trough, crossing = split_indices(source)
    imposed = stimulus(source, arm)
    early_reference = "replay" if arm in ("dip","sequence") else "fixed72"
    with np.load(R.OUT / f"{early_reference}_{level}.npz") as parent:
        reference = parent["states"]
        np.testing.assert_array_equal(parent["hours"], L.HOURS)
        np.testing.assert_array_equal(parent["histories"], W.HISTORIES)
        np.testing.assert_array_equal(parent["cells"], W.CELLS)
    with np.load(R.PARENT) as parent:
        gains = parent["gains"]
    pars, ligand_pars = S.parameters(0)
    batch = W.H.Batch(pars, ligand_pars, reference[0], 0., gains, np.zeros_like(gains), dt, True)
    batch.F0 = source[0].copy()
    batch.F = imposed[0]
    enabled = np.ones(len(gains), bool)
    net, absolute = np.zeros_like(batch.F), np.zeros_like(batch.F)
    trace = np.empty_like(reference)
    trace[0] = batch.x
    k, j, max_error = 0, 1, 0.
    for block in R.noise_blocks(lv):
        for xi in block:
            batch.step(R.TICKS[0] * W.COARSE + k * dt, "abrupt", xi, enabled)
            k += 1
            adjustment = imposed[k] - batch.F
            net += adjustment
            absolute += np.abs(adjustment)
            batch.F = imposed[k]
            if k == hourly_steps[j]:
                trace[j] = batch.x
                residual = batch.F-batch.F0-batch.Pint+batch.Dint-net
                scale = np.maximum.reduce((batch.F0, batch.Pint, batch.Dint, absolute))
                max_error = max(max_error, float(np.max(np.abs(residual) / scale)))
                j += 1
    assert j == len(L.HOURS) and k == len(source)-1 and max_error < 1e-10
    assert np.isfinite(trace).all() and (trace >= 0).all() and (trace[...,3] <= 1).all()
    if arm in ("flat","sequence"):
        np.testing.assert_array_equal(trace, reference)
    else:
        mask = hourly_steps[:,None] <= crossing
        np.testing.assert_array_equal(trace[mask], reference[mask])
    path = OUT/f"{arm}_{level}.npz"
    temp = path.with_suffix(".partial.npz")
    with temp.open("xb") as f:
        np.savez_compressed(f, states=trace, ligand=imposed[hourly_steps], hours=L.HOURS,
                            trough_step=trough, crossing_step=crossing, histories=W.HISTORIES,
                            cells=W.CELLS, net_external=net, absolute_external=absolute)
    temp.rename(path)
    print(f"Finished {arm}, {level}",flush=True)
    return path.stem,dict(sha256=S.sha(path),max_balance_error=max_error)


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=False)
    tasks = [(arm,lv) for lv in range(2) for arm in ARMS]
    with ProcessPoolExecutor(4,mp_context=get_context("spawn")) as pool:
        results = dict(pool.map(run_case,tasks))
    S.write(OUT/"runs.json",dict(pin=S.sha(PIN),cases=results))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
