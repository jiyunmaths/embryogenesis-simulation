"""Replay a finite ligand climb, a high plateau, and matched onset controls."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

from benchmarks.stage_response import ligand_dip_rise as D

R, L, W, S = D.R, D.L, D.W, D.S
STUDY = "2026-11-24-ligand-climb-plateau"
PIN = L.ROOT / "archive/study-launches" / STUDY / "registration.json"
REVIEW = L.ROOT / "archive/study-reviews" / STUDY
OUT = W.H.OUTROOT / "ligand-climb-plateau-v1"
NEW = ("climb", "step_now", "climb_plateau", "step_at_rise", "step_at_arrival", "climb80", "climb95")
REFERENCES = {"flat": "flat", "natural": "rise"}
ARMS = (*NEW, *REFERENCES)
CUTOFFS = {"climb80": .80, "climb95": .95}


def arrival(hourly, high, fraction):
    threshold = hourly[0] + fraction * (high - hourly[0])
    qualifies = sliding_window_view(hourly >= threshold, 9, axis=0).all(axis=-1)
    if not qualifies.any(axis=0).all():
        raise ValueError("Missing eight-hour plateau confirmation")
    return qualifies.argmax(axis=0)


def make_input(source, lv, arm):
    steps = (R.TICKS - R.TICKS[0]) * (2 - lv)
    hourly = source[steps]
    high = np.median(hourly[L.HOURS >= 288], axis=0)
    assert (high > source[0]).all()
    rise = D.split_indices(source)[1]
    reach = steps[arrival(hourly, high, CUTOFFS.get(arm, .90))]
    assert (reach > rise).all()
    if arm in ("step_now", "step_at_rise", "step_at_arrival"):
        start = {"step_now": np.zeros_like(rise), "step_at_rise": rise, "step_at_arrival": reach}[arm]
        signal = np.where(np.arange(len(source))[:, None] >= start, high, source[0])
        handoff = start
        reference = "flat"
    elif arm in ("climb", "climb_plateau", "climb80", "climb95"):
        after = high if arm == "climb_plateau" else source[0]
        signal = np.where(np.arange(len(source))[:, None] < reach, np.maximum(source, source[0]), after)
        handoff = reach
        reference = "rise"
    else:
        raise ValueError(arm)
    return signal, high, rise, reach, handoff, reference


def data_path(arm, lv):
    level = R.LEVELS[lv]
    if arm in REFERENCES:
        return D.OUT / f"{REFERENCES[arm]}_{level}.npz"
    return OUT / f"{arm}_{level}.npz"


def register():
    D.verify()
    runs = S.read(D.OUT/"runs.json")
    assert runs["pin"] == S.sha(D.PIN)
    files = [D.PIN, D.OUT/"runs.json", D.OUT/"assessment.json", Path(__file__),
             Path(__file__).with_name("ligand_climb_plateau_score.py"),
             L.ROOT/"docs/ligand_climb_plateau_protocol.md"]
    for lv in range(2):
        for arm in REFERENCES:
            p = data_path(arm,lv)
            assert S.sha(p) == runs["cases"][p.stem]["sha256"]
            files.append(p)
    S.write(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), inputs={str(p): S.sha(p) for p in files}))


def verify():
    D.verify()
    for p, digest in S.read(PIN)["inputs"].items():
        if S.sha(Path(p)) != digest:
            raise ValueError(f"Registered file changed: {p}")


def simulate(task):
    arm, lv = task
    level = R.LEVELS[lv]
    steps = (R.TICKS - R.TICKS[0]) * (2 - lv)
    dt = (W.H.FINE, W.COARSE)[lv]
    source = np.load(R.OUT/f"driver_{level}.npy", mmap_mode="r")
    signal, high, rise, reach, handoff, reference = make_input(source, lv, arm)
    with np.load(D.OUT/f"{reference}_{level}.npz") as parent:
        old = parent["states"]
    with np.load(R.PARENT) as parent:
        gains = parent["gains"]
    pars, ligand_pars = S.parameters(0)
    batch = W.H.Batch(pars, ligand_pars, old[0], 0., gains, np.zeros_like(gains), dt, True)
    batch.F0 = source[0].copy()
    batch.F = signal[0]
    external = (batch.F - batch.F0).copy()
    throughput = np.abs(external)
    trace = np.empty_like(old)
    trace[0] = batch.x
    enabled = np.ones(len(gains),bool)
    k, j, max_error = 0, 1, 0.
    for block in R.noise_blocks(lv):
        for xi in block:
            batch.step(R.TICKS[0]*W.COARSE + k*dt, "abrupt", xi, enabled)
            k += 1
            correction = signal[k] - batch.F
            external += correction
            throughput += np.abs(correction)
            batch.F = signal[k]
            if k == steps[j]:
                trace[j] = batch.x
                residual = batch.F - batch.F0 - batch.Pint + batch.Dint - external
                scale = np.maximum.reduce((batch.F0, batch.Pint, batch.Dint, throughput))
                max_error = max(max_error, float(np.max(np.abs(residual)/scale)))
                j += 1
    assert j == len(steps) and k == len(signal)-1 and max_error < 1e-10
    assert np.isfinite(trace).all() and (trace >= 0).all() and (trace[...,3] <= 1).all()
    before = steps[:,None] <= handoff
    np.testing.assert_array_equal(trace[before],old[before])
    target = data_path(arm,lv)
    tmp = target.with_suffix(".partial.npz")
    with tmp.open("xb") as f:
        np.savez_compressed(f, states=trace, ligand=signal[steps], hours=L.HOURS, histories=W.HISTORIES,
                            cells=W.CELLS, high=high, reach=reach, rise=rise, handoff=handoff,
                            net_external=external, absolute_external=throughput)
    tmp.rename(target)
    print(f"Completed {arm}, {level}",flush=True)
    return target.stem,dict(sha256=S.sha(target), max_balance_residual=max_error)


def run():
    verify()
    OUT.mkdir(parents=True, exist_ok=False)
    tasks = [(arm,lv) for arm in NEW for lv in range(2)]
    with ProcessPoolExecutor(4, mp_context=get_context("spawn")) as pool:
        cases = dict(pool.map(simulate,tasks))
    S.write(OUT/"runs.json",dict(pin=S.sha(PIN),cases=cases))


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
