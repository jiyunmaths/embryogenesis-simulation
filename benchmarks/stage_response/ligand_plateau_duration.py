"""Withdraw a history's high ligand plateau after a fixed number of nominal hours."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from benchmarks.stage_response import ligand_climb_plateau as C

R, L, W, S = C.R, C.L, C.W, C.S
STUDY = "2026-11-24-ligand-plateau-duration"
OUT = W.H.OUTROOT / "ligand-plateau-duration-v1"
PIN = L.ROOT / "archive/study-launches" / STUDY / "registration.json"
REVIEW = L.ROOT / "archive/study-reviews" / STUDY
HOLDS = (0, 6, 12, 24, 48, 72, 120)
FOLLOW = 96
INDEX = np.arange(len(W.HISTORIES))


def ticks(hours):
    return W.START[40] + np.rint(hours / (W.CLOCK * W.COARSE)).astype(int)


def register():
    C.verify()
    runs = S.read(C.OUT / "runs.json")
    assert runs["pin"] == S.sha(C.PIN)
    files = [C.PIN, C.OUT / "runs.json", Path(__file__),
             Path(__file__).with_name("ligand_plateau_duration_score.py"),
             L.ROOT / "docs/ligand_plateau_duration_protocol.md"]
    for lv in range(2):
        for arm in ("climb_plateau", "climb"):
            path = C.data_path(arm, lv)
            assert S.sha(path) == runs["cases"][path.stem]["sha256"]
            files.append(path)
        driver = R.OUT / f"driver_{R.LEVELS[lv]}.npy"
        assert S.sha(driver) == S.read(R.OUT / "runs.json")["drivers"][R.LEVELS[lv]]
        files.append(driver)
    S.write(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), holds=list(HOLDS), follow=FOLLOW,
                      inputs={str(p): S.sha(p) for p in files}))


def verify():
    C.verify()
    for p, digest in S.read(PIN)["inputs"].items():
        if S.sha(Path(p)) != digest:
            raise ValueError(f"Registered file changed: {p}")


def blocks(starts, count, lv):
    earliest = int(starts.min())
    generators = L.noise_generators(earliest)
    for start, row in zip(starts, generators):
        for rng in row:
            rng.standard_normal((2 * int(start - earliest), 3))
    for i in range(0, count, 100):
        size = min(100, count - i)
        z = np.empty((2 * size, len(INDEX), len(W.CELLS), 3))
        for h, row in enumerate(generators):
            for c, rng in enumerate(row):
                z[:, h, c] = rng.standard_normal((2 * size, 3))
        yield z if lv == 0 else (z[::2] + z[1::2]) / np.sqrt(2)


def integrate(x, gains, old_ligand, clamp, start, duration, lv, control_at_one=None):
    """Each row restarts on its own absolute tick and is sampled on the legacy hourly grid."""
    dt = (W.H.FINE, W.COARSE)[lv]
    absolute = ticks(start + np.arange(duration + 1)[:, None])
    steps = (absolute - absolute[0]) * (2 - lv)
    captures = {}
    for j in range(1, duration + 1):
        for k in np.unique(steps[j]):
            captures[int(k)] = (j, np.flatnonzero(steps[j] == k))
    def batch_with(signal):
        batch = W.H.Batch(*S.parameters(0), x, 0., gains, np.zeros_like(gains), dt, True)
        batch.F0 = old_ligand.copy()
        batch.F = signal.copy()
        return batch
    batch = batch_with(clamp)
    check = batch_with(old_ligand) if control_at_one is not None else None
    external = clamp - old_ligand
    throughput = np.abs(external)
    max_residual = 0.
    trace = np.empty((duration + 1, *x.shape))
    trace[0] = x
    enabled = np.ones(len(INDEX), bool)
    k = 0
    reads = 0
    max_check_step = int(steps[1].max())
    for block in blocks(absolute[0], int((absolute[-1] - absolute[0]).max()), lv):
        for xi in block:
            # The inherited abrupt-withdrawal drive is identically zero at every age.
            elapsed = k * dt
            batch.step(elapsed, "abrupt", xi, enabled)
            if check is not None and k < max_check_step:
                check.step(elapsed, "abrupt", xi, enabled)
                check.F = old_ligand
            k += 1
            correction = clamp - batch.F
            external += correction
            throughput += np.abs(correction)
            batch.F = clamp
            if k in captures:
                j, h = captures[k]
                trace[j,h] = batch.x[h]
                reads += len(h)
                residual = clamp - old_ligand - batch.Pint + batch.Dint - external
                scale = np.maximum.reduce((old_ligand, batch.Pint, batch.Dint, throughput))
                max_residual = max(max_residual, float(np.max(np.abs(residual) / scale)))
                if j == 1 and check is not None:
                    np.testing.assert_array_equal(check.x[h], control_at_one[h])
    assert reads == duration * len(INDEX) and k == steps[-1].max()
    assert max_residual < 1e-10 and np.isfinite(trace).all()
    assert (trace >= 0).all() and (trace[..., 3] <= 1).all()
    return trace, max_residual


def save(name, error, **arrays):
    path = OUT / f"{name}.npz"
    tmp = path.with_suffix(".partial.npz")
    with tmp.open("xb") as f:
        np.savez_compressed(f, histories=W.HISTORIES, cells=W.CELLS, **arrays)
    tmp.rename(path)
    print(f"Completed {name}", flush=True)
    return name, dict(sha256=S.sha(path), max_balance_residual=error)


def held(lv):
    level = R.LEVELS[lv]
    source = np.load(R.OUT / f"driver_{level}.npy", mmap_mode="r")
    steps = (R.TICKS - R.TICKS[0]) * (2 - lv)
    hourly = source[steps]
    high = np.median(hourly[L.HOURS >= 288], axis=0)
    arrival_idx = C.arrival(hourly, high, .9)
    arrival = L.HOURS[arrival_idx]
    with np.load(C.data_path("climb_plateau", lv)) as f:
        np.testing.assert_array_equal(f["reach"], steps[arrival_idx])
        np.testing.assert_array_equal(f["high"], high)
        np.testing.assert_array_equal(f["histories"], W.HISTORIES)
        np.testing.assert_array_equal(f["cells"], W.CELLS)
        original = f["states"]
    with np.load(R.PARENT) as f:
        gains = f["gains"]
    start = int(L.HOURS[-2])
    stop = int(arrival.max()) + max(HOLDS) + FOLLOW
    ext, error = integrate(original[-2], gains, high, high, np.full(len(INDEX), start),
                           stop - start, lv)
    np.testing.assert_array_equal(ext[:2], original[-2:])
    full = np.concatenate((original[:-2], ext))
    return save(f"held_{level}", error, states=full, hours=np.arange(L.HOURS[0], stop+1),
                arrival=arrival, baseline=source[0], high=high)


def withdraw(task):
    hold, lv = task
    level = R.LEVELS[lv]
    with np.load(OUT / f"held_{level}.npz") as f:
        arrival, high, baseline = (f[k] for k in ("arrival", "high", "baseline"))
        start = arrival + hold
        idx = start - f["hours"][0]
        ref = f["states"]
        initial, one = ref[idx, INDEX], ref[idx+1, INDEX]
    with np.load(R.PARENT) as f:
        gains = f["gains"]
    states, error = integrate(initial, gains, high, baseline, start, FOLLOW, lv, control_at_one=one)
    if hold == 0:
        ages = start + np.arange(FOLLOW + 1)[:, None]
        j, h = np.where(ages <= L.HOURS[-1])
        with np.load(C.data_path("climb", lv)) as f:
            np.testing.assert_array_equal(states[j,h], f["states"][ages[j,h]-L.HOURS[0],h])
    return save(f"hold{hold}_{level}", error, states=states, relative_hours=np.arange(FOLLOW+1),
                release=start, arrival=arrival, baseline=baseline, ligand=baseline, high=high)


def run():
    verify()
    OUT.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(4, mp_context=get_context("spawn")) as pool:
        runs = dict(pool.map(held, range(2)))
        runs.update(pool.map(withdraw, [(d,lv) for d in HOLDS for lv in range(2)]))
    S.write(OUT / "runs.json", dict(pin=S.sha(PIN), cases=runs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("register", "run"))
    {"register":register, "run":run}[parser.parse_args().action]()
