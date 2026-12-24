"""Hourly whole-to-single ligand handoff in matched post-pulse recipients."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
from numba import njit
from scipy.interpolate import CubicSpline

from benchmarks.stage_response import withdrawal_ligand_segments as segments
from benchmarks.stage_response.candidate1_subsets import hill4
from benchmarks.stage_response.fresh_reverse_pulse_score import classify

parent, p = segments.parent, segments.p
STUDY = "2026-11-25-withdrawal-handoff-hourly"
OUT = parent.OUT.parent / "withdrawal-handoff-hourly-v1"
PIN = p.ROOT / "archive/study-launches" / STUDY / "registration.json"
REVIEW = p.ROOT / "archive/study-reviews" / STUDY
HOURS = np.arange(120, 169)
HORIZONS = segments.HORIZONS
# Final two lanes follow uninterrupted whole and single ligand.
START = 118
PANELS = [(clock, method, "sharp") for clock in p.LEVELS for method in ("DOP853", "RK45")]
PANELS.append(("fine", "DOP853", "smooth"))
GOAL = {"NANOG": 2, "GATA6": 1}


def read(path):
    return json.loads(path.read_text())


def register():
    segments.verify()
    assert read(segments.OUT / "run.json")["registration"] == p.digest(segments.PIN)
    paths = [Path(__file__), p.ROOT / "docs/withdrawal_handoff_hourly_protocol.md",
             segments.PIN, segments.OUT / "run.json", parent.OUT / "run.json",
             segments.REVIEW / "audit.json", segments.REVIEW / "assessment.json",
             Path(__file__).with_name("fresh_reverse_pulse_score.py")]
    p.write_json(PIN, dict(utc=datetime.now(timezone.utc).isoformat(), hours=HOURS.tolist(),
                           horizons=HORIZONS, panels=PANELS, goal=GOAL,
                           hashes={str(path): p.digest(path) for path in paths}))


def verify():
    for file, digest in read(PIN)["hashes"].items():
        if p.digest(Path(file)) != digest:
            raise ValueError(f"Changed registered input: {file}")


@njit(cache=True)
def focal_rates(x, signal, params):
    (vg1, vg2, vn1, vn2, vr1, vr2, va, vin, kg, kn, kr, ke, kgg, kng, ken,
     knn, kgn, kgr, knr, kd, ka, ki, _, _, _, _) = params
    out = np.empty_like(x)
    for i in range(x.shape[0]):
        for a in range(x.shape[2]):
            f = signal[i, a]
            for j in range(x.shape[1]):
                g, n, r, e = x[i, j, a]
                e3 = e**3
                out[i,j,a,0] = ((vg1*e3/(ke**3+e3) + vg2*hill4(g,kgg**4))
                                *(1-hill4(n,kng**4)) - kg*g)
                out[i,j,a,1] = ((vn1*(1-e3/(ken**3+e3)) + vn2*hill4(n,knn**4))
                                *(1-hill4(g,kgn**4)) - kn*n)
                out[i,j,a,2] = vr2*g/(kgr+g) + vr1*(1-n/(knr+n)) - kr*r
                out[i,j,a,3] = va*r*f/(f+kd)*(1-e)/(ka+1-e) - vin*e/(ki+e)
    return out


def simulate(prefix, history, method, style):
    interp = CubicSpline(parent.GRID, history, axis=0, extrapolate=False)
    x = np.repeat(prefix[:,:,1:2,:], len(HOURS)+2, axis=2)
    x[:,:,-1] = prefix[:,:,0]
    assert [p.P[k] for k in ("r","s","q","u","v","w")] == [3,4,4,3,4,4]
    control = interp(parent.GRID[START])[:, [1,0]].copy()
    trial = x[:,:,-2:].copy()
    np.testing.assert_allclose(focal_rates(trial, control, p.VALUES),
                               parent.target_rhs(trial, control[:,None]), rtol=1e-11, atol=1e-13)
    left = START
    tails, drifts, ends = [], [], []
    for right in [*range(START+1,171), *HORIZONS]:
        weight = np.r_[HOURS <= left, False, True].astype(float)
        def rates(t, state):
            if style == "smooth" and left < 170:
                fraction = np.clip((t*p.CLOCK-HOURS+2)/4, 0., 1.)
                weight[:-2] = fraction**2*(3.-2.*fraction)
            donor = interp(t)
            if donor.min() < 0:
                raise ValueError("Negative ligand")
            signal = donor[:,1,None] + (donor[:,0,None]-donor[:,1,None])*weight
            return focal_rates(state, signal, p.VALUES)
        hours = [left, right] if right not in HORIZONS else [left, *range(right-24,right+1)]
        samples = parent.solve(x, rates, method, parent.GRID[hours])
        if samples[...,3].max() > 1+1e-8:
            raise ValueError("Unphysical ERK activity")
        x = samples[-1].copy()
        if right in HORIZONS:
            tail = samples[-25:]
            tails.append(parent.nf.activity_bands(tail[...,0], tail[...,1], p.BOUNDS))
            ends.append(x)
            drifts.append(np.max(abs(rates(parent.GRID[right],x)/p.BOUNDS), axis=-1))
        left = right
    return np.stack(tails), np.stack(drifts), np.stack(ends)


def run_group(task):
    origin, clock, method, style = task
    native_manifest = read(parent.OUT / "run.json")["hashes"]
    anchor_manifest = read(segments.OUT / "run.json")["hashes"]
    anchors = [segments.SCHEDULES.index(s) for s in ((1,0,120),(1,0,168),(1,1,0),(0,0,0))]
    lanes = [0,len(HOURS)-1,len(HOURS),len(HOURS)+1]
    for stem, ids, cells, _, signals, *_ in parent.chunks(origin,clock,method):
        native = parent.OUT / f"{origin}_{stem}.npz"
        anchor = segments.OUT / f"{origin}_{style}_{stem}.npz"
        if p.digest(native)!=native_manifest[native.name] or p.digest(anchor)!=anchor_manifest[anchor.name]:
            raise ValueError("Source checksum mismatch")
        with np.load(native) as z:
            assert np.array_equal(ids,z["histories"]) and np.array_equal(cells,z["targets"])
            prefix = z["trace"][START]
        tails, drift, ends = simulate(prefix, signals, method, style)
        scores = np.stack([classify(t,d) for t,d in zip(tails,drift,strict=True)])
        with np.load(anchor) as z:
            assert np.array_equal(ids,z["histories"]) and np.array_equal(cells,z["targets"])
            labels, old_rates = z["classes"], z["drift"]
            old = np.stack([classify(labels[h-24:h+1],old_rates[k]) for k,h in enumerate(HORIZONS)])
            same = np.array_equal(scores[...,lanes], old[...,anchors])
            err = np.max(abs(ends[...,lanes,:]-z["ends"][...,anchors,:])/p.BOUNDS)
            if not same or err >= 1e-5:
                raise ValueError(f"Failed prior anchor {origin} {stem} {err}")
        p.save(OUT/f"{origin}_{style}_{stem}.npz", histories=ids, targets=cells, tails=tails,
               drift=drift, ends=ends, anchor_error=err)
    print("Completed", *task, flush=True)


def run():
    verify()
    segments.verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token = OUT / "registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Existing output belongs to another registration")
    token.write_text(p.digest(PIN)+"\n")
    tasks = [(o,*a) for a in PANELS for o in GOAL]
    with ProcessPoolExecutor(max_workers=5) as pool:
        list(pool.map(run_group,tasks))
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),
                 hashes={f.name:p.digest(f) for f in sorted(OUT.glob("*.npz"))}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
