"""Measure pair-specific starting GATA6 thresholds at the fixed lower ligand."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import lower_ligand_nanog_receptor as omission

parent, circuit, p = omission.parent, omission.circuit, omission.p
triple = omission.triple
PANELS = triple.PANELS
NAME = "2026-11-26-lower-ligand-gata6-fraction"
LAUNCH = p.ROOT / "archive/study-launches" / NAME
REVIEW = p.ROOT / "archive/study-reviews" / NAME
OUT = omission.OUT.parent / "lower-ligand-gata6-fraction-v1"
PIN = LAUNCH / "registration.json"
MAX_TICK, GRID_STEP = 10000, 100
CHUNK = 256
EXCURSION = 6


def register():
    parent.check(omission.PIN)
    manifest = omission.OUT / "run.json"
    parent.check(manifest)
    assert triple.double.single.read(manifest)["registration"] == p.digest(omission.PIN)
    paths = [Path(__file__), p.ROOT/"docs/lower_ligand_gata6_fraction_protocol.md",
             omission.PIN, manifest, Path(circuit.model.__file__), Path(circuit.feedback.__file__),
             Path(circuit.model.nf.__file__), Path(circuit.classify.__code__.co_filename)]
    fine = triple.load_npz(omission.design("fine"))
    for pan in PANELS:
        d = triple.load_npz(omission.design(pan))
        for key in triple.IDS:
            np.testing.assert_array_equal(d[key],fine[key])
        assert len(set(d["pair"])) == len(d["pair"]) == 56
        assert np.all(d["f"]==0.05790566688642863) and np.all(d["x"][1,:,0]>d["x"][0,:,0])
        np.testing.assert_array_equal(d["x"][0,:,1:],d["x"][1,:,1:])
        paths.extend([omission.design(pan),omission.OUT/f"{pan}.npz"])
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),max_tick=MAX_TICK,
                          scout_step=GRID_STEP,refined_step=1,hashes=circuit.hashes(paths)))


def interpolate(d, pairs, ticks):
    x = d["x"][0,pairs].copy()
    g1 = d["x"][1,pairs,0]
    x[:,0] += (ticks/MAX_TICK)*(g1-x[:,0])
    x[ticks==MAX_TICK,0] = g1[ticks==MAX_TICK]
    return x


def simulate(panel,d,pairs,ticks):
    method = "RK45" if panel=="fine_rk45" else "DOP853"
    hours = np.arange(parent.END+1)/p.CLOCK
    data = {name:[] for name in ("bands","marker","category","end","drift")}
    for begin in range(0,len(ticks),CHUNK):
        sl = slice(begin,begin+CHUNK)
        initial = interpolate(d,pairs[sl],ticks[sl])
        ligand = d["f"][pairs[sl]]
        def rate(x):
            if method=="RK45":
                return circuit.feedback.independent_rates(x,ligand,1.,0.)
            return circuit.model.target_rhs(x,ligand)
        trace = circuit.model.solve(initial,lambda t,x:rate(x),method,hours)
        if trace[...,3].max()>1+1e-8:
            raise ValueError("ERK outside activity bounds")
        band = parent.restoration.labels(trace)
        drift = np.max(abs(rate(trace[-1])/p.BOUNDS),axis=1)
        assert (band[0]==2).all() and np.isfinite(drift).all()
        marker = circuit.classify(band[-25:],drift)
        outcome = np.where((marker==2)&(band!=2).any(axis=0),EXCURSION,marker)
        for key,value in zip(data,(band.T,marker,outcome,trace[-1],drift),strict=True):
            data[key].append(value)
    return {key:np.concatenate(arrays) for key,arrays in data.items()} | {"pair_index":pairs,"tick":ticks}


def evaluate(panel):
    d = triple.load_npz(omission.design(panel))
    n = len(d["pair"])
    grid = np.arange(0,MAX_TICK+1,GRID_STEP)
    pairs,ticks = np.repeat(np.arange(n),len(grid)), np.tile(grid,n)
    scout = simulate(panel,d,pairs,ticks)
    with np.load(omission.OUT/f"{panel}.npz") as old:
        errors = []
        for which,t in [(0,0),(1,MAX_TICK)]:
            side = ticks==t
            np.testing.assert_array_equal(scout["bands"][side],old["bands"][:,which].T)
            np.testing.assert_array_equal(scout["marker"][side],old["marker"][which])
            errors.append(np.max(abs(scout["end"][side]-old["endpoint"][which])/p.BOUNDS))
    if max(errors)>=1e-5:
        raise ValueError(f"{panel} control error: {errors}")
    outcomes = scout["category"].reshape(n,len(grid))
    assert (outcomes[:,0]==0).all() and (outcomes[:,-1]==2).all()
    target,interval = np.nonzero(outcomes[:,1:]!=outcomes[:,:-1])
    dense_ticks = (grid[interval,None]+np.arange(1,GRID_STEP)).ravel()
    dense = simulate(panel,d,np.repeat(target,GRID_STEP-1),dense_ticks)
    result = {key:np.concatenate((scout[key],dense[key])) for key in scout}
    p.save(OUT/f"{panel}.npz",**result,control_error=errors)
    print(f"{panel}: {len(ticks)} grid runs and {len(dense_ticks)} refinements",flush=True)


def run():
    parent.check(PIN)
    OUT.mkdir(parents=True,exist_ok=True)
    token = OUT/"registration.sha256"
    if (OUT/"run.json").exists() or (token.exists() and token.read_text().strip()!=p.digest(PIN)):
        raise FileExistsError("Completed run or different registration")
    token.write_text(p.digest(PIN)+"\n")
    with ProcessPoolExecutor(max_workers=len(PANELS)) as workers:
        list(workers.map(evaluate,PANELS))
    p.write_json(OUT/"run.json",dict(utc=datetime.now(timezone.utc).isoformat(),
                 registration=p.digest(PIN),hashes=circuit.hashes([OUT/f"{k}.npz" for k in PANELS])))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
