"""Extend matched ligand clamps to 96 h and resolve the lower and upper maintenance limits."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from benchmarks.stage_response import ligand_maintenance_level as M

T, W, S, D = M.T, M.W, M.S, M.D
STUDY = "2026-11-24-ligand-maintenance-time"
OUT = W.H.OUTROOT / "ligand-maintenance-time-v1"
PIN = T.L.ROOT / "archive/study-launches" / STUDY / "registration.json"
REVIEW = T.L.ROOT / "archive/study-reviews" / STUDY
AGES = (24, 48, 96)
GRIDS = {"absolute":[6000,6200,6225,6250,*range(6400,10001,200)],
         "fraction":[0,450,460,500,600,700,800,900,1000]}
SPACING = {"absolute":25,"fraction":10}


def register():
    M.verify()
    runs=S.read(M.OUT/"runs.json")
    assert runs["pin"]==S.sha(M.PIN)
    files=[M.PIN,M.OUT/"runs.json",M.REVIEW/"assessment.json",Path(__file__),
           Path(__file__).with_name("ligand_maintenance_time_score.py"),
           T.L.ROOT/"docs/ligand_maintenance_time_protocol.md"]
    S.write(PIN,dict(utc=datetime.now(timezone.utc).isoformat(), ages=AGES, grids=GRIDS,
                     spacing=SPACING, inputs={str(p):S.sha(p) for p in files}))


def verify():
    M.verify()
    for p,digest in S.read(PIN)["inputs"].items():
        if S.sha(Path(p))!=digest:
            raise ValueError(f"Registered file changed: {p}")


@lru_cache(maxsize=1)
def parent_runs():
    return S.read(M.OUT/"runs.json")["cases"]


def control(lv,value):
    level=T.R.LEVELS[lv]
    if value==0:
        with np.load(T.OUT/f"hold{M.HOLD}_{level}.npz") as f:
            return f["states"]
    with np.load(T.OUT/f"held_{level}.npz") as f:
        idx=M.parent(lv)[0]+np.arange(97)[:,None]-f["hours"][0]
        return f["states"][idx,T.INDEX]


def flags(states):
    classes=D.P.classify(states)
    result=[]
    for hour in AGES:
        n,g=[(classes[:hour+1]==i).all(axis=0).sum(axis=-1)>=2 for i in (0,1)]
        result.append(np.stack([n,g,n&g],axis=-1))
    return np.stack(result)


def simulate(task):
    axis,value,lv=task
    key=M.name(*task)
    release,b,h,gains,_,high_path=M.parent(lv)
    ligand=M.concentration(axis,value,b,h)
    parent_path=M.OUT/f"{key}.npz"
    prior=None
    if key in parent_runs():
        assert S.sha(parent_path)==parent_runs()[key]["sha256"]
        with np.load(parent_path) as f:
            np.testing.assert_array_equal(f["ligand"],ligand)
            np.testing.assert_array_equal(f["release"],release)
            prior=f["states"]
            np.testing.assert_array_equal(prior[0],high_path[0])
    full_replay=(axis,value) in (("absolute",6250),("fraction",0),("fraction",1000))
    offset=23 if prior is not None and not full_replay else 0
    trace,residual=T.integrate(prior[offset] if offset else high_path[0],gains,
                               ligand if offset else h,ligand,release+offset,96-offset,lv)
    if offset:
        trace=np.concatenate((prior[:offset],trace))
    if prior is not None:
        np.testing.assert_array_equal(trace[:25],prior)
    if axis=="fraction" and value in (0,1000):
        np.testing.assert_array_equal(trace,control(lv,value))
    path=OUT/f"{key}.npz"
    tmp=path.with_suffix(".partial.npz")
    with tmp.open("xb") as f:
        np.savez_compressed(f,states=trace,ligand=ligand,release=release,relative_hours=np.arange(97),
                            histories=W.HISTORIES,cells=W.CELLS)
    tmp.rename(path)
    return key,dict(sha256=S.sha(path),balance=residual,prior=prior is not None,
                    restart_hour=offset, passing=flags(trace).tolist())


def refinement(records):
    extra={}
    for axis,grid in GRIDS.items():
        intervals=set()
        panel=np.array([[records[M.name(axis,v,lv)]["passing"] for v in grid] for lv in range(2)])
        for level in (*panel,panel.all(axis=0)):
            for age in (1,2):
                counts=level[:,age].sum(axis=1)
                n,g,both=counts.T
                peak=both==both.max()
                intervals.update(np.flatnonzero(peak[1:]!=peak[:-1]).tolist())
                for j,(a,b) in enumerate(zip(counts,counts[1:])):
                    if max(a[0],b[0])==48 and max(a[1],b[1])==48 and max(a[2],b[2])<48:
                        intervals.add(j)
                if (g==48).any():
                    intervals.add(int(np.flatnonzero(g==48)[0])-1)
                if (n==48).any():
                    intervals.add(int(np.flatnonzero(n==48)[-1]))
        extra[axis]=sorted({v for j in intervals if 0<=j<len(grid)-1
                            for v in range(grid[j]+SPACING[axis],grid[j+1],SPACING[axis])})
    return extra


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    if (OUT/"runs.json").exists():
        raise FileExistsError("This registered run has already completed.")
    records={}
    with ProcessPoolExecutor(8,mp_context=get_context("spawn")) as pool:
        def execute(grids):
            tasks=[(axis,v,lv) for axis,vs in grids.items() for v in vs for lv in range(2)]
            # Put the principal dose first so its archived-prefix audit runs immediately.
            tasks.sort(key=lambda t:0 if t[:2]==("absolute",6250) else 1)
            todo=[]
            for task in tasks:
                key=M.name(*task)
                cache=OUT/f"{key}.json"
                if cache.exists():
                    entry=S.read(cache)
                    assert entry["pin"]==S.sha(PIN) and entry["record"]["sha256"]==S.sha(OUT/f"{key}.npz")
                    records[key]=entry["record"]
                else:
                    todo.append(task)
            for i,(key,record) in enumerate(pool.map(simulate,todo),1):
                records[key]=record
                S.write(OUT/f"{key}.json",dict(pin=S.sha(PIN),record=record))
                if i%10==0 or i==len(todo):
                    print(f"Verified {i}/{len(todo)} trajectories in this pass",flush=True)
        execute(GRIDS)
        extra=refinement(records)
        print("Refinement doses:",{k:len(v) for k,v in extra.items()},flush=True)
        execute(extra)
    S.write(OUT/"runs.json",dict(pin=S.sha(PIN),refinement=extra,cases=records))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
