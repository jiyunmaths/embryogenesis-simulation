"""Step shared ligand at hour 48 of the 0.07075 maintenance trajectory."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from benchmarks.stage_response import ligand_maintenance_time as A

M,T,D,S,W=A.M,A.T,A.D,A.S,A.W
STUDY="2026-11-25-two-stage-ligand"
OUT=W.H.OUTROOT/"two-stage-ligand-v1"
PIN=T.L.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW=T.L.ROOT/"archive/study-reviews"/STUDY
SCALE=100000
FIRST=7075
SWITCH=48
GRID=sorted({0,3000,4500,5500,6000,6250,*range(6400,12001,200),7050,FIRST,8475,10500,13000,14000,16000,20000})


@lru_cache(maxsize=1)
def reference_records():
    main=S.read(A.OUT/"runs.json")["cases"]
    upper=S.read(A.OUT/"upper_extension_runs.json")["cases"]
    return {**main,**upper}


def archived(value,lv):
    key=M.name("absolute",value,lv)
    path=A.OUT/f"{key}.npz"
    if S.sha(path)!=reference_records()[key]["sha256"]:
        raise ValueError(f"Changed archived trajectory: {path}")
    return path


def register():
    A.verify()
    assert S.read(A.OUT/"runs.json")["pin"]==S.sha(A.PIN)
    assert S.read(A.OUT/"upper_extension_runs.json")["pin"]==S.sha(A.PIN.with_name("upper_extension.json"))
    files=[A.PIN,A.OUT/"runs.json",A.OUT/"upper_extension_runs.json",A.REVIEW/"assessment.json",
           A.REVIEW/"upper_extension_assessment.json",Path(__file__),
           Path(__file__).with_name("two_stage_ligand_score.py"),T.L.ROOT/"docs/two_stage_ligand_protocol.md",
           *(archived(FIRST,lv) for lv in range(2))]
    S.write(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),first=FIRST,scale=SCALE,grid=GRID,
                     switch=SWITCH,inputs={str(p):S.sha(p) for p in files}))


def verify():
    A.verify()
    for p,digest in S.read(PIN)["inputs"].items():
        if S.sha(Path(p))!=digest:
            raise ValueError(f"Registered input changed: {p}")


def key(value,lv):
    return f"second_{value:05d}_{T.R.LEVELS[lv]}"


@lru_cache(maxsize=2)
def parent(lv):
    with np.load(archived(FIRST,lv)) as f:
        trace=f["states"]
        ligand=f["ligand"]
        release=f["release"]
        for name,reference in (("histories",W.HISTORIES),("cells",W.CELLS),("relative_hours",np.arange(97))):
            np.testing.assert_array_equal(f[name],reference)
    np.testing.assert_array_equal(ligand,np.full(48,FIRST/SCALE))
    np.testing.assert_array_equal(release,M.parent(lv)[0])
    first=D.P.classify(trace[:SWITCH+1])
    eligible=np.stack([(first==i).all(axis=0) for i in (0,1)],axis=-1)
    assert (eligible.sum(axis=1)>=2).all()
    return trace,release,ligand,eligible


def simulate(task):
    value,lv=task
    ref,release,old,eligible=parent(lv)
    clamp=np.full_like(old,value/SCALE)
    states,balance=T.integrate(ref[SWITCH],M.parent(lv)[3],old,clamp,release+SWITCH,96-SWITCH,lv)
    np.testing.assert_array_equal(states[0],ref[SWITCH])
    if value==FIRST:
        np.testing.assert_array_equal(states,ref[SWITCH:])
    classes=D.P.classify(states)
    keep=eligible & np.stack([(classes==i).all(axis=0) for i in (0,1)],axis=-1)
    ok=keep.sum(axis=1)>=2
    path=OUT/f"{key(value,lv)}.npz"
    tmp=path.with_suffix(".partial.npz")
    with tmp.open("xb") as f:
        np.savez_compressed(f,states=states,first_ligand=old,second_ligand=clamp,
                            hours=np.arange(SWITCH,97),release=release,histories=W.HISTORIES,cells=W.CELLS)
    tmp.rename(path)
    return key(value,lv),dict(sha256=S.sha(path),balance=balance,passed=ok.tolist())


def joint_panel(records,grid):
    panel=np.array([[records[key(v,lv)]["passed"] for v in grid] for lv in range(2)])
    return [*panel,panel.all(axis=0)]


def refinement(records):
    intervals=set()
    grid=np.array(GRID)
    for flags in joint_panel(records,GRID):
        counts=flags.sum(axis=1)
        both=flags.all(axis=-1).sum(axis=1)
        for indices in (np.arange(len(grid)),np.flatnonzero(grid<FIRST)):
            best=both[indices]==both[indices].max()
            intervals.update(indices[np.flatnonzero(best[1:]!=best[:-1])].tolist())
            if indices[-1]+1<len(grid) and best[-1]:
                intervals.add(int(indices[-1]))
        n,g=counts.T
        if (g==48).any():
            intervals.add(int(np.flatnonzero(g==48)[0])-1)
        if (n==48).any():
            intervals.add(int(np.flatnonzero(n==48)[-1]))
        opposite=(np.maximum(n[:-1],n[1:])==48)&(np.maximum(g[:-1],g[1:])==48)&(np.maximum(both[:-1],both[1:])<48)
        intervals.update(np.flatnonzero(opposite).tolist())
    new=set()
    for i in intervals:
        if 0<=i<len(grid)-1:
            lo,hi=GRID[i:i+2]
            segments=min(10,(hi-lo)//25)
            values=25*np.rint(np.linspace(lo,hi,segments+1)/25).astype(int)
            new.update(values.tolist())
    return sorted(new-set(GRID))


def constant_control(value,lv):
    name=M.name("absolute",value,lv)
    if name in reference_records():
        path=archived(value,lv)
        return dict(path=str(path),sha256=S.sha(path),archived=True)
    release,_,high,gains,_,high_path=M.parent(lv)
    clamp=np.full_like(high,value/SCALE)
    states,balance=T.integrate(high_path[0],gains,high,clamp,release,96,lv)
    path=OUT/f"matched_{name}.npz"
    with path.open("xb") as f:
        np.savez_compressed(f,states=states,ligand=clamp,relative_hours=np.arange(97),
                            release=release,histories=W.HISTORIES,cells=W.CELLS)
    return dict(path=str(path),sha256=S.sha(path),archived=False,balance=balance)


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=False)
    records={}
    with ProcessPoolExecutor(8,mp_context=get_context("spawn")) as pool:
        def execute(values):
            tasks=[(v,lv) for v in sorted(values,key=lambda v:v!=FIRST) for lv in range(2)]
            for i,(name,r) in enumerate(pool.map(simulate,tasks),1):
                records[name]=r
                if i%16==0 or i==len(tasks):
                    print(f"Verified {i}/{len(tasks)} paths in this pass",flush=True)
        execute(GRID)
        extra=refinement(records)
        S.write(OUT/"refinement.json",dict(extra=extra))
        execute(extra)
        grid=sorted(set(GRID)|set(extra))
        n=joint_panel(records,grid)[-1].all(axis=-1).sum(axis=-1)
        chosen=grid[n.argmax()]
        controls=list(pool.map(constant_control,[chosen]*2,range(2)))
    S.write(OUT/"runs.json",dict(cases=records,extra=extra,chosen=chosen,controls=controls,pin=S.sha(PIN)))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
