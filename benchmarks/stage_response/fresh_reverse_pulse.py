"""Rechallenge the intact fresh chemical preparations at fixed dose with longer pulses."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import fresh_feedback_pulse as parent
from embryo.noise_formation import activity_bands

STUDY = "2026-11-25-fresh-reverse-pulse"
OUT = parent.OUT.parent/"fresh-reverse-pulse-v1"
PIN = parent.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW = parent.ROOT/"archive/study-reviews"/STUDY
HORIZONS = (480,960,1440)
DURATIONS = (24,48,72)
METHODS = ("DOP853","RK45")
ENVS = {"native":None,"common":.09375}
SCALE = np.r_[np.tile(parent.BOUNDS,parent.CELLS),1.]


def register():
    parent.verify()
    files = [Path(__file__), Path(__file__).with_name("fresh_reverse_pulse_score.py"),
             parent.ROOT/"docs/fresh_reverse_pulse_protocol.md",parent.PIN,
             parent.REVIEW/"assessment.json",parent.REVIEW/"pulse_cells.csv",parent.OUT/"run.json"]
    manifest = json.loads((parent.OUT/"run.json").read_text())
    assert manifest["pin"]==parent.digest(parent.PIN)
    parent.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),primary_duration=48,
                               horizons=HORIZONS,source={str(f):parent.digest(f) for f in files}))


def verify():
    parent.verify()
    for p,digest in json.loads(PIN.read_text())["source"].items():
        if parent.digest(Path(p))!=digest:
            raise ValueError("Changed registered input: "+p)
    manifest = json.loads((parent.OUT/"run.json").read_text())
    for p,digest in manifest["files"].items():
        if (p.startswith("formation_") or p.startswith("intact_")) and parent.digest(parent.OUT/p)!=digest:
            raise ValueError("Parent checksum mismatch: "+p)


def labels(y):
    cell = y[...,:-1].reshape(*y.shape[:-1],parent.CELLS,4)
    return activity_bands(cell[...,0],cell[...,1],parent.BOUNDS)


def source(clock):
    index = parent.LEVELS.index(clock)
    with np.load(parent.OUT/f"intact_{clock}_native_high.npz") as z:
        ids = z["ids"]
        start = z["pulse"][0]
    origins = []
    for k,h in enumerate(ids):
        with np.load(parent.OUT/f"formation_{h:02d}.npz") as z:
            tail = z["states"][-11:,0,index]
            tag = activity_bands(tail[...,0],tail[...,1],parent.BOUNDS)
            origins.append(np.where((tag==tag[0]).all(0) & (tag[0]<2),tag[0],-1))
            assert np.array_equal(np.r_[tail[-1].ravel(),z["ligand"][-1,0,index]],start[k])
    origins = np.stack(origins)
    assert len(ids)==40 and all(((origins==o).sum(1)>=2).all() for o in (0,1))
    return ids,start,origins


def piece(start,cue,hours,method):
    return parent.integrate(start,(1.,1.),cue,np.arange(hours+1)/parent.CLOCK,method)[0]


def anchor(replay,reference):
    if replay.shape!=reference.shape:
        raise ValueError("Parent replay and reference have different dimensions")
    err = float(np.max(np.abs(replay-reference)/SCALE))
    disagreements = int(np.sum((labels(replay)[...,None]==[0,1])!=(labels(reference)[...,None]==[0,1])))
    return err,disagreements


def drifts(states,cue):
    result = []
    for state in states:
        dx,_ = parent.unpack(parent.rhs(state,(1.,1.),cue))
        result.append(np.max(abs(dx/parent.BOUNDS),axis=-1))
    return np.stack(result)


def run_task(task):
    clock,method,env = task
    ids,start,origins = source(clock)
    restore = ENVS[env]
    audit = {}
    # One uninterrupted sham at all ages, and one shared high-pulse trajectory for all durations.
    sham = piece(start,restore,max(DURATIONS)+max(HORIZONS),method)
    ages = np.array(sorted({d+h for d in DURATIONS for h in HORIZONS}))
    head = f"{clock}_{method}_{env}"
    parent.save(OUT/f"{head}_sham.npz",ids=ids,origins=origins,classes=labels(sham),ligand=sham[:,:,-1],
                ages=ages,end=sham[ages],drift=drifts(sham[ages],restore))
    with np.load(parent.OUT/f"intact_{clock}_{env}_sham.npz") as ref:
        assert np.array_equal(ref["ids"],ids)
        audit["sham_pulse"] = anchor(sham[:25],ref["pulse"])
        audit["sham_follow"] = anchor(sham[24:505],ref["follow"])
    del sham
    for branch,cue,durations in (("high",.2,DURATIONS),("low",0.,(24,))):
        exposed = piece(start,cue,max(durations),method)
        with np.load(parent.OUT/f"intact_{clock}_{env}_{branch}.npz") as ref:
            audit[branch+"_pulse"] = anchor(exposed[:25],ref["pulse"])
        for d in durations:
            # Score every branch at the same withdrawal ages.
            follow = piece(exposed[d],restore,max(HORIZONS),method)
            ends = follow[list(HORIZONS)]
            parent.save(OUT/f"{head}_{branch}{d}.npz",ids=ids,origins=origins,
                        pulse=labels(exposed[:d+1]),pulse_ligand=exposed[:d+1,:,-1],
                        withdrawal=exposed[d],follow=labels(follow),ligand=follow[:,:,-1],
                        ends=ends,drift=drifts(ends,restore),horizons=HORIZONS)
            if d==24:
                with np.load(parent.OUT/f"intact_{clock}_{env}_{branch}.npz") as ref:
                    audit[branch+"_follow"] = anchor(follow[:481],ref["follow"])
    print(head,"completed",flush=True)
    return head,audit


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token = OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=parent.digest(PIN):
        raise ValueError("Output folder belongs to another registration")
    token.write_text(parent.digest(PIN)+"\n")
    tasks = [(lv,m,e) for lv in parent.LEVELS for m in METHODS for e in ENVS]
    with ProcessPoolExecutor(max_workers=4) as pool:
        audits = dict(pool.map(run_task,tasks))
    parent.write_json(OUT/"run.json",dict(pin=parent.digest(PIN),anchors=audits,
                                          hashes={f.name:parent.digest(f) for f in sorted(OUT.glob("*.npz"))}))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    args = parser.parse_args()
    {"register":register,"run":run}[args.action]()
