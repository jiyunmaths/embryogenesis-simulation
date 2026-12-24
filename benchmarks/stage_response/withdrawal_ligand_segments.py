"""Exchange defined segments of two recorded post-withdrawal ligand signals."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from benchmarks.stage_response import withdrawal_ligand_swap as parent

p,cohort=parent.p,parent.cohort
STUDY="2026-11-25-withdrawal-ligand-segments"
OUT=parent.OUT.parent/"withdrawal-ligand-segments-v1"
PIN=p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW=p.ROOT/"archive/study-reviews"/STUDY
SPLITS=(24,48,72,96,120,168)
PRIMARY=48
HORIZONS=tuple(map(int,parent.H))
# Each schedule is identified by its early source, late source and switch time.
SCHEDULES=((0,0,0),(1,1,0))+tuple((a,1-a,h) for h in SPLITS for a in (0,1))
EARLY,LATE,CUT=np.array(SCHEDULES).T
T=np.arange(HORIZONS[-1]+1)
CLOCK=p.CLOCK


def register():
    parent.verify()
    native=parent.OUT/"run.json"
    assert json.loads(native.read_text())["pin"]==p.digest(parent.PIN)
    files=[Path(__file__),Path(__file__).with_name("withdrawal_ligand_segments_score.py"),
           Path(__file__).with_name("withdrawal_ligand_segments_audit.py"),
           p.ROOT/"docs/withdrawal_ligand_segments_protocol.md",parent.PIN,native,
           parent.REVIEW/"assessment.json",parent.REVIEW/"trajectory_audit.json"]
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),primary=PRIMARY,splits=SPLITS,
                          schedules=SCHEDULES,horizons=HORIZONS,hashes={str(f):p.digest(f) for f in files}))


def verify():
    parent.verify()
    for file,digest in json.loads(PIN.read_text())["hashes"].items():
        if p.digest(Path(file))!=digest:
            raise ValueError("Changed registered input: "+file)


def weights(hour,style,left):
    if style=="sharp":
        # Constant on each solver interval, including its final RK evaluation.
        return (CUT<=left).astype(float)
    u=np.clip((hour-CUT+2.)/4.,0.,1.)
    return u*u*(3.-2.*u)


def signal(interp,time,style,left):
    donor=interp(time)
    w=weights(time*CLOCK,style,left)
    if donor.min()<0:
        raise ValueError("Negative interpolated donor concentration")
    return donor[:,EARLY]+w*(donor[:,LATE]-donor[:,EARLY])


def replay(start,signals,style,method):
    n=len(start); n_arms=len(SCHEDULES)
    interp=CubicSpline(parent.GRID,signals,axis=0,extrapolate=False)
    if style=="sharp":
        seams=SPLITS
    else:
        seams=sorted({h+delta for h in SPLITS for delta in (-2,0,2)})
    boundaries=sorted({0,*seams,*HORIZONS})
    x=np.broadcast_to(start[:,:,None,:],(n,2,n_arms,4)).copy()
    bands=np.empty((len(T),n,2,n_arms),np.int8)
    # Short prefixes and matched control trajectories are used for the full-tissue audit.
    primary_idx=[SCHEDULES.index((0,1,PRIMARY)), SCHEDULES.index((1,0,PRIMARY))]
    primary_trace=np.empty((len(T),n,2,2,4))
    ends=[]; drift=[]; end_signal=[]; splice_state=[]
    for left,right in zip(boundaries[:-1],boundaries[1:],strict=True):
        def rhs(t,y):
            return parent.target_rhs(y,signal(interp,t,style,left)[:,None,:])
        y=parent.solve(x,rhs,method,parent.GRID[left:right+1])
        if not np.array_equal(y[0],x) or y[...,3].max()>1+1e-8:
            raise ValueError("Discontinuous or unphysical receiver state")
        labels=parent.nf.activity_bands(y[...,0],y[...,1],p.BOUNDS)
        if left and not np.array_equal(bands[left],labels[0]):
            raise ValueError("Marker state changed at splice restart")
        bands[left:right+1]=labels
        primary_trace[left:right+1]=np.take(y,primary_idx,axis=3)
        x=y[-1].copy()
        if right in SPLITS:
            splice_state.append(x.copy())
        if right in HORIZONS:
            ends.append(x.copy())
            end_signal.append(signal(interp,parent.GRID[right],style,left))
            drift.append(np.max(abs(rhs(parent.GRID[right],x)/p.BOUNDS),axis=-1))
    return dict(classes=bands,ends=np.stack(ends),drift=np.stack(drift),end_signal=np.stack(end_signal),
                primary_trace=primary_trace,splice_states=np.stack(splice_state))


def run_task(task):
    origin,clock,method,style=task
    for stem,hist,c,states,signals,ref,rate,raw in parent.chunks(origin,clock,method):
        start=states[...,:-1].reshape(len(c),2,p.CELLS,4)[np.arange(len(c)),:,c,:]
        result=replay(start,signals,style,method)
        p.save(OUT/f"{origin}_{style}_{stem}.npz",histories=hist,targets=c,start=start,
               donor_at_splits=signals[list(SPLITS)],native=ref,native_drift=rate,native_ends=raw,**result)
    print(*task,"complete",flush=True)


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Output directory belongs to a different registration")
    token.write_text(p.digest(PIN)+"\n")
    tasks=[(o,lv,m,"sharp") for lv in p.LEVELS for o in parent.PARENTS for m in cohort.METHODS]
    tasks.extend((o,"fine","DOP853","smooth") for o in parent.PARENTS)
    with ProcessPoolExecutor(max_workers=5) as pool:
        list(pool.map(run_task,tasks))
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),hashes={f.name:p.digest(f) for f in sorted(OUT.glob("*.npz"))}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
