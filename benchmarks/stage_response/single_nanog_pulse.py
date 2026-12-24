"""Pulse one receptor input at a time in copies of the intact fresh preparations."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import fresh_reverse_pulse as cohort

p = cohort.parent
STUDY = "2026-11-25-single-nanog-pulse"
OUT = cohort.OUT.parent/"single-nanog-pulse-v1"
PIN = p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW = p.ROOT/"archive/study-reviews"/STUDY
EXPOSURE = 48
DOSE = .2
CHUNK = 40


def control_path(clock,method,branch):
    return cohort.OUT/f"{clock}_{method}_native_{branch}.npz"


def register():
    cohort.verify()
    manifest_path = cohort.OUT/"run.json"
    manifest = json.loads(manifest_path.read_text())
    assert manifest["pin"]==p.digest(cohort.PIN)
    paths = [Path(__file__),Path(__file__).with_name("single_nanog_pulse_score.py"),
             p.ROOT/"docs/single_nanog_pulse_protocol.md",cohort.PIN,manifest_path,
             cohort.REVIEW/"assessment.json"]
    for clock in p.LEVELS:
        for method in cohort.METHODS:
            for branch in ("high48","sham"):
                path = control_path(clock,method,branch)
                assert p.digest(path)==manifest["hashes"][path.name]
                paths.append(path)
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),
                 exposure_hours=EXPOSURE,dose=DOSE,horizons=cohort.HORIZONS,
                 hashes={str(path):p.digest(path) for path in paths}))


def verify():
    cohort.verify()
    for path,expected in json.loads(PIN.read_text())["hashes"].items():
        if p.digest(Path(path))!=expected:
            raise ValueError("Input differs from registration: "+path)


def masked_rates(y,mask):
    return p.rhs(y,(1.,1.),np.where(mask,DOSE,y[:,-1,None]))


def pulse(start,mask,method):
    def rhs(t,flat):
        return masked_rates(flat.reshape(start.shape),mask).ravel()
    times = np.arange(EXPOSURE+1)/p.CLOCK
    sol = solve_ivp(rhs,(0,times[-1]),start.ravel(),method=method,t_eval=times,
                    rtol=2e-9,atol=1e-11,max_step=.4)
    if not sol.success or sol.t.shape!=times.shape:
        raise ValueError(sol.message)
    y = sol.y.T.reshape(-1,*start.shape)
    cells,_ = p.unpack(y.reshape(-1,start.shape[-1]))
    if not np.isfinite(y).all() or y.min() < -1e-8 or np.max(cells[...,3])>1+1e-8:
        raise ValueError("Invalid pulse trajectory")
    return y


def check_routing(start,method,clock):
    mask=np.zeros((len(start),p.CELLS),bool)
    sham=pulse(start,mask,method)
    with np.load(p.OUT/f"intact_{clock}_native_sham.npz") as old:
        reference=np.concatenate((old["pulse"],old["follow"][1:25]))
        sham_error,sham_mismatch=cohort.anchor(sham,reference)
    whole=pulse(start,~mask,method)
    with np.load(control_path(clock,method,"high48")) as old:
        mismatches=int(np.count_nonzero(cohort.labels(whole)!=old["pulse"]))
        endpoint=float(np.max(np.abs(whole[-1]-old["withdrawal"])/cohort.SCALE))
        ligand_error=float(np.max(np.abs(whole[:,:,-1]-old["pulse_ligand"])))
    if max(sham_error,endpoint,ligand_error)>=1e-5 or sham_mismatch or mismatches:
        raise ValueError("Failure to reproduce archived controls")
    return whole,dict(sham_error=sham_error,whole_endpoint_error=endpoint,whole_ligand_error=ligand_error,
                      sham_strict_mismatches=sham_mismatch,whole_class_mismatches=mismatches)


def run_clock(task):
    clock,method=task
    ids,initial,origins=cohort.source(clock)
    preps,targets=np.nonzero(origins==0)
    assert len(preps)==235 and len(np.unique(preps))==40
    whole,checks=check_routing(initial,method,clock)
    whole_cells=whole[:,:,:-1].reshape(EXPOSURE+1,len(ids),p.CELLS,4)
    max_target_error=0.
    for i in range(0,len(targets),CHUNK):
        ix=preps[i:i+CHUNK]
        cells=targets[i:i+CHUNK]
        row=np.arange(len(ix))
        mask=np.arange(p.CELLS)[None,:]==cells[:,None]
        start=initial[ix]
        assert (mask.sum(1)==1).all()
        # The pulse changes only the selected ERK rate at the identical starting state.
        native = p.rhs(start,(1.,1.),None)
        delta,df = p.unpack(masked_rates(start,mask)-native)
        assert np.all(df==0) and np.all(delta[~mask]==0) and np.all(delta[mask][:,:3]==0) and np.all(delta[mask][:,3]>0)
        exposure=pulse(start,mask,method)
        assert np.array_equal(exposure[0],start)
        focal=exposure[:,:,:-1].reshape(EXPOSURE+1,len(ix),p.CELLS,4)[:,row,cells]
        target_error=float(np.max(abs(focal-whole_cells[:,ix,cells])/p.BOUNDS))
        max_target_error=max(max_target_error,target_error)
        if target_error>=1e-5:
            raise ValueError("Target failed the whole-pulse equivalence check")
        y=exposure[-1]
        state_ends,drifts,marker_windows,pools,trace=[],[],[],[],[]
        for prev,end in zip((0,*cohort.HORIZONS[:-1]),cohort.HORIZONS,strict=True):
            # The override has been removed for every cell in every copy.
            timecourse,drift=p.integrate(y,(1.,1.),None,np.arange(end-prev+1)/p.CLOCK,method)
            assert np.array_equal(timecourse[0],y)
            y=timecourse[-1].copy()
            window=timecourse if not prev else timecourse[1:]
            state_ends.append(y)
            drifts.append(drift)
            marker_windows.append(cohort.labels(window))
            pools.append(window[:,:,-1].copy())
            trace.append(window[:,:,:-1].reshape(len(window),len(ix),p.CELLS,4)[:,row,cells,:2].copy())
            del timecourse,window
        name=f"{clock}_{method}_{i:03d}"
        p.save(OUT/f"{name}.npz",histories=ids[ix],targets=cells,pulse=cohort.labels(exposure),
               initial=start,withdrawal=exposure[-1],pulse_ligand=exposure[:,:,-1],pulse_focal=focal,
               follow=np.concatenate(marker_windows),ligand=np.concatenate(pools),focal_GN=np.concatenate(trace),
               ends=np.stack(state_ends),drift=np.stack(drifts),horizons=cohort.HORIZONS)
    checks["max_target_error"]=max_target_error
    print(clock,method,len(targets),"challenges complete",flush=True)
    return f"{clock}_{method}",checks


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Conflicting registration in output folder")
    token.write_text(p.digest(PIN)+"\n")
    with ProcessPoolExecutor(max_workers=4) as workers:
        checks=dict(workers.map(run_clock,[(c,m) for c in p.LEVELS for m in cohort.METHODS]))
    p.write_json(OUT/"run.json",dict(pin=p.digest(PIN),routing=checks,
                            hashes={f.name:p.digest(f) for f in sorted(OUT.glob("*.npz"))}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
