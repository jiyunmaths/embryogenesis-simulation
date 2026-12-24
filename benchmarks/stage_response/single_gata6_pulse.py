"""A reciprocal low-perception pulse delivered to a single GATA6-origin cell."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import single_nanog_pulse as paired

cohort, p = paired.cohort, paired.p
STUDY = "2026-11-25-single-gata6-pulse"
OUT = cohort.OUT.parent/"single-gata6-pulse-v1"
PIN = p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW = p.ROOT/"archive/study-reviews"/STUDY
HOURS = 24
COUNTS = {"fine":142, "coarse":141}


def register():
    paired.verify()
    manifest_path = cohort.OUT/"run.json"
    manifest = json.loads(manifest_path.read_text())
    assert manifest["pin"] == p.digest(cohort.PIN)
    paths = [Path(__file__), Path(__file__).with_name("single_gata6_pulse_score.py"),
             p.ROOT/"docs/single_gata6_pulse_protocol.md", cohort.PIN,manifest_path,
             paired.PIN,paired.REVIEW/"preparations.csv",paired.REVIEW/"assessment.json"]
    for clock in p.LEVELS:
        for method in cohort.METHODS:
            for branch in ("sham","low24"):
                path=paired.control_path(clock,method,branch)
                assert p.digest(path)==manifest["hashes"][path.name]
                paths.append(path)
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),hours=HOURS,dose=0.,
                          horizons=cohort.HORIZONS,hashes={str(path):p.digest(path) for path in paths}))


def verify():
    paired.verify()
    for file,digest in json.loads(PIN.read_text())["hashes"].items():
        if p.digest(Path(file))!=digest:
            raise ValueError("Changed registered input: "+file)


def inhibited_rates(state,mask):
    return p.rhs(state,(1.,1.),np.where(mask,0.,state[:,-1,None]))


def expose(start,mask,method):
    def rates(t,y):
        return inhibited_rates(y.reshape(start.shape),mask).ravel()
    t=np.arange(HOURS+1)/p.CLOCK
    sol=solve_ivp(rates,(0.,t[-1]),start.ravel(),method=method,t_eval=t,
                  rtol=2e-9,atol=1e-11,max_step=.4)
    if not sol.success or len(sol.t)!=len(t):
        raise ValueError(sol.message)
    x=sol.y.T.reshape(len(t),*start.shape)
    cells,_=p.unpack(x.reshape(-1,start.shape[-1]))
    if not np.isfinite(x).all() or x.min() < -1e-8 or cells[...,3].max()>1+1e-8:
        raise ValueError("Out-of-range pulse trajectory")
    return x


def controls(start,clock,method):
    mask=np.zeros((len(start),p.CELLS),bool)
    checks={}
    for branch,exposed in (("sham",mask),("low",~mask)):
        trace=expose(start,exposed,method)
        with np.load(p.OUT/f"intact_{clock}_native_{branch}.npz") as ref:
            error,mismatch=cohort.anchor(trace,ref["pulse"])
        if error>=1e-5 or mismatch:
            raise ValueError(f"Reference pulse mismatch: {branch}, {error}, {mismatch}")
        checks[branch]=float(error)
    return trace[:,:,:-1].reshape(len(trace),len(start),p.CELLS,4),checks


def run_clock(task):
    clock,method=task
    ids,checkpoint,origins=cohort.source(clock)
    histories,targets=np.nonzero(origins==1)
    assert len(targets)==COUNTS[clock] and len(np.unique(histories))==40
    whole,checks=controls(checkpoint,clock,method)
    checks["max_target_error"]=0.
    for offset in range(0,len(targets),paired.CHUNK):
        group=histories[offset:offset+paired.CHUNK]
        cells=targets[offset:offset+paired.CHUNK]
        row=np.arange(len(group))
        selected=np.arange(p.CELLS)==cells[:,None]
        start=checkpoint[group]
        delta,df=p.unpack(inhibited_rates(start,selected)-p.rhs(start,(1.,1.),None))
        assert (selected.sum(1)==1).all() and np.all(df==0) and np.all(delta[~selected]==0)
        assert np.all(delta[selected][:,:3]==0) and np.all(delta[selected][:,3]<0)
        pulse=expose(start,selected,method)
        assert np.array_equal(pulse[0],start)
        focal=pulse[:,:,:-1].reshape(len(pulse),len(group),p.CELLS,4)[:,row,cells]
        error=float(np.max(abs(focal-whole[:,group,cells])/p.BOUNDS))
        if error>=1e-5:
            raise ValueError(f"Direct input to the target differs from reference: {error}")
        checks["max_target_error"]=max(checks["max_target_error"],error)
        state=pulse[-1]
        labels=[]; pools=[]; gn=[]; ends=[]; drifts=[]
        for prev,h in zip((0,*cohort.HORIZONS[:-1]),cohort.HORIZONS,strict=True):
            path,drift=p.integrate(state,(1.,1.),None,np.arange(h-prev+1)/p.CLOCK,method)
            assert np.array_equal(path[0],state)
            state=path[-1].copy()
            ends.append(state)
            drifts.append(drift)
            samples=path[1:] if prev else path
            labels.append(cohort.labels(samples))
            pools.append(samples[:,:,-1].copy())
            gn.append(samples[:,:,:-1].reshape(len(samples),len(group),p.CELLS,4)[:,row,cells,:2].copy())
        p.save(OUT/f"{clock}_{method}_{offset:03d}.npz", histories=ids[group],targets=cells,
               initial=start,pulse=cohort.labels(pulse),pulse_focal=focal,pulse_ligand=pulse[:,:,-1],
               withdrawal=pulse[-1], follow=np.concatenate(labels),focal_GN=np.concatenate(gn),
               ligand=np.concatenate(pools),ends=np.stack(ends),drift=np.stack(drifts),horizons=cohort.HORIZONS)
    print(clock,method,len(targets),"targets finished",flush=True)
    return f"{clock}_{method}",checks


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Conflicting registration in output folder")
    token.write_text(p.digest(PIN)+"\n")
    with ProcessPoolExecutor(max_workers=4) as pool:
        checks=dict(pool.map(run_clock,[(clock,method) for clock in p.LEVELS for method in cohort.METHODS]))
    p.write_json(OUT/"run.json",dict(registration=p.digest(PIN),checks=checks,
                            hashes={f.name:p.digest(f) for f in sorted(OUT.glob("*.npz"))}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
