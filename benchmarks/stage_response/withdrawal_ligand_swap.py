"""Cross recipient checkpoints with archived post-withdrawal ligand signals."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

from benchmarks.stage_response import single_gata6_pulse as low
from benchmarks.stage_response import single_nanog_pulse as high
from benchmarks.stage_response.fresh_reverse_pulse_score import classify
from embryo import noise_formation as nf

cohort,p=low.cohort,low.p
STUDY="2026-11-25-withdrawal-ligand-swap"
OUT=cohort.OUT.parent/"withdrawal-ligand-swap-v1"
PIN=p.ROOT/"archive/study-launches"/STUDY/"registration.json"
REVIEW=p.ROOT/"archive/study-reviews"/STUDY
PARENTS={"NANOG":(high,"high48",0,48),"GATA6":(low,"low24",1,24)}
H=np.array(cohort.HORIZONS)
GRID=np.arange(H[-1]+1)/p.CLOCK
CONTEXT=("single","whole")


def register():
    low.verify()
    files=[Path(__file__),Path(__file__).with_name("withdrawal_ligand_swap_score.py"),
           p.ROOT/"docs/withdrawal_ligand_swap_protocol.md",cohort.PIN,cohort.OUT/"run.json"]
    for source,_,_,_ in PARENTS.values():
        run=source.OUT/"run.json"
        rec=json.loads(run.read_text())
        assert (rec.get("pin") or rec.get("registration"))==p.digest(source.PIN)
        files.extend((source.PIN,run,source.REVIEW/"assessment.json"))
    p.write_json(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),horizons=H.tolist(),
                          contexts=CONTEXT,hashes={str(f):p.digest(f) for f in files}))


def verify():
    low.verify()
    for file,expected in json.loads(PIN.read_text())["hashes"].items():
        if p.digest(Path(file))!=expected:
            raise ValueError("Changed registered input: "+file)
    for source,_,_,_ in PARENTS.values():
        for file,expected in json.loads((source.OUT/"run.json").read_text())["hashes"].items():
            if p.digest(source.OUT/file)!=expected:
                raise ValueError("Changed single-cell trajectory: "+file)
    native=json.loads((cohort.OUT/"run.json").read_text())
    for file,expected in native["hashes"].items():
        if "_native_" in file and p.digest(cohort.OUT/file)!=expected:
            raise ValueError("Changed whole-preparation trajectory: "+file)


def chunks(origin,clock,method):
    source,branch,tag,duration=PARENTS[origin]
    ids,initial,origins=cohort.source(clock)
    with np.load(high.control_path(clock,method,branch)) as w:
        assert np.array_equal(w["ids"],ids) and np.array_equal(w["origins"],origins)
        whole_x,whole_f=w["withdrawal"],w["ligand"]
        whole_classes,whole_drift,whole_ends=w["follow"],w["drift"],w["ends"]
        whole_pulse=w["pulse"]
    with np.load(high.control_path(clock,method,"sham")) as sh:
        assert np.array_equal(sh["ids"],ids)
        age=duration+H[-1]
        d=sh["drift"][np.flatnonzero(sh["ages"]==age).item()]
        stable_sham=(sh["classes"][:age+1]==tag).all(0)&(d<1e-6)
    seen=set()
    for path in sorted(source.OUT.glob(f"{clock}_{method}_*.npz")):
        with np.load(path) as z:
            ids_chunk=z["histories"]; k=np.searchsorted(ids,ids_chunk); c=z["targets"]; b=np.arange(len(c))
            assert np.array_equal(ids[k],ids_chunk) and np.array_equal(initial[k],z["initial"])
            assert (origins[k,c]==tag).all() and stable_sham[k,c].all()
            pulse=z["pulse"][:,b,c]
            assert np.array_equal(pulse,whole_pulse[:,k,c]) and (pulse[-5:]==1-tag).all()
            states=np.stack((z["withdrawal"],whole_x[k]),axis=1)
            signals=np.stack((z["ligand"],whole_f[:,k]),axis=2)
            assert np.array_equal(signals[0],states[:,:,-1]) and signals.shape==(len(GRID),len(c),2)
            classes=np.stack((z["follow"][:,b,c],whole_classes[:,k,c]),axis=2)
            drifts=np.stack((z["drift"][:,b,c],whole_drift[:,k,c]),axis=2)
            raw=np.stack((z["ends"][:,:,:-1].reshape(3,len(c),16,4)[:,b,c],
                          whole_ends[:,:,:-1].reshape(3,len(ids),16,4)[:,k,c]),axis=2)
            assert np.array_equal(classes[0],cohort.labels(states)[b,:,c])
            pairs=set(zip(ids_chunk.tolist(),c.tolist()))
            assert len(pairs)==len(c) and not seen.intersection(pairs)
            seen.update(pairs)
            yield path.stem,ids_chunk,c,states,signals,classes,drifts,raw
    expected={(int(ids[i]),int(j)) for i,j in zip(*np.nonzero(origins==tag),strict=True)}
    assert seen==expected


def solve(initial,rhs,method,times):
    def flat(t,y):
        return rhs(t,y.reshape(initial.shape)).ravel()
    sol=solve_ivp(flat,(times[0],times[-1]),initial.ravel(),method=method,
                  t_eval=times,rtol=2e-9,atol=1e-11,max_step=.35)
    if not sol.success or not np.array_equal(sol.t,times):
        raise ValueError(sol.message)
    y=sol.y.T.reshape(len(times),*initial.shape)
    if not np.isfinite(y).all() or y.min() < -1e-8:
        raise ValueError("Invalid replay state")
    return y


def target_rhs(x,f):
    g,n,r,e=np.moveaxis(x,-1,0)
    pg,dg,pn,dn,pr,dr,de=nf.cell_terms(p.P,g,n,r,e,f)
    return np.stack((pg-dg,pn-dn,pr-dr,de),axis=-1)


def recorded(states,signals,targets,method):
    # Within each copy, only the focal receptor takes its donor's prescribed input.
    nt=len(targets); row=np.arange(nt)
    interp=CubicSpline(GRID,signals,axis=0,extrapolate=False)
    if min(signals.min(),interp((GRID[:-1]+GRID[1:])/2).min())<0:
        raise ValueError("Invalid ligand interpolant")
    start=np.broadcast_to(states[:,:,None,:],(nt,2,2,65)).copy()
    idx=np.broadcast_to(targets[:,None,None],(nt,2,2)).ravel()
    batch=np.arange(len(idx))
    def rhs(t,y):
        flat=y.reshape(-1,65)
        cue=np.broadcast_to(flat[:,-1,None],(len(flat),p.CELLS)).copy()
        donor=interp(t)
        if donor.min()<0:
            raise ValueError("Negative perceived ligand")
        cue[batch,idx]=np.broadcast_to(donor[:,None,:],(nt,2,2)).ravel()
        return p.rhs(flat,(1.,1.),cue).reshape(y.shape)
    samples=[]; ends=[]; drifts=[]
    for a,b in zip((0,*H[:-1]),H,strict=True):
        y=solve(start,rhs,method,GRID[a:b+1])
        assert np.array_equal(y[0],start)
        cells=y[...,:-1].reshape(len(y),nt,2,2,16,4)
        if cells[...,3].max()>1+1e-8:
            raise ValueError("Unphysical ERK during replay")
        focal=cells[:,row,:,:,targets,:].swapaxes(0,1).copy()
        samples.append(focal[1:] if a else focal)
        start=y[-1].copy()
        ends.append(start)
        dx=rhs(GRID[b],start)[...,:-1].reshape(nt,2,2,16,4)[row,:,:,targets,:]
        drifts.append(np.max(abs(dx/p.BOUNDS),axis=-1))
        del y,cells
    return np.concatenate(samples),np.stack(drifts),np.stack(ends)


def continuous(states,targets,signals):
    # Two live donor tissues, each driving independent focal receivers from both pulse contexts.
    n=len(targets); row=np.arange(n)
    source_x=states[...,:-1].reshape(n,2,16,4)[row,:,targets,:]
    start=np.concatenate((states,np.broadcast_to(source_x[:,None,:,:],(n,2,2,4)).reshape(n,2,8)),axis=-1)
    def rhs(t,y):
        donor=y[...,:65]
        dx=p.rhs(donor.reshape(-1,65),(1.,1.),None).reshape(n,2,65)
        rx=target_rhs(y[...,65:].reshape(n,2,2,4),donor[...,-1,None])
        return np.concatenate((dx,rx.reshape(n,2,8)),axis=-1)
    samples=[]; drifts=[]; donor_ends=[]; max_f_error=0.
    for a,b in zip((0,*H[:-1]),H,strict=True):
        y=solve(start,rhs,"DOP853",GRID[a:b+1])
        max_f_error=max(max_f_error,float(np.max(abs(y[...,64]-signals[a:b+1]))))
        donor_ends.append(y[-1,...,:64].reshape(n,2,16,4)[row,:,targets,:].copy())
        x=y[...,65:].reshape(len(y),n,2,2,4).swapaxes(2,3)
        samples.append((x[1:] if a else x).copy())
        start=y[-1].copy()
        dx=rhs(GRID[b],start)[...,65:].reshape(n,2,2,4).swapaxes(1,2)
        drifts.append(np.max(abs(dx/p.BOUNDS),axis=-1))
    return np.concatenate(samples),np.stack(drifts),max_f_error,np.stack(donor_ends)


def run_task(task):
    origin,clock,method=task
    for stem,ids,c,state,signal,labels,drift,raw in chunks(*task):
        trace,rate,ends=recorded(state,signal,c,method)
        case=dict(histories=ids,targets=c,trace=trace,drift=rate,endpoints=ends,
                  reference_classes=labels,reference_drift=drift,reference_endpoints=raw,
                  withdrawal_target=state[...,:-1].reshape(len(c),2,16,4)[np.arange(len(c)),:,c,:])
        if method=="DOP853":
            alt,alt_rate,error,donor=continuous(state,c,signal)
            case.update(continuous_trace=alt,continuous_drift=alt_rate,
                        regenerated_ligand_error=error,regenerated_target_endpoints=donor)
        p.save(OUT/f"{origin}_{stem}.npz",**case)
    print(origin,clock,method,"completed",flush=True)


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=True)
    token=OUT/"registration.sha256"
    if token.exists() and token.read_text().strip()!=p.digest(PIN):
        raise ValueError("Output belongs to another registration")
    token.write_text(p.digest(PIN)+"\n")
    tasks=[(origin,clock,method) for clock in p.LEVELS for origin in PARENTS for method in cohort.METHODS]
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(run_task,tasks))
    p.write_json(OUT/"run.json",dict(pin=p.digest(PIN),hashes={f.name:p.digest(f) for f in sorted(OUT.glob("*.npz"))}))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
