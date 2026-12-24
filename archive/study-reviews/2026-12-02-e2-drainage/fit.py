"""Bounded path comparison, measured net rates and frozen within-embryo predictions."""
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import json
import math
import sys

import numpy as np
from numba import njit
from scipy.integrate import odeint, solve_ivp
from scipy.optimize import least_squares

from study import HERE, OUT, PREVIOUS, TRACK, LOCK, digest, lock, write

sys.path.insert(0,str(PREVIOUS))
import hydraulics as earlier

CLOCK=240/36
TIMES=np.array([0.,2.5,5.,30.,60.])
NAMES=("path_only","direct_pump","direct_pump_tension","direct_taper_pump_tension","outlet","outlet_taper")
RECORD=json.loads((PREVIOUS/"hydraulics.json").read_text())
MEASUREMENTS,DISTANCE=earlier.observations()
assert MEASUREMENTS==RECORD["measurements"]
OBS=np.array(MEASUREMENTS["1.8"])
VLO,VHI=np.min(list(MEASUREMENTS.values()),axis=0),np.max(list(MEASUREMENTS.values()),axis=0)
G0=earlier.conductances(CLOCK,RECORD["width_length_ratio"])["image_50nm"]

def rates(v):
    return np.diff(v,axis=0)/np.diff(TIMES)[:,None]

RLO,RHI=np.min([rates(v) for v in MEASUREMENTS.values()],axis=0),np.max([rates(v) for v in MEASUREMENTS.values()],axis=0)
FLAT=np.r_[OBS[0],np.zeros(4)]

@njit
def laws(v,gamma):
    u=max(v/(4*math.pi/3),1.e-4)
    r=np.cbrt(u)
    u0=u-.01
    return gamma*u0/(r*(u+.1)), .015*4*math.pi*r*r*u0*u0/(u0*u0+.0001)

@njit
def fluxes(a,b,arm,scale,pump,soft,clock):
    pa,sa=laws(a,2.)
    pb,sb=laws(b,2.*soft)
    # G is specified at the 6.67 minute reference clock; physical flow is unchanged at a new clock.
    taper=max(a,0.)/OBS[0,0] if arm in (3,5) else 1.
    conduct=G0*(1. if arm>=4 else scale*taper)
    transfer=conduct*(pa-pb)/CLOCK
    loss=G0*(scale-1.)*taper*pa/CLOCK if arm>=4 else 0.
    return sa/clock,pump*sb/clock,transfer,loss

@njit
def fitting_rhs(v,t,arm,scale,pump,soft,clock):
    sa,sb,q,loss=fluxes(v[0],v[1],arm,scale,pump,soft,clock)
    return np.array([sa-q-loss,sb+q])

def sampled(arm,params):
    return odeint(fitting_rhs,OBS[0],TIMES,args=(arm,*params,CLOCK),rtol=2.e-9,atol=2.e-10,mxstep=7000)

def integrate(arm,params,clock,method):
    def rhs(t,y):
        sa,sb,q,loss=fluxes(y[0],y[1],arm,*params,clock)
        return (sa-q-loss,sb+q,sa,sb,q,loss)
    def crossing(t,y):
        return y[1]-y[0]
    sol=solve_ivp(rhs,(0.,65.),FLAT,method=method,rtol=1e-10,atol=1e-11,
                  events=crossing,dense_output=True,max_step=1.)
    assert sol.success and np.all(sol.y[:2]>0)
    v=sol.sol(TIMES)[:2].T
    budget=sol.y[:2]-OBS[0,:,None]-np.array([sol.y[2]-sol.y[4]-sol.y[5],sol.y[3]+sol.y[4]])
    err=float(np.max(np.abs(budget)))
    assert err<1e-7
    h=sol.sol([30.,35.,60.,65.])[:2].T
    return dict(values=v.tolist(),events=sol.t_events[0].tolist(),sources_A_B_transfer_outlet=sol.sol(60)[2:].tolist(),
                budget_error=err,prediction35_65=h[[1,3]].tolist(),change35_65=(h[[1,3]]-h[[0,2]]).tolist(),
                curve=sol.sol(np.arange(66.))[:2].T.tolist())

def bounds(arm,cap):
    lo=[1.];hi=[float(cap)]
    if arm!=0:lo.append(1.);hi.append(16.)
    if arm in (2,3):lo.append(.38);hi.append(1.)
    return np.log(lo),np.log(hi)

def physical(x):
    z=np.exp(x).tolist()
    return tuple(z+[1.]*(3-len(z)))

def log_residual(v):
    return np.log(v[1:]/OBS[1:]).ravel()

def bands(v):
    return (v>=VLO)&(v<=VHI)

def scores(v,events):
    v=np.asarray(v)
    rs=rates(v)
    timing=bool(events and 5<events[0]<=30 and not any(t<=60 for t in events[1:])
                and np.all(v[:3,0]>v[:3,1]) and np.all(v[3:,1]>v[3:,0]) and np.all(v[:,0]>=.25))
    vs=bands(v)[1:]
    rr=(rs>=RLO)&(rs<=RHI)
    return dict(timing=timing,volume_points=int(vs.sum()),long_rates=int(rr[2:].sum()),short_rates=int(rr[:2].sum()),
                strict=bool(timing and vs.all() and rr[2:].all()),volume_timing=bool(vs.all() and timing),
                interval_rates=rs.tolist(), rms_log=float(np.sqrt(np.mean(log_residual(v)**2))))

def penalty(v):
    # Aim a small distance inside each band so exact boundary matches are numerically reproducible.
    def violations(x,low,high):
        width=high-low
        return (np.maximum(low+.0002*width-x,0)+np.maximum(x-high+.0002*width,0))/width
    vol=violations(v[1:],VLO[1:],VHI[1:]).ravel()
    slopes=violations(rates(v)[2:],RLO[2:],RHI[2:]).ravel()
    correct=np.r_[v[:3,0]-v[:3,1],v[3:,1]-v[3:,0]]
    return np.r_[vol,slopes,np.maximum(.001-correct,0),np.maximum(.251-v[:,0],0)]

def solve_family(job):
    arm,cap=job
    low,high=bounds(arm,cap)
    grid=[np.linspace(low[0],high[0],7)]
    if arm!=0:grid.append(np.log([1.,3.,6.,10.,16.]))
    if arm in (2,3):grid.append(np.log([.38,.55,.8,1.]))
    cache={}
    def values(x):
        key=tuple(x)
        if key not in cache:cache[key]=sampled(arm,physical(x))
        return cache[key]
    starts=list(product(*grid))
    candidates=list(starts)
    for residual in (log_residual,penalty):
        ranked=sorted(candidates,key=lambda x:np.linalg.norm(residual(values(x))))
        seeds=[]
        for x in ranked:
            if all(np.linalg.norm((np.array(x)-y)/(high-low))>.19 for y in seeds):
                seeds.append(np.array(x))
            if len(seeds)==6:break
        for x in seeds:
            res=least_squares(lambda z:residual(values(z)),x,bounds=(low,high),
                              diff_step=1e-5,max_nfev=110,ftol=1e-10,xtol=1e-9,gtol=1e-9)
            candidates.append(tuple(res.x))
    def approx(x):
        v=values(x)
        # A passing sampled ordering must still be event-checked below.
        good=scores(v,[10.] if v[2,0]>v[2,1] and v[3,1]>v[3,0] else [])
        return (not good["strict"],good["rms_log"])
    selected=None
    for x in sorted(set(candidates),key=approx):
        params=physical(x)
        run=integrate(arm,params,CLOCK,"Radau")
        s=scores(run["values"],run["events"])
        if selected is None or (not s["strict"],s["rms_log"])<(not selected["score"]["strict"],selected["score"]["rms_log"]):
            selected=dict(params=params,primary=run,score=s)
        if s["strict"] or (approx(x)[0] and not selected["score"]["strict"]):
            break
    params=selected["params"]
    for label,c in (("primary",CLOCK),("slow",10.)):
        run=selected["primary"] if label=="primary" else integrate(arm,params,c,"Radau")
        other=integrate(arm,params,c,"BDF")
        a=scores(run["values"],run["events"]);b=scores(other["values"],other["events"])
        assert all(a[k]==b[k] for k in ("strict","timing","volume_points","long_rates","short_rates"))
        diff=np.max(np.abs(np.subtract(run["curve"],other["curve"])))
        assert diff<1.e-5 and len(run["events"])==len(other["events"])
        et=max([abs(t-u) for t,u in zip(run["events"],other["events"])] or [0.])
        assert et<1.e-5
        selected[label]=dict(**run,score=a,solver_diff=float(diff), event_diff=et)
    best_error=min(candidates,key=lambda x:np.linalg.norm(log_residual(values(x))))
    best_pen=min(candidates,key=lambda x:np.linalg.norm(penalty(values(x))))
    # Preserve existence of weaker volume+timing matches even when the chosen parameter set differs.
    best_vt=None
    for x in sorted(candidates,key=lambda x:np.linalg.norm(log_residual(values(x)))):
        if not np.all(bands(values(x))[1:]) or not (values(x)[2,0]>values(x)[2,1] and values(x)[3,1]>values(x)[3,0]):continue
        check=integrate(arm,physical(x),CLOCK,"Radau")
        if scores(check["values"],check["events"])["volume_timing"]:
            best_vt=dict(params=physical(x),score=scores(check["values"],check["events"]),events=check["events"]);break
    selected.update(arm=NAMES[arm],cap=cap,n_evals=len(cache),best_log_params=physical(best_error),
                    best_log_error=float(np.sqrt(np.mean(log_residual(values(best_error))**2))),
                    best_penalty=float(np.linalg.norm(penalty(values(best_pen)))),best_volume_timing=best_vt)
    return selected

def main():
    lock()
    if (OUT/"predictions.sha256").exists():
        raise FileExistsError("The frozen prediction already exists")
    jobs=list(product(range(len(NAMES)),(8,256)))
    with ProcessPoolExecutor(4) as pool:
        records=list(pool.map(solve_family,jobs))
    expected={"persistence":OBS[[3,4]].tolist(),
              "continue_previous_rate":(OBS[[3,4]]+5*rates(OBS)[2:]).tolist()}
    record=dict(protocol=LOCK,source_sha=digest(PREVIOUS/"hydraulics.json"),implementation=digest(Path(__file__)),
                baselines_protocol=digest(HERE/"prediction_baselines.md"),g0=G0,clock=CLOCK,times=TIMES.tolist(),
                measurements=MEASUREMENTS,rates={k:rates(v).tolist() for k,v in MEASUREMENTS.items()},
                pair_rates={k:rates(v).sum(axis=1).tolist() for k,v in MEASUREMENTS.items()},
                baselines=expected,records=records)
    write(OUT/"predictions.json",record)
    with (OUT/"predictions.sha256").open("x") as f: f.write(digest(OUT/"predictions.json")+"\n")
    for r in records:print(r["arm"],r["cap"],r["params"],r["score"]["strict"],r["score"]["rms_log"],flush=True)

if __name__=="__main__":
    main()
