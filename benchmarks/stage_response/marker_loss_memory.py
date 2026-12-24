"""Matched noise continuations and deterministic pulse challenges at two-stage checkpoints."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import two_stage_ligand as B

D,T,W,S=B.D,B.T,B.W,B.S
STUDY="2026-11-25-marker-loss-memory"
OUT=W.H.OUTROOT/"marker-loss-memory-v1"
REVIEW=T.L.ROOT/"archive/study-reviews"/STUDY
PIN=T.L.ROOT/"archive/study-launches"/STUDY/"registration.json"
CASES=(6,11,15,29)
NREP=24
SEED=2026112501
LIGAND=.09375
METHODS=("DOP853","RK45")
ARMS=(("sham",0),("low",24),("high",24),("low",72),("high",72),("boost",72))
END=480
NORM=np.r_[S.BOUNDS[:2],W.H.bounds(S.parameters(0)[0])[2],1.]


def register():
    B.verify()
    runs=S.read(B.OUT/"runs.json")
    assert runs["pin"]==S.sha(B.PIN) and runs["chosen"]==9375
    files=[B.PIN,B.OUT/"runs.json",B.REVIEW/"assessment.json",Path(__file__),
           Path(__file__).with_name("marker_loss_memory_score.py"),T.L.ROOT/"docs/marker_loss_memory_protocol.md"]
    for lv in range(2):
        staged=B.OUT/f"{B.key(9375,lv)}.npz"
        ctrl=runs["controls"][lv]
        assert S.sha(staged)==runs["cases"][B.key(9375,lv)]["sha256"] and S.sha(Path(ctrl["path"]))==ctrl["sha256"]
        files.extend([staged,Path(ctrl["path"]),B.archived(B.FIRST,lv)])
    S.write(PIN,dict(utc=datetime.now(timezone.utc).isoformat(),source={str(p):S.sha(p) for p in files},
                     cases=CASES,replicates=NREP,seed=SEED,arms=ARMS))


def verify():
    B.verify()
    for p,h in S.read(PIN)["source"].items():
        if S.sha(Path(p))!=h:
            raise ValueError(f"Changed registered input: {p}")


@lru_cache(maxsize=2)
def paths(lv):
    ref,release,old,elig=B.parent(lv)
    with np.load(B.OUT/f"{B.key(9375,lv)}.npz") as f:
        full=np.concatenate((ref[:48],f["states"]))
        np.testing.assert_array_equal(full[:49],ref[:49])
    ctrl=S.read(B.OUT/"runs.json")["controls"][lv]
    with np.load(ctrl["path"]) as f:
        constant=f["states"]
    np.testing.assert_array_equal(constant[0],ref[0])
    return {"staged":full,"unchanged":ref,"constant":constant}


def increments(rep,lv,starts,count):
    if rep==-2:
        yield from T.blocks(starts,count,lv)
        return
    rngs=[np.random.default_rng([SEED,rep,int(h)]) for h in W.HISTORIES] if rep>=0 else []
    for i in range(0,count,100):
        n=min(100,count-i)
        if rep==-1:
            yield [None]*(n*(2-lv))
        else:
            z=np.stack([r.standard_normal((2*n,len(W.CELLS),3)) for r in rngs],axis=1)
            yield z if lv==0 else (z[::2]+z[1::2])/np.sqrt(2.)


def replay(task):
    rep,lv=task
    ref,release,old,_=B.parent(lv)
    gains=B.M.parent(lv)[3]
    dt=(W.H.FINE,W.COARSE)[lv]
    batch=W.H.Batch(*S.parameters(0),ref[48],0.,gains,np.zeros_like(gains),dt,rep!=-1)
    clamp=np.full_like(old,LIGAND)
    batch.F0=old.copy()
    batch.F=clamp.copy()
    net=clamp-old
    total=np.abs(net)
    ticks=T.ticks(release[None,:]+np.arange(48,97)[:,None])
    steps=(ticks-ticks[0])*(2-lv)
    reads={}
    for j in range(1,49):
        for k in np.unique(steps[j]):
            reads[int(k)]=(j,np.flatnonzero(steps[j]==k))
    states=np.full((49,*batch.x.shape),np.nan)
    states[0]=batch.x
    enabled=np.ones(len(old),bool)
    k=0
    residual=0.
    for block in increments(rep,lv,ticks[0],int((ticks[-1]-ticks[0]).max())):
        for xi in block:
            batch.step(k*dt,"abrupt",xi,enabled)
            k+=1
            correction=clamp-batch.F
            net+=correction
            total+=np.abs(correction)
            batch.F=clamp
            if k in reads:
                j,h=reads[k]
                states[j,h]=batch.x[h]
                balance=np.abs(clamp-old-batch.Pint+batch.Dint-net)
                residual=max(residual,float((balance/np.maximum.reduce((old,batch.Pint,batch.Dint,total))).max()))
    assert k==steps[-1].max() and residual<1e-10
    assert np.isfinite(states).all() and (states>=0.).all() and (states[...,3]<=1.).all()
    if rep==-2:
        np.testing.assert_array_equal(states,paths(lv)["staged"][48:])
    name=f"noise_{rep}_{T.R.LEVELS[lv]}"
    return save(name,dict(balance=residual),states=states,hours=np.arange(48,97),histories=W.HISTORIES,cells=W.CELLS)


def save(name,checks,**arrays):
    path=OUT/f"{name}.npz"
    tmp=path.with_suffix(".partial.npz")
    with tmp.open("xb") as f:
        np.savez_compressed(f,**arrays)
    tmp.rename(path)
    return name,dict(sha256=S.sha(path),**checks)


def segment(x,gain,ligand,hours,method):
    params=S.parameters(0)[0]
    def rhs(t,y):
        state=y.reshape(x.shape)
        pg,dg,pn,dn,pr,dr,de=W.H.terms(params,state,ligand,0.,gain)
        return np.stack((pg-dg,pn-dn,pr-dr,de),axis=-1).ravel()
    sol=solve_ivp(rhs,(0,hours/W.CLOCK),x.ravel(),t_eval=np.arange(hours+1)/W.CLOCK,
                  method=method,rtol=2e-9,atol=1e-11)
    if not sol.success:
        raise RuntimeError(sol.message)
    states=sol.y.T.reshape((-1,*x.shape))
    assert np.isfinite(states).all() and states.min()>-1e-8 and states[...,3].max()<1+1e-8
    drift=np.max(np.abs(rhs(0,sol.y[:,-1]).reshape(x.shape)/NORM),axis=-1)
    return states,drift


def challenge(task):
    gain_mode,method=task
    x=B.parent(0)[0][48]
    gain=B.M.parent(0)[3].copy()
    if gain_mode=="unit":
        gain.fill(1.)
    pre,_=segment(x,gain,LIGAND,24,method)
    results={}
    for arm,length in ARMS:
        ligand={"sham":LIGAND,"low":0.,"high":.200,"boost":.200}[arm]
        pulse,_=segment(pre[-1],gain*(4. if arm=="boost" else 1.),ligand,length,method) if length else (pre[-1:],None)
        follow,drift=segment(pulse[-1],gain,LIGAND,END+(72 if arm=="sham" else 0),method)
        name,rec=save(f"challenge_{gain_mode}_{method}_{arm}{length}",dict(),
                      pre=pre,pulse=pulse,follow=follow,drift=drift,histories=W.HISTORIES,cells=W.CELLS)
        results[name]=rec
    return results


def run():
    verify()
    OUT.mkdir(parents=True,exist_ok=False)
    with ProcessPoolExecutor(8,mp_context=get_context("spawn")) as pool:
        challenges=[pool.submit(challenge,(g,m)) for g in ("native","unit") for m in METHODS]
        records={}
        for i,(name,r) in enumerate(pool.map(replay,[(r,l) for r in range(-2,NREP) for l in range(2)]),1):
            records[name]=r
            if i%10==0:
                print(f"Verified {i}/{2*(NREP+2)} noise continuations",flush=True)
        for result in challenges:
            records.update(result.result())
    S.write(OUT/"runs.json",dict(pin=S.sha(PIN),cases=records))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run"))
    {"register":register,"run":run}[parser.parse_args().action]()
