"""Test a shared elastic pressure on pumped, connected pockets."""
import csv
from concurrent.futures import ProcessPoolExecutor
import hashlib
import importlib.util
import itertools
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
PUMP=HERE.parent/"2026-12-04-pumped-bridge-competition"
LOCK="823dde2758249949aca13e8e49c382b52a1177f38e3f4f7295cc5c68bd6ac139"
INPUT_CODE="4449e16c5af562d1782778d70db3d5fa999f0cfc296b69e79b61d90a47401f8d"
INPUT_DATA="12a7e8b782aef627ab6ff9f84eeab0cfc557040e01512a02a6a532d46e437af8"
STIFFNESS=(0.,.3,1.,3.,10.,20.,30.,100.)
T=np.arange(301,dtype=float)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def setup():
    assert digest(HERE/"protocol.md")==LOCK
    assert digest(PUMP/"run.py")==INPUT_CODE and digest(PUMP/"results.json")==INPUT_DATA
    spec=importlib.util.spec_from_file_location("pump_reference",PUMP/"run.py")
    global LIB,PARAMETERS,W0
    LIB=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=LIB
    spec.loader.exec_module(LIB)
    LIB.setup()
    PARAMETERS=LIB.P
    W0=float(np.full(len(PARAMETERS["directions"]),PARAMETERS["mean"]).sum())


def confining_pressure(vol,k,factor):
    return k*np.maximum(np.asarray(vol)-W0*factor,0.)


def flux(volume,solute,ratio,eta,k,factor,floor):
    # A common hydrostatic load cancels in internal pressure differences.
    v=np.maximum(volume,0)
    water,salt,_,_,press=LIB.evaluate_flux(volume,solute,ratio,.3,1.,0.,floor)
    film=PARAMETERS["film"]
    offset=(solute-(LIB.CB+LIB.BALANCE)*(v+film))/(v+film)
    shared=confining_pressure(np.sum(v),k,factor)
    head=offset-(press-LIB.BALANCE)-shared
    water0=eta*LIB.LP*head
    water_bath=np.maximum(water0,0)+np.minimum(water0,0)*np.minimum(v/LIB.BRIDGE.GATE_VOLUME,1.)
    salt_bath=-eta*LIB.PS*offset
    return water,salt,water_bath,salt_bath,shared


def integrate(initial,ratio,eta,k,factor,floor,method="LSODA",rtol=3e-9,atol=3e-12):
    N=len(initial)
    solute=(LIB.CB+LIB.BALANCE)*(initial+PARAMETERS["film"])

    def rhs(_,y):
        w,m,wb,mb,_=flux(y[:N],y[N:2*N],ratio,eta,k,factor,floor)
        return np.r_[w+wb,m+mb,wb.sum(),mb.sum(),np.maximum(wb,0).sum(),-np.minimum(wb,0).sum()]

    out=solve_ivp(rhs,(0.,300.),np.r_[initial,solute,0.,0.,0.,0.],t_eval=T,
                  method=method,rtol=rtol,atol=atol,max_step=4.)
    assert out.success
    v,m,q=out.y[:N].T,out.y[N:2*N].T,out.y[2*N:].T
    assert v.min()>-2e-8 and m.min()>0
    return v,m,q


def analyze(v,m,q,ratio,k,factor,floor):
    r=LIB.score(v,m,q,ratio,floor)
    vol=v.sum(axis=1)
    shared=confining_pressure(vol,k,factor)
    r.update(maximum_total=float(vol.max()),final_shared_pressure=float(shared[-1]),
             peak_shared_pressure=float(np.max(shared)),final_relative_volume=float(vol[-1]/W0),
             maximum_relative_volume=float(vol.max()/W0))
    return r


def trial(s):
    ratio,eta,k,factor,floor,seed=s
    v0=LIB.MODEL.initial(PARAMETERS,seed,.002 if seed is not None else 0.)
    v,m,q=integrate(v0,ratio,eta,k,factor,floor)
    if seed is None:
        assert np.max(abs(v-v0))<1e-10
    r=analyze(v,m,q,ratio,k,factor,floor)
    return dict(ratio=ratio,eta=eta,stiffness=k,slack=factor,pressure_floor=floor,seed=seed,**r)


def scenario_set():
    yield from ((10.,eta,k,1.,False,seed) for eta,k,seed in itertools.product((.1,1.),STIFFNESS,range(12)))
    yield from ((10.,1.,k,a,False,seed) for k,a,seed in itertools.product((30.,100.),(1.05,1.10,1.25),range(12)))
    yield from ((10.,1.,k,1.,True,seed) for k,seed in itertools.product((30.,100.),range(12)))
    yield from ((4.,1.,k,1.,False,seed) for k,seed in itertools.product((30.,100.),range(12)))
    yield (10.,1.,30.,1.,False,None)


def theory(ratio,factor):
    p=PARAMETERS
    A=ratio*LIB.MODEL.curvature_scale(p)
    turn=(A/(3*p["stiffness"]))**.75-p["film"]
    lowest_pressure=float(LIB.MODEL.pressure(turn,p,ratio))
    gap=LIB.BALANCE-lowest_pressure
    available=2*turn-factor*W0
    out=dict(ratio=ratio,slack=factor,turn_volume=float(turn),total_turn_relative=float(2*turn/W0),
             p_min=lowest_pressure,difference_to_osmotic_head=float(gap),K_two=None)
    if available>0:
        out["K_two"]=float(gap/available)
    return out


def two_roots(ratio,k,factor):
    # Equal survivor equilibrium with c = cb + BALANCE.
    a=theory(ratio,factor)["turn_volume"]
    fun=lambda x:LIB.MODEL.pressure(x,PARAMETERS,ratio)+confining_pressure(2*x,k,factor)-LIB.BALANCE
    # Only on the high-volume branch is positive slope in the volume difference guaranteed.
    if fun(a)>0:
        return None
    return float(brentq(fun,a,6.))


def main():
    setup()
    scenarios=list(scenario_set())
    table=[]
    with ProcessPoolExecutor(max_workers=6,initializer=setup) as pool:
        for i,row in enumerate(pool.map(trial,scenarios,chunksize=1),1):
            table.append(row)
            if i%48==0: print(f"{i}/{len(scenarios)} cases complete",flush=True)
    original=[r for r in json.loads((PUMP/"results.json").read_text())["records"]
              if r["phase"]=="formation" and r["ratio"]==10 and r["G"]==.3 and r["residual"]==1
              and not r["pressure_floor"] and r["eta"] in (.1,1.) and r["seed"] is not None]
    errors=[]
    for a in table:
        if a["stiffness"]!=0: continue
        b=next(r for r in original if r["eta"]==a["eta"] and r["seed"]==a["seed"])
        assert a["persistent_dominance"]==b["persistent_dominance"] and a["visible_final"]==b["visible_final"]
        errors.append(max(abs(a[k]-b[k]) for k in ("total_final","final_share")))
    assert len(errors)==24 and max(errors)<2e-6
    analytical=[theory(k,s)|{"upper_equal_pair_roots":{str(K):two_roots(k,K,s) for K in STIFFNESS}}
                for k,s in itertools.product((4.,10.),(1.,1.05,1.1,1.25))]
    summary=dict(protocol_sha256=LOCK,producer_sha256=digest(Path(__file__)),previous_sha256=INPUT_DATA,starting_total=W0,
                 unconstrained_max_error=max(errors),analytical=analytical,records=table)
    (HERE/"results.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    with (HERE/"scores.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)


if __name__=="__main__":
    main()
