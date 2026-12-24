"""Hydraulic competition with active pumps, bath exchange, and advected solute."""
import csv
from concurrent.futures import ProcessPoolExecutor
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_triangular

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/"2026-12-04-persistent-bridge-competition"
LOCK="cb8832582befb64885309b6fe3fa1314da63aebd9906c701f5b2cebac6541246"
REFERENCE="39561ae50cf7b9ba5ab02307129ca7d63550a8aa9500e3304439a97af800ae4e"
LP=1.2
PS=1.
CB=1.
T=np.arange(301,dtype=float)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def setup():
    assert digest(HERE/"protocol.md")==LOCK
    assert digest(PRE/"run.py")==REFERENCE
    assert digest(PRE/"results.json")=="b23c263e2a97ec866b571165caf4827d7dddf2d6ce06c86a316ba7cdf08ec8e2"
    global BRIDGE,MODEL,P,A,BALANCE
    spec=importlib.util.spec_from_file_location("open_bath_bridge",PRE/"run.py")
    BRIDGE=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=BRIDGE
    spec.loader.exec_module(BRIDGE)
    MODEL=BRIDGE.prior()
    P=MODEL.inputs()
    A=MODEL.conductance(P["directions"],"nearest")
    BALANCE=P["p0"]+P["stiffness"]*P["mean"]


def mixing(port_flux,pc,link,c):
    # A positive port flux sends solute from a pocket into its junction.
    # Sort from high to low pressure, so the junction transport is triangular.
    order=np.argsort(-pc,kind="stable")
    edge=np.tril(np.maximum(link*(pc[:,None]-pc[None,:]),0.)[np.ix_(order,order)].T,-1)
    supply=np.maximum(port_flux[order],0)
    incoming=supply+edge.sum(axis=1)
    denom=np.where(incoming>0,incoming,1.)
    mat=np.eye(len(c))-edge/denom[:,None]
    rhs=supply*c[order]/denom
    mapped=solve_triangular(mat,rhs,lower=True,unit_diagonal=True,check_finite=False)
    junction=np.empty_like(c);junction[order]=mapped
    return np.where(port_flux>=0,c,junction)


def evaluate_flux(volume,solute,k,G,e,eta,floor):
    V=np.maximum(volume,0)
    pressure=MODEL.pressure(V,P,k)
    if floor:
        np.maximum(pressure,0.,out=pressure)
    c=solute/(V+P["film"])
    mobility=V/(V+P["film"])
    direct=A*mobility[:,None]*np.maximum(pressure[:,None]-pressure[None,:],0.)
    net=direct.sum(axis=0)-direct.sum(axis=1)
    mflow=direct*c[:,None]
    net_solute=mflow.sum(axis=0)-mflow.sum(axis=1)
    B=BRIDGE.network(V,A,G,e)
    q,junction=BRIDGE.junction_flow(pressure,mobility,B)
    if np.any(q):
        # Center the concentration before mixing to avoid roundoff on a
        # uniform concentration field. Incoming volume has no solute storage.
        c_ref=c[0]
        port_c=c_ref+mixing(q,junction,B,c-c_ref)
        net_solute-=q*port_c
    net-=q
    concentration_offset=(solute-(CB+BALANCE)*(V+P["film"]))/(V+P["film"])
    water_unclipped=eta*LP*(concentration_offset-(pressure-BALANCE))
    discharge_factor=np.clip(V/BRIDGE.GATE_VOLUME,0.,1.)
    water=np.maximum(water_unclipped,0)+np.minimum(water_unclipped,0)*discharge_factor
    source=-eta*PS*concentration_offset
    return net,net_solute,water,source,pressure


def trajectory(initial,k,G,e,eta,floor,method="LSODA",rtol=3e-9,atol=3e-12,ticks=T):
    real=initial.copy()
    mass=(CB+BALANCE)*(real+P["film"])
    y=np.r_[real,mass,0.,0.,0.,0.]
    n=len(real)

    def rhs(_,state):
        q,m,water,source,_=evaluate_flux(state[:n],state[n:2*n],k,G,e,eta,floor)
        return np.r_[q+water,m+source,water.sum(),source.sum(),
                     np.maximum(water,0).sum(),-np.minimum(water,0).sum()]

    ans=solve_ivp(rhs,(float(ticks[0]),float(ticks[-1])),y,t_eval=ticks,method=method,
                  rtol=rtol,atol=atol,max_step=4.)
    assert ans.success and ans.y.shape[-1]==len(ticks)
    v,m=ans.y[:n].T,ans.y[n:2*n].T
    assert np.min(v)>-2.e-8 and np.min(m)>0
    return v,m,ans.y[2*n:].T


def score(v,m,flux,k,floor):
    base=MODEL.score(v,m,P,k)
    total=v.sum(axis=1)
    amount=m.sum(axis=1)
    error=np.max(abs(total-total[0]-flux[:,0]))
    tracer_error=np.max(abs(amount-amount[0]-flux[:,1]))
    assert error<5.e-8 and tracer_error<1.e-7
    pressure=MODEL.pressure(np.maximum(v,0),P,k)
    share=v/total[:,None]
    early_dry=v[0]<MODEL.ACTIVE
    counts=np.sum(v>.02,axis=1)
    return {key:base[key] for key in ("initial_leader","final_leader","initial_share","final_share","wet_final",
                   "first_dominance_t","persistent_dominance","winner_direction")} | dict(
        water_budget_error=float(error),solute_budget_error=float(tracer_error),
        total_initial=float(total[0]),total_final=float(total[-1]),
        dominant_final=float(np.max(v[-1])),visible_final=int(counts[-1]),
        minimum_pressure=float(max(0,pressure.min()) if floor else pressure.min()),
        minimum_unfloored_pressure=float(pressure.min()),
        added_water=float(flux[-1,2]),expelled_water=float(flux[-1,3]),
        net_solute=float(flux[-1,1]),nonwinner_regrowth=int(np.sum(np.max(v,axis=0)[early_dry]>.02)),
        max_share=float(np.max(share)),final_concentration_spread=float(np.ptp(m[-1]/(v[-1]+P["film"]))))


def linear_spectrum(k,G,eta):
    lam=np.linalg.eigvalsh(np.eye(len(A))-A)
    W=P["mean"]+P["film"]
    g=P["mean"]/W
    slope=P["stiffness"]*(1-k)
    rates=[]
    for eigenvalue in lam:
        conductance=g*eigenvalue+g*G*eigenvalue/(g+G*eigenvalue)
        m=np.array([[-(conductance+eta*LP)*slope,eta*LP],
                    [(1+BALANCE)*eta*LP*slope/W,-eta*(PS+(1+BALANCE)*LP)/W]])
        rates.append(np.linalg.eigvals(m).real.tolist())
    return rates


def closed_seed(seed):
    original=MODEL.initial(P,seed,.002)
    v=BRIDGE.simulate(MODEL,P,original,A,.3,1.,10.,300)
    out=np.maximum(v[-1],0)
    out*=v[0].sum()/out.sum()
    assert np.max(abs(out-v[-1]))<1e-9 and np.max(out)/out.sum()>.8
    return out


def run_case(args):
    phase,k,G,e,eta,floor,seed,start=args
    if start is None:
        initial=MODEL.initial(P,seed,.002 if seed is not None else 0.)
    else:
        initial=np.array(start)
    v,m,q=trajectory(initial,k,G,e,eta,floor)
    if seed is None:
        assert np.max(np.ptp(v,axis=1))<1e-10
        assert np.max(abs(v-initial))<1e-8
    result=score(v,m,q,k,floor)
    path=None
    if seed in (0,None) and k==10 and G==.3 and e==1:
        path=dict(time=T.tolist(),share=(v.max(axis=1)/v.sum(axis=1)).tolist(),total=v.sum(axis=1).tolist())
    return dict(phase=phase,ratio=k,G=G,residual=e,eta=eta,pressure_floor=floor,seed=seed,**result),path


def main():
    setup()
    old=json.loads((PRE/"results.json").read_text())
    table=[]
    with ProcessPoolExecutor(max_workers=6,initializer=setup) as pool:
        starts=list(pool.map(closed_seed,range(12)))
        config=[(10.,.3,1.,eta,False) for eta in (0.,.03,.1,.3,1.)]
        config.extend((k,G,e,eta,floor) for k,G,e,floor in ((10.,.01,1.,False),(10.,.3,0.,False),
                     (4.,.3,1.,False),(10.,.3,1.,True)) for eta in (.1,1.))
        planned=[("formation",*setting,seed,None) for setting in config for seed in range(12)]
        planned.extend(("maintenance",10.,.3,1.,eta,floor,seed,starts[seed]) for eta,floor in
                       ((0.,False),(.1,False),(1.,False),(1.,True)) for seed in range(12))
        planned.append(("formation",10.,.3,1.,1.,False,None,None))
        profiles={}
        for i,(sc,path) in enumerate(pool.map(run_case,planned,chunksize=1),1):
            table.append(sc)
            if path is not None:
                key=f"{sc['phase']}_{sc['eta']}_{sc['pressure_floor']}_{sc['seed']}"
                profiles[key]=path
            if i%24==0:
                print(f"{i}/{len(planned)} runs completed",flush=True)
    errors=[]
    for r in table:
        if r["phase"]=="formation" and r["eta"]==0:
            ref=next(x for x in old["cases"] if x["seed"]==r["seed"] and x["ratio"]==10 and x["G"]==.3
                     and x["residual_fraction"]==1 and x["end"]==300)
            assert r["first_dominance_t"]==ref["first_dominance_t"] and r["final_leader"]==ref["final_leader"]
            errors.append(abs(r["final_share"]-ref["final_share"]))
    assert max(errors)<1e-6
    with (HERE/"scores.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(table[0]))
        w.writeheader()
        w.writerows(table)
    summary=dict(protocol_sha256=LOCK,producer_sha256=digest(Path(__file__)),baseline_max_share_error=max(errors),
                 profiles=profiles,records=table,maintenance_starts=[x.tolist() for x in starts],
                 growth_rates={str((k,eta)):linear_spectrum(k,.3,eta) for k in (4.,10.) for eta in (0.,.03,.1,.3,1.)})
    (HERE/"results.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
