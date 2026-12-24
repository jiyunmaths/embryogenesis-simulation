"""Floor total hydrostatic pressure after adding the common envelope load."""
from concurrent.futures import ProcessPoolExecutor
import itertools
import json

import numpy as np

import run


def total_floor_flux(volume,solute,ratio,eta,k,factor,unused_floor):
    lib=run.LIB
    model=lib.MODEL
    p=run.PARAMETERS
    A=lib.A
    v=np.maximum(volume,0)
    shared=run.confining_pressure(v.sum(),k,factor)
    pressure=np.maximum(0.,model.pressure(v,p,ratio)+shared)
    w=v+p["film"]
    c=solute/w
    outward_mobility=v/w
    direct=A*outward_mobility[:,None]*np.maximum(pressure[:,None]-pressure[None,:],0.)
    flow=direct.sum(axis=0)-direct.sum(axis=1)
    salt=direct*c[:,None]
    amount=salt.sum(axis=0)-salt.sum(axis=1)
    links=lib.BRIDGE.network(v,A,.3,1.)
    from_pocket,node=lib.BRIDGE.junction_flow(pressure,outward_mobility,links)
    if np.any(from_pocket):
        amount-=from_pocket*(c[0]+lib.mixing(from_pocket,node,links,c-c[0]))
    flow-=from_pocket
    diff=(solute-(lib.CB+lib.BALANCE)*w)/w
    membrane=eta*lib.LP*(diff-(pressure-lib.BALANCE))
    water=np.maximum(membrane,0)+np.minimum(membrane,0)*np.minimum(v/lib.BRIDGE.GATE_VOLUME,1.)
    solute_in=-eta*lib.PS*diff
    return flow,amount,water,solute_in,shared


def setup():
    run.setup()
    run.flux=total_floor_flux


def solve(args,method="LSODA",rtol=4e-10,atol=4e-13):
    k,seed=args
    v0=run.LIB.MODEL.initial(run.PARAMETERS,seed,.002)
    v,m,q=run.integrate(v0,10.,1.,k,1.,False,method=method,rtol=rtol,atol=atol)
    score=run.analyze(v,m,q,10.,k,1.,False)
    load=run.confining_pressure(v.sum(axis=1),k,1.)
    net=run.LIB.MODEL.pressure(np.maximum(v,0),run.PARAMETERS,10.)+load[:,None]
    return dict(stiffness=k,seed=seed,lowest_prefloor_total=float(net.min()),**score)


def main():
    lock=(run.HERE/"total_pressure_protocol.sha256").read_text().split()[0]
    assert run.digest(run.HERE/"total_pressure_protocol.md")==lock
    setup()
    with ProcessPoolExecutor(max_workers=6,initializer=setup) as pool:
        results=list(pool.map(solve,list(itertools.product((20.,30.),range(12))),chunksize=1))
    audit=[]
    for k in (20.,30.):
        a=next(r for r in results if r["stiffness"]==k and r["seed"]==0)
        b=solve((k,0),"DOP853",4e-10,4e-13)
        assert a["persistent_dominance"]==b["persistent_dominance"]
        assert a["visible_final"]==b["visible_final"]
        err=abs(a["final_share"]-b["final_share"])
        assert err<1e-5
        audit.append(dict(stiffness=k,final_share_error=err))
    data=dict(protocol=lock,producer_sha256=run.digest(run.HERE/"total_pressure.py"),audit=audit,records=results)
    (run.HERE/"total_pressure.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
