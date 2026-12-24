"""Local hydraulic bridge paths that can bypass a drained pocket."""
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
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/"2026-12-04-connected-pocket-competition"
LOCK="6a0c4034ae55aa838732991a0fea29989fa757ef17e4a32eec7af878eee158ac"
RATE=(.003,.01,.03,.1,.3,1.,3.)
PERSISTENCE=(0.,.01,.1,1.)
GATE_VOLUME=.02


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prior():
    assert digest(HERE/"protocol.md")==LOCK
    assert digest(PRE/"run.py")=="01bfc88c900a4730f48cc331483258c5688ae4841fa81924bd58ddb32fa0a1a5"
    assert digest(PRE/"high_curvature.json")=="8185d155923c21ca854b75fbd35fb0694db792a57dd3845eed7598a4c6841b43"
    spec=importlib.util.spec_from_file_location("pocket_baseline",PRE/"run.py")
    model=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=model
    spec.loader.exec_module(model)
    return model


def network(v,A,G,persistence):
    wet=np.clip(v/GATE_VOLUME,0.,1.)
    return (G*A)*(persistence+(1-persistence)*np.outer(wet,wet))


def junction_flow(pressure,port,links):
    # A sealed, isolated junction carries no flux and can be assigned any pressure.
    diag=port+links.sum(axis=1)
    D=np.where(diag>0,diag,1.)
    mat=np.eye(len(port))-links/D[:,None]
    reference=pressure[0]
    shifted=pressure-reference
    relative=np.linalg.solve(mat,port*shifted/D)
    from_pocket=port*(shifted-relative)
    return from_pocket,relative+reference


def branch(model,p,v,A,G,e,ratio):
    v=np.maximum(v,0.)
    port=v/(v+p["film"])
    pressure=model.pressure(v,p,ratio)
    links=network(v,A,G,e)
    from_pocket,pc=junction_flow(pressure,port,links)
    return from_pocket,pc,links


def simulate(model,p,x,A,G,e,ratio,end,method="DOP853",rtol=2e-9,atol=2e-12,max_step=8.):
    def rhs(_,v):
        direct=model.directed_flux(v,p,ratio,A)
        result=direct.sum(axis=0)-direct.sum(axis=1)
        if G>0:
            q,_,_=branch(model,p,v,A,G,e,ratio)
            result-=q
        return result
    t=np.arange(end+1,dtype=float)
    solution=solve_ivp(rhs,(0.,float(end)),x,t_eval=t,method=method,rtol=rtol,atol=atol,max_step=max_step)
    assert solution.success and len(solution.t)==end+1
    out=solution.y.T
    assert out.min()>-2e-9
    return out


def connected_pools(A,e,G,v):
    wet=v>1e-6
    # Treat nodes of dry pockets as traversable when residual conductance is positive.
    paths=(A>0) if G>0 and e>0 else (A>0)&np.outer(wet,wet)
    _,labels=connected_components(csr_matrix(paths),directed=False)
    return len(np.unique(labels[wet]))


def evaluate(model,p,A,v,G,e,ratio):
    tracer=p["concentration"]*(v+p["film"])
    score=model.score(v,tracer,p,ratio)
    assert score["water_error"]<3e-9 and score["solute_error"]<5e-9 and score["largest_energy_increase"]<4e-8
    wet=model.ACTIVE
    first_dry=np.flatnonzero(np.min(v,axis=1)<wet)
    score["first_empty_time"]=int(first_dry[0]) if first_dry.size else None
    at=300
    score["share_at_300"]=float(v[at].max()/v[at].sum())
    score["wet_pools_at_end"]=connected_pools(A,e,G,v[-1])
    score["wet_pools_at_150"]=connected_pools(A,e,G,v[150])
    return score


def setup_worker():
    global MODEL,PARAMETERS,ADJACENCY
    MODEL=prior()
    PARAMETERS=MODEL.inputs()
    ADJACENCY=MODEL.conductance(PARAMETERS["directions"],"nearest")


def run_case(parameters):
    k,G,e,seed,end=parameters
    model,p,A=MODEL,PARAMETERS,ADJACENCY
    x=model.initial(p,seed,.002 if seed is not None else 0.)
    if G>0:
        np.testing.assert_array_equal(network(x,A,G,e),G*A)
    v=simulate(model,p,x,A,G,e,k,end)
    if seed is None:
        np.testing.assert_array_equal(v,np.broadcast_to(x,v.shape))
    sc=evaluate(model,p,A,v,G,e,k)
    trajectory=None
    if k==10 and seed==0 and G in (0.,.003,.01,.03,.3,3.) and e in (0.,1.):
        time=np.r_[np.arange(301),np.arange(310,end+1,10)] if end>300 else np.arange(301)
        az=v[time]
        trajectory=dict(time=time.tolist(),leader_share=(az.max(axis=1)/az.sum(axis=1)).tolist(),
                         wet_count=(az>1e-6).sum(axis=1).tolist())
    return dict(ratio=k,G=G,residual_fraction=e,seed=seed,end=end,**sc),trajectory


def main():
    old=json.loads((PRE/"high_curvature.json").read_text())
    planned=[(10.,G,e,seed,300) for G,e,seed in itertools.product(RATE,PERSISTENCE,range(12))]
    planned.extend((10.,0.,0.,seed,300) for seed in range(12))
    planned.extend((k,G,e,seed,300) for k,G,e,seed in itertools.product((4.,16.),(.03,.3,3.),(0.,1.),range(12)))
    planned.extend((10.,G,e,seed,3000) for G,e,seed in itertools.product((.003,.01,.03),(0.,1.),range(12)))
    planned.extend([(10.,.3,1.,None,300),(10.,.3,0.,None,300)])
    out=[];trajectories={}
    worst=0.
    with ProcessPoolExecutor(max_workers=4,initializer=setup_worker) as pool:
        for i,(sc,path) in enumerate(pool.map(run_case,planned,chunksize=1)):
            k,G,e,seed,end=[sc[n] for n in ("ratio","G","residual_fraction","seed","end")]
            if G==0 and k==10:
                base=next(row for row in old["cases"] if row["graph"]=="nearest" and row["ratio"]==10 and row["seed"]==seed)
                worst=max(worst,abs(sc["final_share"]-base["final_share"]))
                assert not sc["persistent_dominance"] and sc["wet_final"]==base["wet_final"]
            out.append(sc)
            if path is not None:
                trajectories[f"{G:g}_{e:g}_{end}"]=path
            if (i+1)%60==0:
                print(f"{i+1}/{len(planned)} cases complete",flush=True)
    assert worst<1.e-6
    summary=dict(protocol_sha256=LOCK,producer_sha256=digest(Path(__file__)),no_bridge_error=worst,
                 incoming_sha256=digest(PRE/"high_curvature.json"),cases=out,trajectories=trajectories)
    (HERE/"results.json").write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n")
    with (HERE/"scores.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(out[0]))
        writer.writeheader()
        writer.writerows(out)


if __name__=="__main__":
    main()
