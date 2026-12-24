"""Conservative pressure-driven competition on a 12-pocket sphere."""
import csv
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/"2026-12-04-radial-load-cavitation/results.json"
PILOT=HERE.parent/"2026-12-04-depletion-triggered-cavitation/results.json"
LOCK="30e0e6ab113f9897126e67cd582c1f3cf6d98edfa7595d94fc893b6dd90eaf50"
T=np.arange(301,dtype=float)
CURVATURE=(0.,.8,1.,1.1,1.5,2.,2.5,3.,4.)
ACTIVE=1.e-6


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs():
    assert digest(HERE/"protocol.md")==LOCK
    assert digest(PRE)=="c369dd209ed02fe22c6aa69b34f2c7f53580833c526384d73634c9d2fa360e74"
    assert digest(PILOT)=="064dc10b7b819a99c3d69d4c4de82a7a35840ab8c3a4e2aa93f8b4132a91cea2"
    radial=json.loads(PRE.read_text())["dynamic"][0]
    frame=json.loads(PILOT.read_text())
    params=frame["conditions"][0]["parameters"]
    return dict(mean=radial["final_volume"],film=params["film_volume"],p0=params["basal_pressure"],
                stiffness=params["stiffness"],concentration=params["bath_solute"]+radial["final_osmotic_head"],
                shell_radius=radial["first_radius"],directions=np.array(frame["symmetry"]["angular_coordinates"]))


def conductance(directions,kind):
    dots=directions@directions.T
    n=len(directions)
    neighbor=(dots>.3)&~np.eye(n,dtype=bool)
    assert np.sum(neighbor,axis=0).tolist()==[5]*n
    A=neighbor.astype(float)/5. if kind=="nearest" else (1-np.eye(n))/(n-1)
    assert np.allclose(A,A.T) and np.allclose(A.sum(axis=1),1)
    return A


def curvature_scale(p):
    return 3*p["stiffness"]*(p["mean"]+p["film"])**(4/3)


def pressure(v,p,ratio):
    a=ratio*curvature_scale(p)
    return p["p0"]+p["stiffness"]*v+a*((v+p["film"])**(-1/3)-(p["mean"]+p["film"])**(-1/3))


def energy(v,p,ratio):
    a=ratio*curvature_scale(p)
    h=p["film"]
    return np.sum(p["p0"]*v+.5*p["stiffness"]*v*v+
        a*(1.5*((v+h)**(2/3)-h**(2/3))-v*(p["mean"]+h)**(-1/3)),axis=-1)


def directed_flux(v,p,ratio,A):
    available=np.maximum(v,0.)
    press=pressure(available,p,ratio)
    mobility=available/(available+p["film"])
    return A*mobility[:,None]*np.maximum(press[:,None]-press[None,:],0.)


def initial(p,seed,rms):
    v=np.full(len(p["directions"]),p["mean"])
    if rms:
        delta=np.random.default_rng(seed).normal(size=len(v))
        delta-=delta.mean()
        delta*=rms/np.sqrt(np.mean(delta**2))
        v*=1+delta
    assert np.all(v>0)
    return v


def real_slope(p,ratio,A):
    l=np.diag(A.sum(axis=1))-A
    m=p["mean"]/(p["mean"]+p["film"])
    return -m*p["stiffness"]*(1-ratio)*l


def simulate(p,v,A,ratio,method="DOP853",rtol=2e-9,atol=2e-12,amount=False,ticks=T,max_step=2.):
    n=len(v)
    def rhs(t,y):
        q=directed_flux(y[:n],p,ratio,A)
        wet=q.sum(axis=0)-q.sum(axis=1)
        if not amount:
            return wet
        c=y[n:]/(np.maximum(y[:n],0.)+p["film"])
        flux=q*c[:,None]
        return np.r_[wet,flux.sum(axis=0)-flux.sum(axis=1)]
    start=np.r_[v,p["concentration"]*(v+p["film"])] if amount else v
    sol=solve_ivp(rhs,(float(ticks[0]),float(ticks[-1])),start,t_eval=ticks,
                  method=method,rtol=rtol,atol=atol,max_step=max_step)
    assert sol.success and sol.y.shape[-1]==len(ticks)
    out=sol.y[:n].T
    assert out.min()>-2e-9
    tracer=sol.y[n:].T if amount else p["concentration"]*(out+p["film"])
    assert tracer.min()>0
    return out,tracer


def score(v,solute,p,amplitude):
    shares=v/v.sum(axis=1)[:,None]
    leader=shares.argmax(axis=1)
    mx=shares.max(axis=1)
    valid=mx>=.8
    sustained=[i for i in range(len(v)-2) if valid[i:i+3].all() and len(set(leader[i:i+3]))==1]
    last=v[-1]>ACTIVE
    response=np.clip(np.array([energy(x,p,amplitude) for x in v]),-np.inf,np.inf)
    return dict(initial_leader=int(leader[0]),final_leader=int(leader[-1]),
        winner_direction=p["directions"][leader[-1]].tolist(),initial_share=float(mx[0]),final_share=float(mx[-1]),
        share_at_100=float(mx[100]),first_dominance_t=sustained[0] if sustained else None,
        persistent_dominance=bool(valid[-10:].all() and len(set(leader[-10:]))==1),wet_final=int(last.sum()),
        water_error=float(max(abs(v.sum(axis=1)-v[0].sum()))),
        solute_error=float(max(abs(solute.sum(axis=1)-solute[0].sum()))),
        largest_energy_increase=float(max(np.diff(response))),energy_drop=float(response[0]-response[-1]),
        peak_osmolyte_concentration_delta=float(np.max(abs(solute/(v+p["film"])-p["concentration"]))),
        survivors=np.flatnonzero(last).tolist())


def topology(A,survivors):
    if len(survivors)<2: return len(survivors)
    return int(connected_components(csr_matrix(A[np.ix_(survivors,survivors)]),directed=False)[0])


def main():
    p=inputs()
    orders=(("nearest","all_pairs"))
    graphs={name:conductance(p["directions"],name) for name in orders}
    designs=[(name,k,seed,.002,1.) for name,k,seed in itertools.product(orders,CURVATURE,range(12))]
    designs.extend((name,k,seed,rms,1.) for name,k,seed,rms in itertools.product(orders,(1.,1.1,3.),range(4),(.0002,.02)))
    designs.extend((name,k,None,0.,1.) for name,k in itertools.product(orders,CURVATURE))
    designs.extend((name,3.,seed,.002,0.) for name,seed in itertools.product(orders,range(4)))
    readouts=[]
    paths={}
    for name,k,seed,rms,exchange in designs:
        A=graphs[name]*exchange
        v0=initial(p,seed,rms)
        v,m=simulate(p,v0,A,k)
        sc=score(v,m,p,k)
        sc["wet_components"]=topology(A,sc["survivors"])
        assert sc["water_error"]<1e-10 and sc["solute_error"]<1e-10
        assert sc["largest_energy_increase"]<2e-8
        if rms==0 or exchange==0:
            assert np.max(abs(v-v[0]))<1e-11
        readouts.append(dict(graph=name,ratio=k,seed=seed,rms=rms,exchange=exchange,**sc))
        if (seed==0 and rms==.002 and exchange==1.) or (k==3. and seed is None):
            paths[f"{name}_{k:g}_{seed}"]=v.tolist()
    d=dict(protocol_sha256=LOCK,producer_sha256=digest(Path(__file__)),radial_input_sha256=digest(PRE),
           parameters={k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in p.items()},
           critical_curvature=curvature_scale(p),time=T.tolist(),
           graph_spectra={k:np.linalg.eigvalsh(np.diag(A.sum(axis=1))-A).tolist() for k,A in graphs.items()},
           profiles=paths,cases=readouts)
    (HERE/"results.json").write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
    with (HERE/"scores.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(readouts[0]))
        w.writeheader()
        w.writerows(readouts)


if __name__=="__main__":
    main()
