"""Verify local conductance, junction conservation and selected time courses."""
import json

import numpy as np

from run import HERE, LOCK, branch, digest, evaluate, junction_flow, network, prior, simulate


def series_case():
    A=np.array([[0.,1.,0.],[1.,0.,1.],[0.,1.,0.]])
    p=np.array([1.,0.,0.])
    port=np.array([2.,0.,2.])
    wet=np.array([1.,0.,1.])
    edge=network(wet,A,1.,1.)
    q,j=junction_flow(p,port,edge)
    np.testing.assert_allclose(q,[1/3,0,-1/3],atol=1e-14)
    assert abs(q[1])<1e-14 and j[0]>j[1]>j[2]
    zero=network(wet,A,1.,0.)
    closed,pc=junction_flow(p,port,zero)
    np.testing.assert_allclose(closed,0.,atol=1e-14)
    return dict(series_flow=float(q[0]),closed_flow=float(max(abs(closed))),middle_pressure=float(j[1]))


def main():
    model=prior();p=model.inputs()
    A=model.conductance(p["directions"],"nearest")
    r=json.loads((HERE/"results.json").read_text())
    assert r["protocol_sha256"]==LOCK and r["producer_sha256"]==digest(HERE/"run.py")
    fixture=series_case()
    verified=[]
    for k,G,e,seed,end in [(10.,.03,1.,0,300),(10.,.3,0.,0,300),(10.,.003,1.,0,3000),(10.,.3,.1,0,300),
                            (4.,3.,1.,0,300),(16.,3.,1.,0,300)]:
        x=model.initial(p,seed,.002)
        v=simulate(model,p,x,A,G,e,k,end,"BDF",rtol=2e-10,atol=2e-13,max_step=4.)
        fres=evaluate(model,p,A,v,G,e,k)
        archived=next(row for row in r["cases"] if (row["ratio"],row["G"],row["residual_fraction"],row["seed"],row["end"])==(k,G,e,seed,end))
        assert fres["persistent_dominance"]==archived["persistent_dominance"]
        assert fres["first_dominance_t"]==archived["first_dominance_t"]
        assert fres["wet_final"]==archived["wet_final"]
        residual=[]
        for vv in v[::max(1,end//30)]:
            from_pocket,pc,links=branch(model,p,vv,A,G,e,k)
            edges=links*(pc[:,None]-pc[None,:])
            residual.append(max(np.max(abs(edges.sum(axis=1)-from_pocket)),abs(from_pocket.sum())))
        error=abs(fres["final_share"]-archived["final_share"])
        assert error<2e-6 and max(residual)<1e-12
        verified.append(dict(ratio=k,G=G,residual_fraction=e,seed=seed,end=end,final_share_error=error,
                             max_kirchhoff_error=float(max(residual))))
    ok=dict(passed=True,cases=len(r["cases"]),independent=verified,fixture=fixture,
        max_water_error=max(x["water_error"] for x in r["cases"]),
        max_solute_error=max(x["solute_error"] for x in r["cases"]),
        max_energy_increase=max(x["largest_energy_increase"] for x in r["cases"]),
        results_sha256=digest(HERE/"results.json"))
    (HERE/"verification.json").write_text(json.dumps(ok,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
