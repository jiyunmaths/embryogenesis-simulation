"""Test junction mixing, active budgets, linear modes, and solver agreement."""
import json

import numpy as np

import run


def main():
    run.setup()
    j=json.loads((run.HERE/"results.json").read_text())
    assert j["protocol_sha256"]==run.LOCK and j["producer_sha256"]==run.digest(run.HERE/"run.py")
    q=np.array([1.,2.,-3.])
    pc=np.array([2.,1.,0.])
    links=np.array([[0.,0.,.5],[0.,0.,2.],[.5,2.,0.]])
    mixed=run.mixing(q,pc,links,np.array([1.,4.,7.]))
    np.testing.assert_allclose(mixed,[1.,4.,3.],atol=1e-13)
    assert abs(q@mixed)<1e-13
    local_residual=[]
    for seed in (0,1,2):
        x=run.MODEL.initial(run.P,seed,.02)
        m=(1+run.BALANCE+.04*np.random.default_rng(seed).normal(size=len(x)))*(x+run.P["film"])
        v,s,*_ =run.evaluate_flux(x,m,10,.3,1,1,False)
        local_residual.extend([abs(v.sum()),abs(s.sum())])
    assert max(local_residual)<1e-10
    mean=run.P["mean"];X=np.full(len(q)*4,mean)
    fit=(X+run.P["film"])*(1+run.BALANCE)
    expr=run.evaluate_flux(X,fit,10,.3,1,1,False)
    assert max(np.max(abs(x)) for x in expr[:4])==0.

    # Check the analytical growth matrix in one nonuniform graph mode.
    lam,vec=np.linalg.eigh(np.eye(len(run.A))-run.A)
    i=1
    shape=vec[:,i]
    dV,dC=1.,.2
    h=1e-6
    measured=[]
    for sign in (1,-1):
        V=X+sign*h*dV*shape
        C=1+run.BALANCE+sign*h*dC*shape
        N=C*(V+run.P["film"])
        water,solute,bath,pump,_=run.evaluate_flux(V,N,10,.3,1,.3,False)
        total=water+bath
        concentration_rate=(solute+pump-C*total)/(V+run.P["film"])
        measured.append(np.array([total@shape,concentration_rate@shape]))
    m=(measured[0]-measured[1])/(2*h)
    W=mean+run.P["film"]
    g=mean/W
    slope=run.P["stiffness"]*(1-10)
    eta=.3
    transport=g*lam[i]+g*.3*lam[i]/(g+.3*lam[i])
    M=np.array([[-(transport+eta*run.LP)*slope,eta*run.LP],
                [(1+run.BALANCE)*eta*run.LP*slope/W,-eta*(run.PS+(1+run.BALANCE)*run.LP)/W]])
    delta=float(max(abs(m-M@[dV,dC])))
    assert delta<1e-5

    cases=[("formation",10.,.3,1.,.1,False,0),("formation",10.,.3,1.,1.,False,0),
           ("formation",10.,.3,1.,1.,True,0),("formation",4.,.3,1.,1.,False,0),
           ("formation",10.,.3,0.,1.,False,0),("maintenance",10.,.3,1.,1.,False,0),
           ("maintenance",10.,.3,1.,1.,True,0)]
    comparisons=[]
    for phase,k,G,e,eta,floor,seed in cases:
        ref=next(r for r in j["records"] if (r["phase"],r["ratio"],r["G"],r["residual"],r["eta"],r["pressure_floor"],r["seed"])==
                 (phase,k,G,e,eta,floor,seed))
        x=run.MODEL.initial(run.P,seed,.002) if phase=="formation" else np.array(j["maintenance_starts"][seed])
        v,a,f=run.trajectory(x,k,G,e,eta,floor,method="DOP853",rtol=3.e-10,atol=3.e-13)
        sc=run.score(v,a,f,k,floor)
        assert sc["persistent_dominance"]==ref["persistent_dominance"]
        assert sc["visible_final"]==ref["visible_final"]
        assert sc["first_dominance_t"]==ref["first_dominance_t"]
        assert max(abs(sc[key]-ref[key]) for key in ("final_share","total_final","dominant_final"))<2e-5
        print(phase,k,eta,floor,e,abs(sc["final_share"]-ref["final_share"]),flush=True)
        comparisons.append(dict(phase=phase,k=k,eta=eta,floor=floor,residual=e,
              share_error=abs(sc["final_share"]-ref["final_share"]),water_error=abs(sc["total_final"]-ref["total_final"])))
    result=dict(passed=True,verified_sha256=run.digest(run.HERE/"results.json"),mixing_fixture=mixed.tolist(),
        max_internal_budget_error=max(local_residual),linear_rate_disagreement=delta,independent=comparisons,
        largest_total_water_budget_error=max(r["water_budget_error"] for r in j["records"]),
        largest_total_solute_budget_error=max(r["solute_budget_error"] for r in j["records"]))
    (run.HERE/"verification.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
