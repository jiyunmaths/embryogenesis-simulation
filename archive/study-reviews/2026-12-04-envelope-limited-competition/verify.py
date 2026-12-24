"""Check common pressure algebra, pair thresholds, and selected trajectory outcomes."""
import json

import numpy as np

import run


def main():
    run.setup()
    j=json.loads((run.HERE/"results.json").read_text())
    assert j["protocol_sha256"]==run.LOCK and j["producer_sha256"]==run.digest(run.HERE/"run.py")
    p=run.PARAMETERS
    v=run.LIB.MODEL.initial(p,0,.02)*1.15
    c=(1+run.LIB.BALANCE)*(v+p["film"])
    direct=run.flux(v,c,10,1,0.,1.,False)
    confined=run.flux(v,c,10,1,30.,1.,False)
    for i in (0,1,3):
        np.testing.assert_allclose(direct[i],confined[i],atol=1e-13,rtol=0.)
    expected=30*(v.sum()-run.W0)
    assert abs(expected-confined[4])<1e-13
    np.testing.assert_allclose(confined[2]-direct[2],-run.LIB.LP*expected,atol=2e-14)
    assert abs(confined[0].sum())<1e-12 and abs(confined[1].sum())<1e-12

    roots_checked=0
    slopes=[]
    for row in j["analytical"]:
        k,s=row["ratio"],row["slack"]
        v=row["turn_volume"]
        d=(run.LIB.MODEL.pressure(v+1e-5,p,k)-run.LIB.MODEL.pressure(v-1e-5,p,k))/2e-5
        assert abs(d)<1e-7
        slopes.append(abs(d))
        if row["K_two"] is not None:
            assert abs(run.LIB.MODEL.pressure(v,p,k)+run.confining_pressure(2*v,row["K_two"],s)
                       -run.LIB.BALANCE)<1e-13
        for stiffness,x in row["upper_equal_pair_roots"].items():
            if x is None: continue
            expected=run.LIB.MODEL.pressure(x,p,k)+run.confining_pressure(2*x,float(stiffness),s)
            assert abs(expected-run.LIB.BALANCE)<1e-9
            roots_checked+=1

    audit=[]
    for k,eta,K,slack,floor in ((10.,1.,10.,1.,False),(10.,.1,30.,1.,False),(10.,1.,30.,1.,False),
                               (10.,1.,100.,1.10,False),(10.,1.,30.,1.,True),(4.,1.,30.,1.,False)):
        a=next(r for r in j["records"] if (r["ratio"],r["eta"],r["stiffness"],r["slack"],r["pressure_floor"],r["seed"])==
               (k,eta,K,slack,floor,0))
        initial=run.LIB.MODEL.initial(p,0,.002)
        # Large envelope stiffness and a clipped pressure can make explicit
        # integration unnecessarily costly. Audit those cases at a tighter
        # LSODA tolerance, and use an independent method for the main pair.
        method="DOP853" if k==10 and K<=30 and not floor else "LSODA"
        v,m,q=run.integrate(initial,k,eta,K,slack,floor,method,rtol=4e-10,atol=4e-13)
        b=run.analyze(v,m,q,k,K,slack,floor)
        for key in ("persistent_dominance","visible_final","first_dominance_t"):
            assert a[key]==b[key],(key,a,b)
        err=max(abs(a[key]-b[key]) for key in ("final_share","total_final","dominant_final"))
        assert err<2e-5
        audit.append(dict(ratio=k,eta=eta,K=K,slack=slack,floor=floor,error=err,method=method))
        print(k,eta,K,slack,floor,err,flush=True)
    report=dict(passed=True,cases=len(j["records"]),roots_checked=roots_checked,
              max_slope_at_turn=max(slopes),audit=audit,largest_budget_water=max(r["water_budget_error"] for r in j["records"]),
              largest_budget_solute=max(r["solute_budget_error"] for r in j["records"]),result_sha256=run.digest(run.HERE/"results.json"))
    (run.HERE/"verification_independent.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
