"""Check the graph linearization and reproduce selected cases with full solute dynamics."""
import json

import numpy as np
from scipy.linalg import expm

from run import HERE,LOCK,conductance,digest,initial,inputs,real_slope,simulate,score


def main():
    p=inputs()
    j=json.loads((HERE/"results.json").read_text())
    assert j["protocol_sha256"]==LOCK and j["producer_sha256"]==digest(HERE/"run.py")
    checks=[]
    errors=[]
    for name in ("nearest","all_pairs"):
        A=conductance(p["directions"],name)
        for ratio in (.0,.8,1.,1.1,3.):
            x=initial(p,5,1e-6)
            t=.04
            v,_=simulate(p,x,A,ratio,ticks=np.array([0.,t]),rtol=1e-12,atol=1e-15,max_step=.01)
            d0=x-p["mean"]
            v_expected=p["mean"]+expm(t*real_slope(p,ratio,A))@d0
            error=float(np.linalg.norm(v[-1]-v_expected)/np.linalg.norm(d0))
            assert error<2e-6
            errors.append(error)
        for ratio,seed in ((1.1,0),(1.,1),(3.,0),(4.,3)):
            x=initial(p,seed,.002)
            y,m=simulate(p,x,A,ratio,"BDF",rtol=2e-10,atol=2e-13,amount=True,max_step=1.)
            observed=score(y,m,p,ratio)
            saved=next(r for r in j["cases"] if r["seed"]==seed and r["ratio"]==ratio and r["graph"]==name
                       and r["rms"]==.002 and r["exchange"]==1.)
            assert observed["persistent_dominance"]==saved["persistent_dominance"]
            assert abs(observed["final_share"]-saved["final_share"])<1e-6
            assert observed["wet_final"]==saved["wet_final"]
            assert observed["first_dominance_t"]==saved["first_dominance_t"]
            assert observed["peak_osmolyte_concentration_delta"]<1e-8
            checks.append(dict(graph=name,ratio=ratio,seed=seed,
                         final_share_error=abs(observed["final_share"]-saved["final_share"]),water_error=observed["water_error"],
                         solute_error=observed["solute_error"],concentration_error=observed["peak_osmolyte_concentration_delta"]))
        # Inward flux and summed-pressure energetics are invariant under arbitrary relabeling.
        x=initial(p,3,.002)
        order=np.random.default_rng(20).permutation(len(x))
        y,_=simulate(p,x,A,3,ticks=np.arange(51.))
        r,_=simulate(p,x[order],A[np.ix_(order,order)],3,ticks=np.arange(51.))
        np.testing.assert_allclose(y[:,order],r,rtol=0.,atol=2e-10)
    out=dict(passed=True,lin_max_relative_to_perturbation=max(errors),full_solute_clocks=checks,
             max_water_error=max(r["water_error"] for r in j["cases"]),
             max_solute_error=max(r["solute_error"] for r in j["cases"]),
             largest_energy_increase=max(r["largest_energy_increase"] for r in j["cases"]),
             result_sha256=digest(HERE/"results.json"))
    (HERE/"verification.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    main()
