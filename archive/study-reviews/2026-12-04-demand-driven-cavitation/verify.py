"""Verify radial calibration, finite-time opening and recovery of dry volume."""
import json
import numpy as np
from scipy.integrate import quad
from run import HERE,LOCK,R,RADII,D_OUT,Scenario,pilot,profile,sha,timeline,transient
from dataclasses import replace


def main():
    x=json.loads((HERE/"results.json").read_text())
    assert x["protocol_sha256"]==LOCK==sha(HERE/"protocol.md")
    assert x["producer_sha256"]==sha(HERE/"run.py")
    lib=pilot()
    assert [r for r in x["scenarios"] if r["uptake_radius"]==1. and r["threshold_eligible"]]==[]
    errors=[]
    for row in x["scenarios"][::7]:
        s=Scenario(**{k:row[k] for k in Scenario.__dataclass_fields__})
        rates=s.flux_endpoints()[1]
        m=s.media()
        dt=s.tissue_diffusion()
        a=s.uptake_radius*R
        c,k=profile(s,rates,[s.uptake_radius])
        if c is None: continue
        assert np.max(abs(profile(s,np.zeros(2),[0.,s.uptake_radius,.95,1.])[0]-1))<1e-12
        below,above=profile(s,rates,[s.uptake_radius-1e-9,s.uptake_radius+1e-9])[0]
        assert max(abs(below-above))<1e-8
        for i in range(2):
            lam=np.sqrt(k[i])
            boundary=c[0,i]*m[i]
            if lam:
                # Volume integral of k*c over the absorbing region, independently
                # of the derivative used in the inverse uptake calibration.
                avg=quad(lambda u:u*np.sinh(lam*u)/np.sinh(lam),0,1,epsabs=1e-13)[0]
                q=4*np.pi*a*dt[i]*k[i]*boundary*avg
                errors.append(abs(q-rates[i])/rates[i])
            else:
                assert rates[i]==0
            if s.outside_shell:
                surface=profile(s,rates,[1.])[0][0,i]*m[i]
                exterior=4*np.pi*R*D_OUT[i]*(m[i]-surface)
                assert abs(exterior-rates[i])<1e-26
    audit=[]
    refs=[r for r in x["dynamic"] if r["id"]==x["named"]["upper_central"] and r["r_R"]<=.4]
    drained=[r for r in x["dynamic"] if r["drained_time"] is not None]
    if drained:
        refs += [drained[0]]
    for r in refs:
        row=x["scenarios"][r["id"]]
        s=Scenario(**{k:row[k] for k in Scenario.__dataclass_fields__})
        p=replace(lib.Contact(),radius=r["r_R"],pump_exponent=r["pump_exponent"])
        clock,f=timeline(s,481)
        b=transient(lib,p,clock,f[:,np.where(RADII==r["r_R"])[0][0],:],"BDF",.075)
        for key in ("open_time","water_start","inflation_time","drained_time","final_volume"):
            assert (r[key] is None)==(b[key] is None),(r,key,b)
            if r[key] is not None:
                audit.append(abs(r[key]-b[key]))
        if r["water_start"] is not None: assert r["open_time"]<=r["water_start"]
    assert max(errors)<1e-9
    assert max(audit)<2e-5
    budget=max(row["max_budget_error"] for row in x["dynamic"])
    assert budget<1e-8
    data=dict(passed=True,results_sha256=sha(HERE/"results.json"),
        max_flux_calibration_relative_error=max(errors),clock_cases=len(refs),max_solver_disagreement=max(audit),
        max_fluid_budget_error=budget,transient_drainage_cases=len(drained))
    (HERE/"verification.json").write_text(json.dumps(data,indent=2)+"\n")


if __name__=="__main__":
    main()
