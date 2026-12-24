"""Check transport against the analytic sphere and verify matched controls."""
import csv
import json

import numpy as np

from run import HERE, LOCK, Grid, geometry, sha, source


def sphere(h):
    radius=20.
    a=np.arange(-radius-2*h,radius+3*h,h)
    r=np.sqrt(sum(q*q for q in np.meshgrid(a,a,a,indexing="ij")))
    inside=r<=radius
    grid=Grid(inside,np.zeros_like(inside),h,radius)
    solution,budget=grid.solve(3.)
    s=r[inside]/radius
    x=np.sqrt(3.)
    exact=np.ones_like(s)*(x/np.sinh(x))
    nonzero=s>0
    exact[nonzero]=np.sinh(x*s[nonzero])/(s[nonzero]*np.sinh(x))
    return dict(h=h,rms=float(np.sqrt(np.mean((solution-exact)**2))),
                center_error=float(abs(solution[np.argmin(s)]-x/np.sinh(x))),
                budget=budget["budget_error"])


def main():
    result=json.loads((HERE/"results.json").read_text())
    assert sha(HERE/"protocol.md")==LOCK==result["protocol_sha256"]
    assert sha(HERE/"scores.csv")==result["score_sha256"]
    assert sha(HERE/"run.py")==result["producer_sha256"]
    with (HERE/"scores.csv").open() as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==result["rows"]
    ledger=max(float(r[key]) for r in rows for key in ("solid_budget_error","inert_budget_error","cavity_budget_error"))
    assert ledger<8e-7
    sphere_results=[sphere(h) for h in (2.,1.,.5)]
    assert sphere_results[-1]["rms"]<sphere_results[0]["rms"] and sphere_results[-1]["rms"]<.007
    frame,labels,im,prior,_=source()
    env,clear=prior.shell(im,2.)
    assert clear
    grid,_=geometry(frame,env,labels["1.8"][2]==1,1.5)
    neutral,_=grid.solve(0.,ratio=10.,permeability=.3,outer=1.,fill="cavity")
    assert np.max(abs(neutral-1))<1e-12
    a,_=grid.solve(.3,fill="inert")
    b,_=grid.solve(.3,ratio=1.,fill="cavity")
    assert np.max(abs(a-b))<1e-12
    near=grid.probes["near"]
    tolerance_differences={}
    for name,g,p in (("oxygen",1.5,np.inf),("limited_glucose",3.,.3)):
        usual,_=grid.solve(.3,ratio=g,permeability=p,fill="cavity")
        tight,_=grid.solve(.3,ratio=g,permeability=p,fill="cavity",tol=2e-13)
        tolerance_differences[name]=float(np.max(abs(usual-tight)))
        assert tolerance_differences[name]<1e-6
        key="transparent" if np.isinf(p) else str(p)
        row=next(r for r in rows if r["h_um"]=="1.5" and r["cavity_threshold"]=="1.8" and
                 r["cortex_threshold"]=="2.0" and r["da"]=="0.3" and r["outer_P"]=="transparent" and
                 float(r["ratio"])==g and r["P"]==key and r["species"]==("oxygen" if np.isinf(p) else "glucose"))
        assert abs(tight[near].mean()-float(row["cavity_near_mean"]))<1e-7
    checks=dict(passed=True,analytic_sphere=sphere_results,max_relative_budget=ledger,
                uniform_control_max_error=float(np.max(abs(neutral-1))),
                matched_inert_max_error=float(np.max(abs(a-b))),tight_tolerance_max_errors=tolerance_differences)
    (HERE/"verification.json").write_text(json.dumps(checks,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
