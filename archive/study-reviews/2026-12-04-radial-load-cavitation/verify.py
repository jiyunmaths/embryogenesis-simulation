"""Independent checks on load windows and radial ordering."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from run import HERE,PRE,LOCK,digest,prior,contacts,transport,local_load


def main():
    model=prior();lib=model.pilot();p=lib.Contact()
    dest=json.loads((HERE/"results.json").read_text())
    sr=json.loads((PRE/"results.json").read_text())
    assert dest["protocol_sha256"]==LOCK and dest["producer_sha256"]==digest(HERE/"run.py")
    with (HERE/"load_windows.csv").open() as f: windows=list(csv.DictReader(f))
    assert len(windows)==dest["window_rows"]==432*6
    errors=[]
    for w in windows[::19]:
        scenario=contacts(model,sr["scenarios"][int(w["id"])])
        x=[float(w["r_R"])]
        a,b=scenario.flux_endpoints()
        hi=1-.85*lib.deficit(model.profile(scenario,a,x)[0][0],p)
        lo=1-.85*lib.deficit(model.profile(scenario,b,x)[0][0],p)
        errors.extend((abs(hi-float(w["upper_load"])),abs(lo-float(w["lower_load"]))))
        assert hi>=lo-1e-12

    with (HERE/"amplitude_screen.csv").open() as f: scores=list(csv.DictReader(f))
    for case in dest["summary"]:
        same=[r for r in scores if r["transport"]==case["transport"] and r["load"]==case["load"]]
        assert all(sum(r["status"]==key for r in same)==count for key,count in case["primary"]["counts"].items())
    for key,j in sr["named"].items():
        s=contacts(model,sr["scenarios"][j])
        q0,q1=s.flux_endpoints()
        radii,t,st,_,_=transport(model,s,p,96,.01)
        for i in (0,40,65,70,95):
            r=[radii[i]]
            def rhs(t,y):
                f=q0+np.clip((t-2)/10,0,1)*(q1-q0)
                return [(lib.deficit(model.profile(s,f,r)[0][0],p)-y[0])/p.stress_time]
            a=solve_ivp(rhs,(2,30),[st[0,i]],rtol=1e-10,atol=1e-12,max_step=.05,dense_output=True)
            assert a.success
            errors.append(float(np.max(abs(a.sol(t[::13])[0]-st[::13,i]))))
        flat=next(r for r in scores if r["transport"]==key and r["load"]=="linear" and float(r["amplitude"])==0.)
        orig=[r for r in sr["dynamic"] if r["id"]==j and r["open_time"] is not None]
        if orig:
            first=min(r["open_time"] for r in orig)
            assert flat["status"]=="inner_first" and float(flat["first_radius"])==0
            assert abs(float(flat["time"])-first)<.002
        else:
            assert flat["status"]=="closed"
    error=max(errors)
    assert error<2e-5
    v=dict(passed=True,window_rows=len(windows),amplitude_rows=len(scores),
           stress_and_window_max_disagreement=error,dynamic_midpoints=len(dest["dynamic"]),
           largest_midpoint_clock_difference=max((d["audit_error"] for d in dest["dynamic"]),default=None),
           results_sha256=digest(HERE/"results.json"))
    (HERE/"verification.json").write_text(json.dumps(v,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
