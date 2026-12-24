"""Cross-check frozen costs, event times and separate flux budgets using the parent laws."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp, simpson
from scipy.optimize import brentq

from study import HERE, PREVIOUS, TRACK, OUT, digest, lock, write
sys.path.insert(0,str(PREVIOUS))
from benchmarks import blastocyst_power_network as power
from hydraulics import observations

def main():
    lock()
    raw=OUT/"predictions.json"
    sha=digest(raw)
    assert (OUT/"predictions.sha256").read_text().strip()==sha
    pred=json.loads(raw.read_text())
    measured,_=observations()
    assert measured==pred["measurements"]
    t=np.array(pred["times"]); y0=np.array(measured["1.8"][0])
    V=np.array(list(measured.values())); slopes=np.diff(V,axis=1)/np.diff(t)[None,:,None]
    vlo,vhi=V.min(axis=0),V.max(axis=0); slo,shi=slopes.min(axis=0),slopes.max(axis=0)
    for key in measured:
        reconstructed=np.array([[(row2[k]-row1[k])/(t[j+1]-t[j]) for k in (0,1)]
                                for j,(row1,row2) in enumerate(zip(measured[key],measured[key][1:]))])
        assert np.allclose(reconstructed,pred["rates"][key],rtol=0,atol=1e-12)
    checks=[]
    for r in pred["records"]:
        scale,pump,tension=r["params"]; arm=r["arm"]
        for key,clock in (("primary",pred["clock"]),("slow",10.)):
            def flux(v):
                p,_,area,_=power.pv_laws(v,np.array([2.,2*tension]))
                s=area*power.J_PUMP*np.array([1.,pump])/clock
                taper=v[0]/y0[0] if "taper" in arm else 1.
                g=pred["g0"]/pred["clock"]
                if arm.startswith("outlet"):
                    transfer=g*np.subtract(*p)
                    out=g*(scale-1)*taper*p[0]
                else:
                    transfer=g*scale*taper*np.subtract(*p)
                    out=0.
                return np.array([*s,transfer,out])
            def rhs(t,v):
                a,b,q,l=flux(v);return [a-q-l,b+q]
            sol=solve_ivp(rhs,(0.,65.),y0,method="DOP853",rtol=1e-11,atol=1e-12,dense_output=True,max_step=1.)
            assert sol.success and np.all(sol.y>0)
            time=np.linspace(0,60,1201)
            values=sol.sol(t).T
            diff=float(np.max(np.abs(values-r[key]["values"])))
            extra=sol.sol([35.,65.]).T
            assert np.allclose(extra,r[key]["prediction35_65"],rtol=0,atol=1e-6)
            dense=sol.sol(time).T
            integrals=simpson(np.array([flux(v) for v in dense]),x=time,axis=0)
            err=float(np.max(np.abs(integrals-r[key]["sources_A_B_transfer_outlet"])))
            change=values[-1]-y0
            assert np.allclose(change,[integrals[0]-integrals[2]-integrals[3],integrals[1]+integrals[2]],atol=1e-7)
            signs=dense[:,1]>dense[:,0]
            events=[brentq(lambda x:np.diff(sol.sol(x))[0],time[i],time[i+1]) for i in np.flatnonzero(signs[:-1]!=signs[1:])]
            assert np.allclose(events,[v for v in r[key]["events"] if v<=60],rtol=0,atol=1e-6)
            model_slope=np.diff(values,axis=0)/np.diff(t)[:,None]
            okvol=((vlo<=values)&(values<=vhi))[1:]
            okrate=((slo<=model_slope)&(model_slope<=shi))[2:]
            timing=bool(len(events)==1 and 5<events[0]<=30 and min(values[:,0])>=.25)
            assert r[key]["score"]["timing"]==timing
            assert r[key]["score"]["strict"]==bool(okvol.all() and okrate.all() and timing)
            assert err<1e-6 and diff<1e-6
            checks.append(dict(case=arm,cap=r["cap"],clock=key,vol_diff_pL=diff,integral_diff_pL=err))
    write(OUT/"audit.json",dict(forecast=sha,code=digest(HERE/"audit.py"),power_laws=digest(Path(power.__file__)),checks=checks))

if __name__=="__main__":
    main()
