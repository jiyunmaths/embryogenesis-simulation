"""Separate radial mechanical bias from a fixed-supply demand trigger."""
import csv
from dataclasses import replace
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/"2026-12-04-demand-driven-cavitation"
LOCK="e2781d4d125d2385c60266b9de54a7e9e05be7502293a29d431d5681770838e4"
FROZEN_RUN="7089f133c316856ed01a7f126d1ac6135697a19cb461cdb04140c499b5a0d0c4"
FROZEN_RESULTS="a9726ca57c6ed0855d717fe850bc12434c5c9c68107081163f925cd657101878"
WINDOW_RADII=np.array([0,.4,.65,.7,.77,.85])
PERIPHERAL=.65
PROFILES=("linear","quadratic","annular")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prior():
    assert digest(HERE/"protocol.md")==LOCK
    assert digest(PRE/"run.py")==FROZEN_RUN and digest(PRE/"results.json")==FROZEN_RESULTS
    spec=importlib.util.spec_from_file_location("fixed_supply",PRE/"run.py")
    model=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=model
    spec.loader.exec_module(model)
    return model


def stresses(c,p):
    ref=np.array([p.oxygen_reference,p.glucose_reference])
    return 1-np.prod(np.clip(c/ref,0.,1.),axis=-1)


def contacts(model,row):
    return model.Scenario(**{k:row[k] for k in model.Scenario.__dataclass_fields__})


def strength(stress,p):
    return p.adhesion*(1-p.sensitivity*stress)


def windows(model,cases,p):
    data=[]
    for row in cases:
        s=contacts(model,row)
        a,b=s.flux_endpoints()
        c0,_=model.profile(s,a,WINDOW_RADII)
        c1,_=model.profile(s,b,WINDOW_RADII)
        assert c0 is not None and c1 is not None
        low=strength(stresses(c1,p),p)
        high=strength(stresses(c0,p),p)
        assert np.all(high>=low-1e-13)
        for i,r in enumerate(WINDOW_RADII):
            data.append(dict(id=row["id"],uptake_radius=s.uptake_radius,oxygen_end_fmol_s=s.oxygen_end_fmol_s,
                r_R=r,lower_load=low[i],upper_load=high[i],width=high[i]-low[i],
                end_oxygen=c1[i,0],end_nutrient=c1[i,1]))
    return data


def shape(name,center):
    if name=="linear": return lambda r:r
    if name=="quadratic": return lambda r:r*r
    if name=="annular": return lambda r:np.exp(-.5*((r-center)/.12)**2)
    raise ValueError(name)


def local_load(name,r,gamma,center=.70,offset=0.,base=.78):
    f=shape(name,center)
    mean=quad(lambda r:3*r*r*f(r),0,1,epsabs=1e-12)[0]
    return base+offset+gamma*(f(r)-mean),mean


def transport(model,s,p,nr,dt):
    r=np.linspace(0,.95,nr)
    t=np.linspace(2,30,round(28/dt)+1)
    q0,q1=s.flux_endpoints()
    fields=np.array([model.profile(s,q0+min(1.,(v-2)/10)*(q1-q0),r)[0] for v in t[t<=12.]])
    assert fields.shape[1:]==(nr,2)
    deficiency=stresses(fields,p)
    full=np.concatenate((deficiency,np.repeat(deficiency[-1:],int(len(t)-len(fields)),axis=0)),axis=0)
    actual=np.empty_like(full)
    actual[0]=full[0]
    z=-np.expm1(-dt/p.stress_time)
    for i in range(1,len(t)):
        actual[i]=(1-z)*actual[i-1]+z*full[i-1]+(full[i]-full[i-1])*(1-p.stress_time*z/dt)
    return r,t,actual,fields[-1],fields[0]


def classify(load,r,t,actual,p):
    crit=(1-load/p.adhesion)/p.sensitivity
    if np.any(actual[0]>crit+1e-12):
        return dict(status="already_open",first_radius=None,time=0.,ties=[])
    eligible=np.flatnonzero(actual[-1]>crit+1e-12)
    if not len(eligible):
        return dict(status="closed",first_radius=None,time=None,ties=[])
    starts=np.full(len(r),np.inf)
    for j in eligible:
        # Only use the unique growing branch for time interpolation.
        js=np.searchsorted(actual[:,j],crit[j],side="right")
        assert js<=len(t)-1
        if js==0:
            starts[j]=t[0]
        else:
            starts[j]=np.interp(crit[j],actual[js-1:js+1,j],t[js-1:js+1])
    i=starts.argmin()
    ties=r[starts-starts[i]<=.01+1e-12].tolist()
    return dict(status="peripheral_first" if min(ties)>=PERIPHERAL-1e-12 else "inner_first",
                first_radius=float(r[i]),time=float(starts[i]),ties=ties)


def sweep(name,transport_result,p,step,center=.7,offset=0):
    r,t,actual,_,_=transport_result
    gammas=np.linspace(0,.45,round(.45/step)+1)
    out=[]
    for gamma in gammas:
        load,_=local_load(name,r,gamma,center,offset,p.prestress)
        out.append(dict(amplitude=float(gamma),**classify(load,r,t,actual,p)))
    return out


def summarize(rows):
    keys=("closed","already_open","inner_first","peripheral_first")
    groups={key:[r for r in rows if r["status"]==key] for key in keys}
    selected=groups["peripheral_first"]
    return dict(counts={key:len(v) for key,v in groups.items()},
                range=[selected[0]["amplitude"],selected[-1]["amplitude"]] if selected else None,
                radii=[min(r["first_radius"] for r in selected),max(r["first_radius"] for r in selected)] if selected else None)


def confirm(model,lib,p,s,name,gamma,r,center=.7):
    load,_=local_load(name,r,gamma,center,base=p.prestress)
    q=replace(p,prestress=float(load),pump_exponent=1.,radius=r)
    def solve(method,n,case):
        ts=np.linspace(2,12,n)
        a,b=case.flux_endpoints()
        x=np.array([model.profile(case,a+(b-a)*v,[r])[0][0] for v in np.linspace(0,1,n)])
        return model.transient(lib,q,ts,x,method,.15 if method=="Radau" else .075)
    a=solve("Radau",241,s);b=solve("BDF",481,s)
    diffs=[]
    for key in ("open_time","water_start","inflation_time","drained_time","final_volume"):
        assert (a[key] is None)==(b[key] is None)
        if a[key] is not None: diffs.append(abs(a[key]-b[key]))
    assert max(diffs)<3.e-5
    return a,max(diffs)


def main():
    model=prior()
    lib=model.pilot()
    p=lib.Contact()
    source=json.loads((PRE/"results.json").read_text())
    interval=windows(model,source["scenarios"],p)
    summary=[]
    tables=[]
    dynamic=[]
    for label,j in source["named"].items():
        s=contacts(model,source["scenarios"][j])
        coarse=transport(model,s,p,96,.01)
        fine=transport(model,s,p,191,.005)
        for name in PROFILES:
            primary=sweep(name,coarse,p,.001)
            finer=sweep(name,fine,p,.0005)
            tables.extend(dict(transport=label,load=name,**row) for row in primary)
            a,b=summarize(primary),summarize(finer)
            checks={}
            if b["range"] is not None:
                for center,offset in ((.67,0),(.73,0),(.7,-.005),(.7,.005)):
                    if name!="annular" and center!=.7: continue
                    checks[str((center,offset))]=summarize(sweep(name,fine,p,.0005,center,offset))
                select=[r for r in finer if r["status"]=="peripheral_first"]
                chosen=select[len(select)//2]
                rd=chosen["first_radius"];ga=chosen["amplitude"]
                result,diff=confirm(model,lib,p,s,name,ga,rd)
                r,t,stress,f,initial=fine
                load,avg=local_load(name,r,ga,base=p.prestress)
                assert abs(quad(lambda z:3*z*z*local_load(name,z,ga,base=p.prestress)[0],0,1)[0]-p.prestress)<1e-10
                assert result["open_time"] is not None and abs(result["open_time"]-chosen["time"])<.002
                assert np.all(load<=strength(stress[0],p)+1e-12)
                assert np.all(load<=p.adhesion+1e-12)
                v=[]
                for k,u in enumerate(r):
                    if load[k]<=strength(stress[-1,k],p): continue
                    pump=p.base_pump*np.prod(f[k]/initial[k])
                    steady=max(0.,(pump/p.solute_permeability-p.basal_pressure)/p.stiffness)
                    if steady>=lib.RESOLVED: v.append(float(u))
                const=classify(load,r,t,np.broadcast_to(stress[0],stress.shape),p)
                assert const["status"]=="closed"
                dynamic.append(dict(transport=label,load=name,amplitude=ga,first_radius=rd,
                    audit_error=diff,first_event_estimate=chosen["time"],possible_radii_with_steady_fluid=v,
                    max_load=float(max(load)),min_load=float(min(load)),radial_mean=p.prestress,
                    constant_demand=const["status"],uncoupled="closed",**result))
            summary.append(dict(transport=label,load=name,primary=a,finer=b,sensitivity=checks))
    for file,data in (("load_windows.csv",interval),("amplitude_screen.csv",tables)):
        with (HERE/file).open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
    obj=dict(protocol_sha256=LOCK,producer_sha256=digest(Path(__file__)),prior_sha256=FROZEN_RESULTS,
             window_rows=len(interval),summary=summary,dynamic=dynamic)
    (HERE/"results.json").write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
