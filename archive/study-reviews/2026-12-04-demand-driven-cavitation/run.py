"""Fixed external supply, prescribed whole-embryo uptake and passive hydraulics."""
import csv
import hashlib
import importlib.util
import itertools
import json
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
MODEL=HERE.parent/"2026-12-04-depletion-triggered-cavitation/run.py"
LOCK="3a0c004adcaf617c592e72ef4b507f13795177ee5bfe5f977b01707c99995606"
OLD_HASH="d184ccd56a10576788e6b67423f17fa105c91797fac8d941c602fe1433948072"
RADII=np.array([0.,.1,.25,.4,.55,.7,.85,.95])
R=40e-6
D_OUT=np.array([2.5e-9,.7e-9])
MORULA_O=1.38e-15


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pilot():
    assert sha(MODEL)==OLD_HASH
    spec=importlib.util.spec_from_file_location("adhesion_pilot",MODEL)
    lib=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=lib
    spec.loader.exec_module(lib)
    return lib


def conductance_parameter(x):
    if x<.001:
        return x*x*(1/3-x*x/45)
    return x/np.tanh(x)-1


@lru_cache(maxsize=50000)
def root_for_flux(ratio):
    if ratio<=0: return 0.
    return brentq(lambda x:conductance_parameter(x)-ratio,0.,ratio+1.1,xtol=4e-14)


@dataclass(frozen=True)
class Scenario:
    oxygen_uM: float=50.
    glucose_mM: float=.2
    diffusivity_factor: float=1.
    outside_shell: bool=False
    uptake_radius: float=1.
    oxygen_end_fmol_s: float=3.44
    glucose_end_pmol_h: float=3.5

    def media(self):
        # 1 µM = 0.001 mol/m³; 1 mM = 1 mol/m³.
        return np.array([self.oxygen_uM*1e-3,self.glucose_mM])

    def tissue_diffusion(self):
        return self.diffusivity_factor*np.array([1.e-9,.5e-9])

    def flux_endpoints(self):
        return (np.array([MORULA_O, .5e-12/3600 if self.glucose_end_pmol_h else 0.]),
                np.array([max(MORULA_O,self.oxygen_end_fmol_s*1e-15),self.glucose_end_pmol_h*1e-12/3600]))


def resistance(s):
    tissue=(1/s.uptake_radius-1)/(4*np.pi*R*s.tissue_diffusion())
    outside=1/(4*np.pi*R*D_OUT) if s.outside_shell else np.zeros(2)
    return tissue,outside


def profile(s,flux,points):
    """Exact first-order consumption in a sphere surrounded by inactive tissue."""
    medium=s.media()
    diff=s.tissue_diffusion()
    core=s.uptake_radius
    inside,outside=resistance(s)
    surface=medium-flux*outside
    edge=surface-flux*inside
    if np.any(edge<=0):
        return None,None
    root=np.array([root_for_flux(float(v)) for v in flux/(4*np.pi*R*core*diff*edge)])
    out=[]
    for r in points:
        if r>=core:
            local=surface-flux*(1/r-1)/(4*np.pi*R*diff)
        else:
            u=r/core
            factor=np.ones_like(root)
            nz=root>0
            z=root[nz]
            denominator=-np.expm1(-2*z)
            if u==0:
                factor[nz]=2*z*np.exp(-z)/denominator
            else:
                factor[nz]=np.exp(-z*(1-u))*(-np.expm1(-2*z*u))/(u*denominator)
            local=edge*factor
        out.append(local/medium)
    parameter=np.zeros(2)
    for i,x in enumerate(root):
        parameter[i]=x*x
    return np.array(out),parameter


def margin(lib,p,c):
    return lib.opening_margin(lib.deficit(c,p),p)


def held_threshold(lib,p,scenario,r):
    _,rates=scenario.flux_endpoints()
    capacity_resistance=sum(resistance(scenario))[0]
    ceiling=scenario.media()[0]/capacity_resistance if capacity_resistance>0 else np.inf
    def residual(fmol):
        c,_=profile(scenario,np.array([fmol*1e-15,rates[1]]),[r])
        assert c is not None
        return margin(lib,p,c[0])
    hi=min(1e3,ceiling*1e15*(1-1e-10))
    if residual(0)>0: return 0.
    if residual(hi)<=0: return None
    return float(brentq(residual,0,hi,xtol=1e-10))


def timeline(s,n):
    start,finish=s.flux_endpoints()
    clock=np.linspace(2,12,n)
    fields=np.array([profile(s,start+a*(finish-start),RADII)[0] for a in np.linspace(0,1,n)])
    assert fields.shape==(n,len(RADII),2)
    return clock,fields


def transient(lib,p,clock,fields,method,step):
    spline=PchipInterpolator(clock,fields,axis=0)
    start=fields[0]
    resource=lambda t:spline(np.clip(t,clock[0],clock[-1]))
    source=lambda t:p.base_pump*float(np.prod(resource(t)/start))**p.pump_exponent
    final_stress=lib.deficit(fields[-1],p)
    before=lib.deficit(start,p)
    threshold=lambda t,state:lib.opening_margin(state[0],p)
    threshold.terminal=True
    threshold.direction=1
    numerics=dict(method=method,max_step=step,rtol=2e-9 if method=="Radau" else 8e-10,atol=2e-11)
    final_pump=source(lib.END)
    result=dict(open_time=None,water_start=None,inflation_time=None,drained_time=None,final_volume=0.,peak_volume=0.,max_budget_error=0.,
                initial_stress=before,final_stress=final_stress,final_pump=final_pump,final_osmotic_head=final_pump/p.solute_permeability,
                final_concentrations=fields[-1].tolist())
    if margin(lib,p,fields[-1])<=1e-12: return result
    def stress_rhs(t,state):
        return [(lib.deficit(resource(t),p)-state[0])/p.stress_time]
    if lib.opening_margin(before,p)>1e-12:
        opening=0.
    else:
        sol=solve_ivp(stress_rhs,(0.,lib.END),[before],events=threshold,**numerics)
        assert sol.success
        if not len(sol.t_events[0]): return result
        opening=float(sol.t_events[0][0])
    result["open_time"]=opening
    init=[0.,p.film_volume*p.bath_solute,0.,0.,0.,0.]
    def fluxes(t,y):
        q,l,e,c=lib.water_flux(y[0],y[1],p)
        secretion=source(t)
        loss=p.solute_permeability*e+c*l
        return q,l,secretion,loss
    def dry_rhs(t,y):
        _,_,add,loss=fluxes(t,y)
        return [0.,add-loss,0.,0.,add,loss]
    def entering(t,y):
        return fluxes(t,y)[0]
    entering.direction=1
    entering.terminal=True
    def wet_rhs(t,y):
        q,l,add,loss=fluxes(t,y)
        return [q-l,add-loss,q,l,add,loss]

    def inflated(t,y):
        return y[0]-lib.RESOLVED
    inflated.direction=1
    states=[]
    t0=opening
    state=np.array(init)
    mode="dry"
    for _ in range(20):
        if mode=="dry":
            seg=solve_ivp(dry_rhs,(t0,lib.END),state,events=entering,**numerics)
            event=0
        else:
            def drained(t,y):
                # A wet interval begins at V=0. Exclude that starting root.
                return max(1.e-16,y[0]) if t<=t0+1.e-8 else y[0]
            drained.terminal=True
            drained.direction=-1
            seg=solve_ivp(wet_rhs,(t0,lib.END),state,events=(inflated,drained),**numerics)
            event=1
            if len(seg.t_events[0]) and result["inflation_time"] is None:
                result["inflation_time"]=float(seg.t_events[0][0])
        assert seg.success
        states.append(seg.y)
        if not len(seg.t_events[event]):
            break
        end_time=float(seg.t_events[event][0])
        state=seg.y_events[event][0].copy()
        assert abs(state[0])<1.e-8
        state[0]=0.
        if mode=="dry":
            if result["water_start"] is None: result["water_start"]=end_time
            mode="wet"
        else:
            if result["drained_time"] is None: result["drained_time"]=end_time
            mode="dry"
            # At depletion-driven drainage the pump is already below the head
            # needed for a zero-volume pocket, and continues to decline.
            assert source(end_time)<p.solute_permeability*p.basal_pressure+1.e-9
        t0=end_time
        if mode=="dry":
            seg=solve_ivp(dry_rhs,(t0,lib.END),state,**numerics)
            assert seg.success
            states.append(seg.y)
            break
    else:
        raise RuntimeError("Unexpected series of wetting/drainage transitions")
    data=np.concatenate(states,axis=1)
    result["final_volume"]=float(data[0,-1])
    result["peak_volume"]=float(np.max(data[0]))
    assert np.min(data[0])>-2.e-9 and np.min(data[1])>0
    result["max_budget_error"]=float(max(np.max(abs(data[0]-data[2]+data[3])),
                                         np.max(abs(data[1]-init[1]-data[4]+data[5]))))
    return result


def main():
    assert sha(HERE/"protocol.md")==LOCK
    lib=pilot()
    p=lib.Contact()
    main_case=Scenario()
    strong=Scenario(oxygen_end_fmol_s=5.51,glucose_end_pmol_h=7.,diffusivity_factor=.7,outside_shell=True)
    designs=[Scenario(*vals) for vals in itertools.product((50.,200.),(.2,1.),(.7,1.,1.5),(False,True),(1.,.5),
                                                    (1.37,3.44,5.51),(0.,3.5,7.))]
    rows=[]
    selected=[]
    for i,s in enumerate(designs):
        start,end=s.flux_endpoints()
        a,k0=profile(s,start,RADII)
        b,k1=profile(s,end,RADII)
        row=dict(id=i,**asdict(s),supply_limited=b is None)
        if b is not None:
            assert a is not None and np.all(b<=a+1e-13)
            margins=np.array([margin(lib,p,x) for x in b])
            row.update(max_opening_margin=float(margins.max()),central_oxygen=float(b[0,0]),
                central_glucose=float(b[0,1]),max_eligible_radius=float(max(RADII[margins>0])) if np.any(margins>0) else None,
                threshold_eligible=int(np.sum(margins>0)),oxygen_da_core=float(k1[0]),glucose_da_core=float(k1[1]))
            if np.any(margins>0) or s in (main_case,strong,replace(main_case,uptake_radius=.5),replace(strong,uptake_radius=.5)):
                clock,fields=timeline(s,241)
                for j,r in enumerate(RADII):
                    for e in (0,1,2):
                        if margins[j]<=0 and s not in (main_case,strong,replace(main_case,uptake_radius=.5),replace(strong,uptake_radius=.5)):
                            continue
                        q=replace(p,radius=float(r),pump_exponent=e)
                        result=transient(lib,q,clock,fields[:,j,:],"Radau",.15)
                        selected.append(dict(id=i,r_R=float(r),pump_exponent=e,**result))
        rows.append(row)
    primary_labels={"primary":main_case,"upper_uniform":strong,"primary_central":replace(main_case,uptake_radius=.5),
                    "upper_central":replace(strong,uptake_radius=.5)}
    thresholds={}
    named={}
    for name,s in primary_labels.items():
        named[name]=next(r["id"] for r in rows if all(r[k]==v for k,v in asdict(s).items()))
        thresholds[name]=[held_threshold(lib,p,s,r) for r in RADII]
    positive,_=lib.solve(p,lib.SUPPLY["joint_moderate"])
    assert positive["open_time"] is not None and positive["final_volume"]>.2
    clock,fields=timeline(primary_labels["upper_central"],241)
    off=transient(lib,replace(p,sensitivity=0.),clock,fields[:,0,:],"Radau",.15)
    assert off["open_time"] is None
    with (HERE/"screen.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        w.writerows(rows)
    manifest=dict(protocol_sha256=LOCK,producer_sha256=sha(Path(__file__)),pilot_sha256=OLD_HASH,
         radii=RADII.tolist(),scenarios=rows,named=named,dynamic=selected,oxygen_thresholds_fmol_s=thresholds,
         bath_positive_control=positive,adhesion_off_control=off)
    (HERE/"results.json").write_text(json.dumps(manifest,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
