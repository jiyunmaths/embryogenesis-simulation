"""Resource-dependent adhesion with separate water and osmolyte budgets."""
from dataclasses import dataclass, replace
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
LOCK="abf05b86ea35f9c9e97140caaf16ff8812ba96d9a4ff0fbd2a78e76ea63dbd71"
END=30.
RESOLVED=.02
SUPPLY={"full":(1.,1.),"oxygen_only":(.56,1.),"glucose_only":(1.,.57),
        "joint_moderate":(.74,.74),"joint_severe":(.32,.32)}


@dataclass(frozen=True)
class Contact:
    radius: float=.7
    oxygen_damkohler: float=1.5
    glucose_damkohler: float=.6
    oxygen_reference: float=.8
    glucose_reference: float=.85
    stress_time: float=.8
    prestress: float=.78
    adhesion: float=1.
    sensitivity: float=.85
    film_volume: float=.025
    bath_solute: float=1.
    basal_pressure: float=.25
    stiffness: float=1.5
    water_permeability: float=1.2
    solute_permeability: float=1.
    base_pump: float=.6
    pump_exponent: float=0.
    seal_leak: float=0.


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sphere_concentration(radius,load):
    root=np.sqrt(load)
    if root==0: return 1.
    if radius==0: return root/np.sinh(root)
    return np.sinh(root*radius)/(radius*np.sinh(root))


def factors(p):
    return np.array([sphere_concentration(p.radius,a) for a in (p.oxygen_damkohler,p.glucose_damkohler)])


def deficit(local,p):
    ref=np.array([p.oxygen_reference,p.glucose_reference])
    shortfall=np.clip(1-local/ref,0.,1.)
    return float(1-np.prod(1-shortfall))


def opening_margin(stress,p):
    return p.prestress-p.adhesion*(1-p.sensitivity*stress)


def bath(t,supply):
    return 1+np.clip(t-2.,0.,1.)*(supply-1.)


def water_flux(volume,amount,p):
    effective_volume=max(volume,0.)+p.film_volume
    solute=amount/effective_volume
    excess=solute-p.bath_solute
    pressure=p.basal_pressure+p.stiffness*max(volume,0.)
    membrane_water=p.water_permeability*(excess-pressure)
    water_leak=p.seal_leak*max(volume,0.)
    return membrane_water,water_leak,excess,solute


def solve(p,supply,method="Radau",step=.15,rtol=2e-9,atol=2e-11):
    supply=np.asarray(supply)
    f=factors(p)
    def rhs_stress(t,state):
        return np.array([(deficit(bath(t,supply)*f,p)-state[0])/p.stress_time])
    def opens(t,state):
        return opening_margin(state[0],p)
    opens.terminal=True
    opens.direction=1
    stress0=deficit(f,p)
    open_time=None
    # The fixed downward supply ramp makes stress increase toward its final value.
    # At equality the stress approaches the opening threshold from below.
    if opening_margin(stress0,p)>1e-12:
        open_time=0.
    elif opening_margin(deficit(f*supply,p),p)>1e-12:
        pre=solve_ivp(rhs_stress,(0,END),[stress0],events=opens,method=method,
                      max_step=step,rtol=rtol,atol=atol)
        assert pre.success
        if pre.t_events[0].size: open_time=float(pre.t_events[0][0])
    t=np.linspace(0,END,301)
    pump=lambda time:p.base_pump*float(np.prod(bath(time,supply)))**p.pump_exponent
    vol=np.zeros_like(t)
    amount=np.full_like(t,p.film_volume*p.bath_solute)
    resolved_time=None
    worst_budget=0.
    incoming=leaked=secreted=solute_loss=0.
    water_start=None
    if open_time is not None:
        initial=np.array([0.,p.film_volume*p.bath_solute,0.,0.,0.,0.])
        def fluxes(time,state):
            water,leak,excess,c=water_flux(*state[:2],p)
            add=pump(time)
            loss=p.solute_permeability*excess+c*leak
            return water,leak,add,loss

        def wet_rhs(time,state):
            water,leak,add,loss=fluxes(time,state)
            return np.array([water-leak,add-loss,water,leak,add,loss])

        def dry_rhs(time,state):
            _,_,add,loss=fluxes(time,state)
            return np.array([0.,add-loss,0.,0.,add,loss])

        def water_enters(time,state):
            return water_flux(*state[:2],p)[0]
        water_enters.terminal=True
        water_enters.direction=1

        def resolved(time,state):
            return state[0]-RESOLVED
        resolved.direction=1

        # Integrate the dry-volume constraint as a separate phase and restart
        # at zero hydraulic head. This avoids a discontinuous clamp in the
        # implicit solvers' trial iterates at V=0.
        dry=solve_ivp(dry_rhs,(open_time,END),initial,events=water_enters,method=method,
                       max_step=step,rtol=rtol,atol=atol,dense_output=True)
        assert dry.success
        mask=t>=open_time
        y=np.empty((6,np.count_nonzero(mask)))
        tt=t[mask]
        if dry.t_events[0].size:
            water_start=float(dry.t_events[0][0])
            wet=solve_ivp(wet_rhs,(water_start,END),dry.y_events[0][0],events=resolved,
                          method=method,max_step=step,rtol=rtol,atol=atol,dense_output=True)
            assert wet.success
            dry_mask=tt<water_start
            if dry_mask.any(): y[:,dry_mask]=dry.sol(tt[dry_mask])
            y[:,~dry_mask]=wet.sol(tt[~dry_mask])
            if wet.t_events[0].size: resolved_time=float(wet.t_events[0][0])
        else:
            y[:]=dry.sol(tt)
        vol[mask],amount[mask]=y[:2]
        assert vol.min()>-2e-9 and amount.min()>0
        worst_budget=float(max(np.max(abs(y[0]-y[2]+y[3])),
                                np.max(abs(y[1]-initial[1]-y[4]+y[5]))))
        incoming,leaked,secreted,solute_loss=map(float,y[2:,-1])
    extrapolated=max(0.,(pump(END)/p.solute_permeability-p.basal_pressure)/p.stiffness)
    readouts=dict(open_time=open_time,water_start=water_start,inflation_time=resolved_time,final_volume=float(vol[-1]),
                 peak_volume=float(vol.max()),sealed_steady_volume=extrapolated,final_pump=pump(END),
                 final_stress=deficit(f*supply,p),local_oxygen=float(f[0]*supply[0]),local_glucose=float(f[1]*supply[1]),
                 cumulative_membrane_water=incoming,cumulative_seal_leak=leaked,
                 cumulative_osmolyte_secreted=secreted,cumulative_osmolyte_loss=solute_loss,budget_error=worst_budget)
    return readouts,dict(t=t.tolist(),v=vol.tolist(),solute=amount.tolist())


def regime(p,supply):
    supply=np.asarray(supply)
    sustained=deficit(supply*factors(p),p)
    if opening_margin(sustained,p)<=1e-12: return 0
    final=p.base_pump*float(np.prod(supply))**p.pump_exponent/p.solute_permeability
    return 2 if (final-p.basal_pressure)/p.stiffness>=RESOLVED else 1


def sites():
    g=(1+np.sqrt(5))/2
    pts=np.array([np.roll([0.,a,b*g],n) for n in range(3) for a in (-1,1) for b in (-1,1)])
    return pts/np.linalg.norm(pts,axis=1)[:,None]


def symmetry(p):
    direction=sites()
    f=factors(p)
    critical=brentq(lambda s:opening_margin(deficit(s*f,p),p),.55,.95)
    output=[]
    # For duplicate equal thresholds the full fluid trajectory is the same.
    for label,supply in (("moderate",.74),("near_threshold",critical)):
        for seed in (None,0,1,2,3,4,5,6,7):
            delta=np.zeros(len(direction))
            if seed is not None:
                rng=np.random.default_rng(seed)
                delta=rng.normal(0.,.005,len(direction))
                delta-=delta.mean()
            entries=[]
            for strength in np.unique(p.adhesion*(1+delta)):
                sc,_=solve(replace(p,adhesion=float(strength)),(supply,supply))
                entries.append((strength,sc))
            outcomes=[dict(adhesion=float(strength),**next(sc for u,sc in entries if strength==u))
                     for strength in p.adhesion*(1+delta)]
            volumes=np.array([row["final_volume"] for row in outcomes])
            times=[r["open_time"] if r["open_time"] is not None else np.inf for r in outcomes]
            finite=np.flatnonzero(np.isfinite(times))
            first=[] if not len(finite) else np.flatnonzero(np.isclose(times,np.min(times),atol=1e-7,rtol=0)).tolist()
            output.append(dict(scenario=label,seed=seed,supply=supply,opened=int(len(finite)),
                               resolved=int((volumes>=RESOLVED).sum()),first_contacts=first,largest_share=(
                                   float(max(volumes)/sum(volumes)) if sum(volumes)>0 else None), sites=outcomes))
    return dict(angular_coordinates=direction.tolist(),symmetric_threshold=float(critical),cases=output)


def main():
    assert digest(HERE/"protocol.md")==LOCK
    p=Contact()
    designs=[(name,replace(p,pump_exponent=e),supply) for name,supply in SUPPLY.items() for e in (0.,1.,2.)]
    designs.extend([("adhesion_uncoupled",replace(p,sensitivity=0),SUPPLY["joint_moderate"]),
                    ("pump_off",replace(p,base_pump=0),SUPPLY["joint_moderate"]),
                    ("prestress_above_healthy_threshold",replace(p,prestress=1.1),SUPPLY["full"]),
                    ("leaky_seal",replace(p,seal_leak=2.),SUPPLY["joint_moderate"])])
    outputs=[]
    trajectories={}
    for name,model,supply in designs:
        r,path=solve(model,supply)
        other,_=solve(model,supply,"BDF",step=.075,rtol=8e-10,atol=8e-12)
        diffs={}
        for key in ("open_time","water_start","inflation_time","final_volume"):
            assert (r[key] is None)==(other[key] is None)
            if r[key] is not None:
                diffs[key]=abs(r[key]-other[key])
                assert diffs[key]<2e-5
        assert max(r["budget_error"],other["budget_error"])<1e-8
        if model.seal_leak==0 and r["open_time"] is not None:
            assert abs(r["final_volume"]-r["sealed_steady_volume"])<.002
        outputs.append(dict(name=name,supply=supply,parameters=model.__dict__,audit=diffs,**r))
        trajectories[f"{name}_{model.pump_exponent:g}"]=path
    space=np.linspace(.25,1,61)
    grid={str(e):[[regime(replace(p,pump_exponent=e),(o,g)) for g in space] for o in space] for e in (0,1,2)}
    # The steady classification is checked against numerical interiors of all three regimes.
    for row in outputs[:15]:
        situation=regime(Contact(**row["parameters"]), row["supply"])
        solved=0 if row["open_time"] is None else (2 if row["final_volume"]>=RESOLVED else 1)
        assert situation==solved
    result=dict(protocol_sha256=LOCK,producer_sha256=digest(Path(__file__)),time_end=END,volume_readout=RESOLVED,
                conditions=outputs,trajectories=trajectories,supply=space.tolist(),steady_regimes=grid,symmetry=symmetry(p))
    (HERE/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
