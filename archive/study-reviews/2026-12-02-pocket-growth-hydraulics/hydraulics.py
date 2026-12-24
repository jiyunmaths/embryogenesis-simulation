"""Two observed e2 pockets with the Stage 4a pressure and pumping laws."""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks import blastocyst_power_network as power
from shared import HERE, LOCK, PREVIOUS, digest, save, verify_lock

TIMES = np.array([0., 2.5, 5., 30., 60.])
CLOCKS = {"stage5": 240/36, "earlier": 10.}
PARAMETERS = {
    "passive": ([0., 0.], [1., 1.]),
    "uniform": ([1., 1.], [1., 1.]),
    **{f"pump_B_{m}": ([1., m], [1., 1.]) for m in (2, 4, 8, 16)},
    **{f"tension_B_{m}": ([1., 1.], [1., m]) for m in (.85, .70, .55, .38)},
    "pump_A_4": ([4., 1.], [1., 1.]),
    "tension_A_0.55": ([1., 1.], [.55, 1.]),
}


def observations():
    table = json.loads((PREVIOUS/"within_burst.json").read_text())
    primary = json.loads((PREVIOUS/"results.json").read_text())
    start = next(i for i,r in enumerate(table["frames"]) if r["clock"]=="08:35:13")
    frames = table["frames"][start:]
    assert [r["clock"] for r in frames] == ["08:35:13","08:37:43","08:40:13","09:05:13","09:35:13"]
    by_threshold = {}
    for key,group in table["tracking"].items():
        ranks = [1,2]
        obs = []
        for n,row in enumerate(frames):
            if n:
                edges = group["tissue"]["edges"][start+n-1]["pairs"]
                mapping = {p["i"]:p["j"] for p in edges if p["unique"]}
                ranks = [mapping[i] for i in ranks]
            obs.append([row["volumes_pL"][key][i-1] for i in ranks])
        by_threshold[key]=obs
    initial = next(r for r in primary["frames"] if r["clock"]==frames[0]["clock"])["pockets"]["1.8"]
    dist=np.linalg.norm(np.subtract(initial[0]["center_um"],initial[1]["center_um"]))
    return by_threshold,dist


def conductances(clock, aspect):
    values = {}
    for nm in (20,50,100):
        for name,ratio in (("image",aspect),("wide",1.)):
            si=ratio*(nm*1e-9)**3/(12*.001)
            values[f"{name}_{nm}nm"]=si*50*(clock*60)/1e-15
    values.update(disconnected=0., earlier_pi=np.pi, two_ports=power.G_PORT/2)
    return values


def integrate(y0, g, coeffs, clock, method):
    pumping=power.J_PUMP*np.asarray(coeffs[0])
    gamma=2*np.asarray(coeffs[1])
    def rhs(t,y):
        p,_,active,_=power.pv_laws(y[:2],gamma)
        sources=active*pumping
        q=g*(p[0]-p[1])
        return [sources[0]-q, sources[1]+q, sources[0], sources[1]]
    def event(t,y):
        return y[1]-y[0]
    fine=method=="Radau"
    sol=solve_ivp(rhs,(0.,60/clock),[*y0,0.,0.],method=method,
                  rtol=1e-9 if fine else 1e-8,atol=1e-11 if fine else 1e-10,
                  events=event,max_step=.4,dense_output=True)
    assert sol.success, sol.message
    sample=sol.sol(TIMES/clock)
    # Also check positivity and water at every accepted solver step.
    mass_error=np.max(np.abs(sol.y[:2].sum(axis=0)-sum(y0)-sol.y[2:].sum(axis=0)))
    assert mass_error<1e-7 and min(sol.y[:2].ravel())>0
    events=[v*clock for v in sol.t_events[0]]
    return sample[:2].T, events, float(mass_error), sample[2:,-1].tolist()


def score(vols,events,obs,lo,hi):
    timing=bool(events and 5<events[0]<=30 and all(t>60 for t in events[1:]) and
                all(vols[:3,0]>vols[:3,1]) and all(vols[3:,1]>vols[3:,0]) and all(vols[:,0]>=.25))
    inside=(vols[1:]>=lo[1:]) & (vols[1:]<=hi[1:])
    return dict(timing=timing, all_volumes=bool(inside.all()), within_bands=int(inside.sum()),
                per_readout_inside=inside.tolist(), mae_pL=float(np.abs(vols[1:]-obs[1:]).mean()))


def run():
    verify_lock()
    measurements,separation=observations()
    obs=np.array(measurements["1.8"])
    lo=np.min(list(measurements.values()),axis=0)
    hi=np.max(list(measurements.values()),axis=0)
    start=obs[0]
    diameter=2*np.cbrt(3000*min(start)/(4*np.pi))
    aspect=diameter/separation
    records=[]
    for name,clock in CLOCKS.items():
        for geometry,g in conductances(clock,aspect).items():
            for arm,coef in PARAMETERS.items():
                vols,events,water,pumped=integrate(start,g,coef,clock,"Radau")
                other,ev,err,_=integrate(start,g,coef,clock,"BDF")
                s=score(vols,events,obs,lo,hi)
                alt=score(other,ev,obs,lo,hi)
                discord=np.max(np.abs(other-vols))
                event_error=max((abs(a-b) for a,b in zip(events,ev)),default=0.)
                assert discord<1e-4 and len(ev)==len(events) and event_error<1e-4
                assert (s["timing"],s["per_readout_inside"])==(alt["timing"],alt["per_readout_inside"])
                if arm in ("passive","uniform"):
                    assert not events
                if arm=="passive":
                    assert max(abs(vols.sum(axis=1)-sum(start)))<1e-7
                records.append(dict(clock=name,geometry=geometry,conductance=g,arm=arm,
                                    values=vols.tolist(),crossings_min=events,pumped_pL=pumped,**s,
                                    solver_diff_pL=discord,solver_diff_min=event_error,budget_error_pL=max(water,err)))
    save("hydraulics.json",dict(protocol_sha256=LOCK,producer=digest(HERE/"hydraulics.py"),
        hydraulic_laws=digest(Path(power.__file__)), measured_sha256=digest(PREVIOUS/"within_burst.json"),
        primary_images_sha256=digest(PREVIOUS/"results.json"), clock_min=CLOCKS, time_min=TIMES.tolist(),
        start_centroid_distance_um=separation, assumed_width_um=diameter, width_length_ratio=aspect,
        measurements=measurements, low=lo.tolist(), high=hi.tolist(), arms=PARAMETERS, simulations=records))


if __name__=="__main__":
    run()
