"""Matched frozen and one-way contact replays with an audited slit-transfer ledger."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import fields
import inspect
import json
from unittest.mock import patch

import numpy as np

from prepare import HERE, SEEDS, load

ANGLES = (35, 40, 45)
SLACK = (.50, .65, .80)
END = 36.
WIDTH, AREA, CLEARANCE = .002, 1e-6, .01
MIN_TRANSFER = 1e-5
MIN_DURATION = .25


def params(model, geometry, angle, slack):
    geometry.THETA = np.deg2rad(angle)
    geometry.CAP_HEIGHT = np.tan(geometry.THETA / 2)
    u = geometry.CAP_HEIGHT
    geometry.CAP_COEFF = np.pi*u*(3 + u*u) / 3.
    if slack != .80:
        def press(v, rho):
            gamma = 45 * (.025 + model.FILM)**(4/3)
            local = (.25 + 1.5*v + gamma*(1. + .22*rho)
                     *((v + model.FILM)**(-1/3) - model.FILM**(-1/3)))
            return np.maximum(0., local + 30.*max(v.sum() - slack, 0.))
        model.local_pressure = press


def snapshots(geometry, seed):
    stream = []
    with np.load(HERE / f"checkpoint_{seed}.npz") as data:
        for i, (t, dt, seal) in enumerate(data["epochs"]):
            tag = f"{i:03d}:"
            values = {field.name: data[tag+field.name] for field in fields(geometry.Contacts)}
            values["pairs"] = list(map(tuple, values["pairs"].tolist()))
            values["dry_volume"] = float(values["dry_volume"])
            g = geometry.Contacts(**values)
            # The supporting plane clearance depends on the cap shape, even
            # when the contact and outer envelope coordinates stay fixed.
            cos = abs(g.normals @ data[tag+"outer_normals"].T)
            sphere = (1 + geometry.CAP_HEIGHT**2)/(2*geometry.CAP_HEIGHT)
            shift = sphere - geometry.CAP_HEIGHT
            g.outer_slope = np.where(cos >= shift/sphere, sphere - shift*cos, np.sqrt(np.maximum(0.,1-cos**2)))
            cells = {k: data[tag+k] for k in ("fluid","stress","supply","load","rho")}
            stream.append(dict(t=float(t), dt=float(dt), seal=float(seal), g=g, **cells))
    return stream


class SlitLedger:
    def __init__(self, model):
        self.model = model
        self.running = {}
        self.episodes = []
        self.max_width = 0.
        self.max_area = 0.
        self.max_simultaneous = 0
        self.best_gap = None
        self.boundary_crossing = 0
        self.min_clearance = None
        self.gross_total = 0.

    def step(self, frame, g, v, width, area, slit, t, step):
        var = frame.f_locals
        v_source = v[var["source"]]
        slip = abs(var["force"]) * var["active"][var["receiver"]] * v_source/(v_source+self.model.FILM)
        ordinary = .08*self.model.ref.SLIT_CONDUCTANCE_SCALE*g.length/.1
        all_flow = (ordinary+slit)*slip
        discharge = np.bincount(var["source"], all_flow, minlength=len(v)) + np.maximum(-var["bath"],0.) + var["leak"]
        limit = np.minimum(1.,v/np.maximum(step*discharge,1e-30))
        signed = np.copysign(slit*slip*limit[var["source"]],var["force"])
        self.gross_total += float(np.sum(abs(signed))*step)
        wet = v >= self.model.WET
        wet_edges = wet[g.edge].all(axis=1)
        radii = g.radius(v)
        if wet_edges.any():
            pair_r = radii[g.edge[wet_edges]]
            offset = g.d[wet_edges]
            half = np.sqrt(np.maximum(0., pair_r**2-offset**2))
            high = np.minimum(g.length[wet_edges], np.min(g.z[wet_edges]+half,axis=1))
            low = np.maximum(0., np.max(g.z[wet_edges]-half,axis=1))
            margin = np.minimum(np.min(pair_r-offset,axis=1),high-low).max()
            self.best_gap = max(float(margin), self.best_gap) if self.best_gap is not None else float(margin)
        safe = var["clearance"]
        self.boundary_crossing = max(self.boundary_crossing, int(np.sum(wet & (safe <= 0.))))
        if wet.any():
            self.min_clearance = min(self.min_clearance if self.min_clearance is not None else np.inf,
                                     float(safe[wet].min()))
        self.max_width = max(self.max_width, float(width.max(initial=0.)))
        self.max_area = max(self.max_area, float(area.max(initial=0.)))
        seen = set()
        take = (width >= WIDTH) & (area >= AREA) & (safe[g.edge].min(axis=1) >= CLEARANCE)
        self.max_simultaneous = max(self.max_simultaneous, int(take.sum()))
        for e in np.flatnonzero(take):
            i,j = g.edge[e]
            pair = (g.pairs[i], g.pairs[j])
            key = tuple(sorted(pair))
            flux = float(signed[e])*step
            if pair != key:
                flux *= -1.
            volume = (float(v[i]),float(v[j])) if pair==key else (float(v[j]),float(v[i]))
            if key not in self.running:
                self.running[key] = dict(contacts=key, start=t, end=t, gross=0., net=0., initial_water=volume,
                                         last_water=volume, minimum_clearance=float(min(safe[i],safe[j])))
            current = self.running[key]
            current["end"] = t+step
            current["gross"] += abs(flux)
            current["net"] += flux
            current["last_water"] = volume
            current["minimum_clearance"] = min(current["minimum_clearance"], float(min(safe[i],safe[j])))
            seen.add(key)
        for key in self.running.keys()-seen:
            self.episodes.append(self.running.pop(key))
        return float(limit[discharge>0].min(initial=1.))

    def finish(self, final_vol):
        self.episodes.extend(self.running.values())
        self.running.clear()
        self.episodes.sort(key=lambda x: (x["start"], x["contacts"]))
        for ep in self.episodes:
            ep["duration"] = ep["end"]-ep["start"]
            donor = 0 if ep["net"]>=0. else 1
            ep["receiver"] = ep["contacts"][1-donor]
            ep["receiver_terminal_water"] = final_vol.get(ep["receiver"])
            ep["measurable"] = ep["duration"]>=MIN_DURATION-1e-9 and ep["gross"]>=MIN_TRANSFER
        return self.episodes


def observe_hydraulic(model, g, v, stress, row, step, t, dt, ledger):
    base = g.apertures
    k = 0
    limits = []

    def observed(volume):
        nonlocal k
        width, area, slit = base(volume)
        limits.append(ledger.step(inspect.currentframe().f_back, g, volume, width, area, slit, t+k*step,step))
        k += 1
        return width, area, slit

    with patch.object(g, "apertures", observed):
        state, stress, budget, limiter, crossing = model.hydraulic(
            g,v,stress,row["supply"],row["load"],row["rho"],row["seal"],dt,step,model.ARMS["full"])
    assert k == round(dt/step)
    np.testing.assert_allclose(min(limits), limiter, atol=1e-14)
    assert crossing <= ledger.boundary_crossing
    return state, stress, budget, limiter, crossing


def run(model, geom, seed, angle, slack, phase, small, stream):
    ordered = stream if phase=="replay" else [next(x for x in stream if x["t"]==float(phase))]
    row = ordered[0]
    g = row["g"]
    state = np.zeros_like(row["fluid"]) if phase=="replay" else row["fluid"].copy()
    stress = row["stress"].copy()
    start = state.sum(axis=0)
    lost = np.zeros(2)
    budget = np.zeros(2)
    max_error = np.zeros(2)
    ledger = SlitLedger(model)
    time_rows = []
    prev_wet,prev_links = set(),set()
    for k,item in enumerate(ordered):
        current = item["g"]
        if g is not current:
            state, drop = geom.remap(g,current,state)
            lost += drop
            nearest = ((current.xyz[:,None,:]-g.xyz[None,:,:])**2).sum(axis=2).argmin(axis=1)
            stress = stress[nearest]
            g = current
        t = item["t"]
        horizon = item["dt"] if phase=="replay" else END-t
        stops = np.linspace(t,t+horizon,1+max(1,round(horizon/.5)))
        for a,b in zip(stops[:-1],stops[1:]):
            state, stress, report, _, _ = observe_hydraulic(model,g,state,stress,item,small,float(a),float(b-a),ledger)
            budget += report
            max_error = np.maximum(max_error,abs(state.sum(axis=0)+lost-start-budget))
            data,prev_wet,prev_links = model.pocket_readout(g,state,prev_wet,prev_links)
            time_rows.append(dict(t=float(b),**data))
    if max(max_error)>1e-8:
        raise ValueError(("Water or salt budget",max_error.tolist()))
    episodes = ledger.finish(dict(zip(g.pairs,state[:,0].tolist())))
    final = time_rows[-1]
    lead = {tuple(p) for p in final["lead"]}
    tail = [f for f in time_rows if f["t"]>=float(END-5)]
    sources = [{tuple(name) for name in f["lead"]} for f in tail]
    persistent = bool(len(lead)>=2 and not ledger.boundary_crossing
                      and any(set(map(tuple,ep["contacts"]))<=lead for ep in episodes if ep["measurable"])
                      and all(f["share"]>=.8 and f["lead_clearance"]>=CLEARANCE for f in tail)
                      and all(a & b for a,b in zip(sources[:-1],sources[1:])))
    qualifying = any(ep["measurable"] for ep in episodes) and not ledger.boundary_crossing
    return dict(seed=seed,angle=angle,slack=slack,phase=phase,dt=small,
                qualifies=qualifying,persistent=persistent,boundary=ledger.boundary_crossing,
                min_clearance=ledger.min_clearance,max_width=ledger.max_width,max_area=ledger.max_area,
                best_footprint_margin=ledger.best_gap,max_enclosed_connections=ledger.max_simultaneous,
                gross_all_slits=ledger.gross_total,episodes=episodes,
                total_water=final["water"],wet=final["wet"],pools=final["pools"],largest=final["share"],
                max_budget_error=max_error.tolist(),loss=lost.tolist(),snapshots=time_rows)


def job(spec):
    seed,angle,slack,small = spec
    model,geom = load()
    params(model,geom,angle,slack)
    stream = snapshots(geom,seed)
    report = [run(model,geom,seed,angle,slack,phase,small,stream) for phase in ("18","24","replay")]
    print(seed,angle,slack,small,[(x["phase"],x["qualifies"],x["boundary"],
                                 len(x["episodes"]),round(x["gross_all_slits"],8)) for x in report],flush=True)
    return report


def save(path, value):
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")


def primary():
    keys = [(seed,angle,slack,.025) for seed in SEEDS for angle in ANGLES for slack in SLACK]
    with ProcessPoolExecutor(max_workers=6) as pool:
        groups = list(pool.map(job,keys))
    results = [r for group in groups for r in group]
    assert len(results)==54
    save(HERE/"screen_primary.json",results)
    return results


def refine(results):
    positive = {(r["angle"],r["slack"]) for r in results if r["qualifies"]}
    positive.add((45,.8))
    keys = [(seed,angle,slack,.0125) for seed in SEEDS for angle,slack in sorted(positive)]
    with ProcessPoolExecutor(max_workers=6) as pool:
        groups = list(pool.map(job,keys))
    fine = [r for group in groups for r in group]
    save(HERE/"screen_refined.json",fine)
    return fine


def nominate(coarse, fine):
    known = {(r["seed"],r["angle"],r["slack"],r["phase"]):r for r in coarse}
    matches = [r for r in fine if r["qualifies"] and known[r["seed"],r["angle"],r["slack"],r["phase"]]["qualifies"]]
    rankings = []
    for angle in ANGLES:
        for slack in SLACK:
            subset = [r for r in matches if (r["angle"],r["slack"]) == (angle,slack)]
            rankings.append(dict(angle=angle,slack=slack,matched_histories=len({r["seed"] for r in subset}),
                                 matched_branches=len(subset),
                                 max_gross=max((e["gross"] for r in subset for e in r["episodes"] if e["measurable"]),
                                               default=0.)))
    ranks = sorted(rankings,key=lambda r:(-r["matched_histories"],-r["matched_branches"],-r["max_gross"],
                                          abs(45-r["angle"]),abs(.8-r["slack"])))
    selected = [r for r in ranks if r["matched_branches"] and (r["angle"],r["slack"])!=(45,.8)][:2]
    save(HERE/"selection.json",dict(rankings=ranks,selected=selected))


def main():
    coarse = primary()
    fine = refine(coarse)
    nominate(coarse,fine)


if __name__ == "__main__":
    main()
