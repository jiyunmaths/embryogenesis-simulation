"""Bidirectionally coupled zygote-to-tissue pilot with individual fluid pockets."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
import hashlib
import json
from math import expm1
import time

import numpy as np
from scipy.integrate import quad
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import cdist

from geometry import (HERE, R0, EYE, WET, APERTURE, AREA_GATE, VUNIT_FRACTION, envelope,
                      extract, load_reference, ref, remap)
from embryo.extracellular_amount import AmountRegulatoryNetwork, transfer_amount

SEEDS = (1314, 1315)
COARSE, FINE = .5, .25
END = 36.
FILM = .025
CFG = ref.REG_CFG
LOCK = "1e86c93fa4231754303f83f5dceedb682f28639935e77b34e27f6755b3e4d06a"
DONOR_RELAX = 1.5
RESOURCE = load_reference("development_resources", HERE.parent / "2026-12-04-demand-driven-cavitation/run.py")
SCENARIO = RESOURCE.Scenario(diffusivity_factor=.7, outside_shell=True,
                             uptake_radius=.5, oxygen_end_fmol_s=5.51, glucose_end_pmol_h=7.)
ANNULAR_MEAN = quad(lambda r: 3*r*r*np.exp(-.5*((r-.7)/.12)**2), 0., 1.)[0]


@dataclass(frozen=True)
class Arm:
    cue: float = 1e-4
    identity: bool = True
    pumping: bool = True
    live_signaling: bool = True
    slit: float = 1.


ARMS = {
    "full": Arm(),
    "no_cue": Arm(cue=0.),
    "reverse_cue": Arm(cue=-1e-4),
    "identity_cut": Arm(identity=False),
    "pump_off": Arm(pumping=False),
    "signal_geometry_cut": Arm(live_signaling=False),
    "fast_slit": Arm(slit=10.),
    "dry_scaffold": Arm(cue=0., pumping=False, identity=False),
}


def write_json(path, value):
    path.write_text(json.dumps(value, allow_nan=False, separators=(",", ":")) + "\n")


def division_schedule(seed):
    p = ref.pregenerate_cleavage_plan(seed)
    t = 1.5
    schedule = {}
    for wave, (groups, time_span) in enumerate(zip(p["gen_batches"], (1.5, 1.5, 1.5, 1.5, 2., 8.))):
        for group in groups:
            schedule[t] = (wave, group)
            t += time_span / len(groups)
    return p, schedule


def solve_geometry(sites, volumes, normals, offsets, guess=None):
    out = ref.constrain_compartments(sites, volumes, np.zeros(3), normals, offsets, guess, tol=1e-9)
    if out is None:
        out = ref.constrain_compartments(sites, volumes, np.zeros(3), normals, offsets, tol=1e-9)
    if out is None:
        raise ValueError("Constrained power-cell fit failed")
    return out


def split(plan, addresses, batch, sites, volumes, amounts, rates, polarity, fit, normals, offsets, cue):
    n = len(addresses)
    newborn_sites, newborn_volume, newborn_nutrient, newborn_polarity = [], [], [], []
    positions = sites.copy()
    volumes = volumes.copy()
    rates = rates.copy()
    transfer = np.zeros((n + len(batch), n))
    transfer[:n] = np.eye(n)
    for k, address in enumerate(batch):
        i = addresses.index(address)
        cell = ref.fast_power_cell(i, sites, fit["weights"], normals, offsets,
                                   interior_hint=fit["hints"][i], compute_moments=True)
        eig, vec = np.linalg.eigh(cell["cov"])
        tie = plan["tie_vectors"][address]
        if eig[-1] < 1.03**2 * max(eig[0], 1e-18) or eig[-1] - eig[-2] < .01*eig[-1]:
            direction = tie
        else:
            direction = vec[:, -1] * (1. if vec[:, -1] @ tie >= 0 else -1.)
        volume = ref.half_polyhedron_volume(i, sites, fit["weights"], normals, offsets,
                                           cell["vol_ctr"], direction)
        fraction = np.clip(volume / cell["vol"], .485, .515) if volume is not None else .5
        delta = .30 * np.cbrt(3 * cell["vol"] / (4*np.pi)) * direction
        positions[i] = cell["vol_ctr"] - delta
        newborn_sites.append(cell["vol_ctr"] + delta)
        newborn_volume.append((1 - fraction)*volumes[i])
        volumes[i] *= fraction
        transfer[i, i], transfer[n+k, i] = fraction, 1-fraction
        rates[i] *= .5
        newborn_nutrient.append(rates[i].copy())
        newborn_polarity.append(polarity[i])
    new_state = np.column_stack([transfer_amount(column, transfer) for column in amounts.T])
    if n == 1:
        bias = cue * amounts[0, 0]
        new_state[:, 0] += np.array([bias, -bias])
    np.testing.assert_allclose(new_state.sum(axis=0), amounts.sum(axis=0), rtol=1e-12, atol=1e-12)
    new_addresses = [a + "0" if a in batch else a for a in addresses] + [a + "1" for a in batch]
    return (new_addresses, np.vstack((positions, newborn_sites)), np.r_[volumes, newborn_volume],
            new_state, np.vstack((rates, newborn_nutrient)), np.r_[polarity, newborn_polarity])


def local_pressure(v, rho):
    gamma = 45 * (.025 + FILM)**(4 / 3)
    local = .25 + 1.5*v + gamma*(1. + .22*rho)*((v + FILM)**(-1 / 3) - FILM**(-1 / 3))
    return np.maximum(0., local + 30. * max(v.sum() - .8, 0.))


def supply_load(g, affine, n):
    relative_radius = np.clip(np.linalg.norm(g.xyz @ np.linalg.inv(affine), axis=1), 0., 1.)
    a, b = SCENARIO.flux_endpoints()
    physical_flux = a + np.clip((n-16) / 48, 0., 1.) * (b-a)
    c, _ = RESOURCE.profile(SCENARIO, physical_flux, relative_radius)
    if c is None:
        raise ValueError("Resource demand exceeds modeled supply")
    supply = np.prod(np.clip(c / np.array([.8, .85]), 0., 1.), axis=1)
    load = .78 + .3985*(np.exp(-.5*((relative_radius-.7)/.12)**2) - ANNULAR_MEAN)
    return supply, load


def hydraulic(g, state, stress, supply, load, rho, seal, dt, small, arm):
    area0 = g.areas
    donor_gate = float(ref.smoothstep01((seal-ref.S_SEAL) / ref.DELTA_S_SEAL))
    budget = np.zeros(2)
    limiter = 1.
    peak_crossing = 0
    steps = round(dt/small)
    for _ in range(steps):
        v, ions = state.T
        c = (ions + FILM) / (v + FILM)
        p = local_pressure(v, rho)
        active = (load > 1. - .85*stress) | (v >= WET)
        area = area0*active
        bath = .8 * area / max(area.sum(), 1e-15) * (c - 1. - p)
        bath = np.maximum(bath, 0.) + np.minimum(bath, 0.)*v/(v + FILM)
        salt = .18 * np.minimum(area / np.median(area0), 1.) * (1. - c + 1.10*donor_gate*supply*arm.pumping)
        clearance = g.clearance(g.radius(v))
        peak_crossing = max(peak_crossing, int(((v >= WET) & (clearance <= 0.)).sum()))
        leak = (2.*np.clip(-clearance/.02, 0., 1.) + 2.*g.rim*(1.-donor_gate))*v
        i, j = g.edge.T
        force = p[i]-p[j]
        source, receiver = np.where(force >= 0, i, j), np.where(force >= 0, j, i)
        _, _, slit = g.apertures(v)
        ordinary = .08 * ref.SLIT_CONDUCTANCE_SCALE * g.length / .1
        flow = ((ordinary + arm.slit*slit)*abs(force)*active[receiver]
                * v[source]/(v[source] + FILM))
        discharge = np.bincount(source, flow, minlength=len(v)) + np.maximum(-bath, 0.) + leak
        fraction = np.minimum(1., v/np.maximum(small*discharge, 1e-30))
        limiter = min(limiter, float(fraction[discharge>0].min(initial=1.)))
        flow *= fraction[source]
        leak *= fraction
        bath = np.maximum(bath, 0.) + np.minimum(bath, 0.)*fraction - leak
        salt -= c*leak
        ion_flow = c[source]*flow
        dv = bath + np.bincount(receiver, flow, minlength=len(v)) - np.bincount(source, flow, minlength=len(v))
        di = salt + np.bincount(receiver, ion_flow, minlength=len(v)) - np.bincount(source, ion_flow, minlength=len(v))
        state = state + small*np.column_stack((dv, di))
        if state[:, 0].min() < -1e-13 or state[:, 1].min() <= -FILM or not np.isfinite(state).all():
            raise ValueError("Invalid hydraulic state")
        # Roundoff may create infinitesimal negative zero on a drained contact.
        state[:, 0] = np.maximum(0., state[:, 0])
        budget += small*np.array([bath.sum(), salt.sum()])
        stress += -expm1(-small/.8)*(1. - supply - stress)
    return state, stress, budget, limiter, peak_crossing


def network(sites, fit, volumes, rates, contact, water_unit, fluid):
    d = cdist(sites, sites)
    g = np.divide(ref.G_SCALE * fit["areas"] * R0, d, out=np.zeros_like(d), where=d>0)
    np.fill_diagonal(g, 0.)
    cap = CFG["eta"]*volumes
    if contact is not None:
        extra = np.bincount(contact.cells.ravel(), np.repeat(.5*water_unit*fluid, 2), minlength=len(volumes))
        cap = cap + extra
    return g, cap


def kinetics(volumes, rates, g, cap):
    return AmountRegulatoryNetwork(volumes, cap, g, np.arange(len(volumes)), rates[:, 0], rates[:, 1],
                                   CFG["theta"], CFG["length_squared"], alpha=CFG["alpha"], K=CFG["K"],
                                   tau_g=CFG["tau_g"], tau_f=CFG["tau_f"])


def move(sites, volume, fit, current_affine, strain, contact, fluid, rho, pol, dt, dry_volume):
    n = len(sites)
    moment = np.zeros((3, 3))
    force = np.zeros_like(sites)
    if contact is not None and fluid[:, 0].sum() > 0.:
        w = fluid[:, 0]
        p = local_pressure(w, rho[contact.cells].mean(axis=1))
        traction = w * p
        moment = np.einsum("i,ij,ik->jk", traction, contact.normals, contact.normals)
        moment -= EYE*np.trace(moment)/3
        moment /= max(float(traction.sum()), .8)
        cell_push = traction[:, None]*contact.normals
        np.add.at(force, contact.cells[:, 0], -cell_push)
        np.add.at(force, contact.cells[:, 1], cell_push)
    strain += -expm1(-dt/DONOR_RELAX) * (.09*moment-strain)
    total_water = float(fluid[:, 0].sum()) if contact is not None else 0.
    normals, offsets, affine = envelope(strain, total_water)
    new_sites = sites @ np.linalg.solve(current_affine, affine)
    speed = force / max(.8, float(np.sum(np.linalg.norm(force, axis=1))))
    new_sites += dt * .06 * R0 * speed
    guess = fit["weights"] * (np.linalg.det(affine)/np.linalg.det(current_affine))**(2/3)
    gm = solve_geometry(new_sites, volume, normals, offsets, guess)
    tensions = ref.GAMMA_CC0*(1. + .25*(rho[:, None]+rho[None, :])/2)
    np.fill_diagonal(tensions, 0.)
    wall = ref.WALL_CELL*(1. + .15*pol)
    new_sites, gm, _ = ref.relax_step_guarded(new_sites, gm, volume, np.zeros(3), normals, offsets,
                                             tensions, wall, has_lumen=False, step_dt=.10*dt)
    err = abs(gm["v_env"] - dry_volume*(1 + VUNIT_FRACTION*total_water))/dry_volume
    if err > 1e-9:
        raise ValueError(("Envelope and water volume inconsistency", err))
    return new_sites, gm, (normals, offsets), affine


def pocket_readout(g, fluid, previous_wet, previous_links):
    v = fluid[:, 0]
    wet = v >= WET
    wet_names = {g.pairs[k] for k in np.flatnonzero(wet)}
    width, area, _ = g.apertures(v)
    joined = (width >= APERTURE) & (area >= AREA_GATE)
    i, j = g.edge[joined].T
    links = {tuple(sorted((g.pairs[a], g.pairs[b]))) for a,b in zip(i,j)}
    mergers = [edge for edge in sorted(links-previous_links) if set(edge) <= previous_wet]
    n = len(v)
    graph = coo_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    _, labels = connected_components(graph.tocsr(), directed=False)
    shares = np.bincount(labels, np.where(wet, v, 0.))
    lead = int(shares.argmax())
    ix = np.flatnonzero(wet & (labels == lead))
    clearance = g.clearance(g.radius(v))
    if len(ix):
        center = np.average(g.xyz[ix], axis=0, weights=v[ix])
        delta = g.xyz[ix] - center
        cov = (delta.T * v[ix]) @ delta / v[ix].sum()
        # Each lobe has a finite moment even if it is the only wet member.
        cov += EYE*np.average(g.radius(v[ix])**2, weights=v[ix])/5.
        eig = np.linalg.eigvalsh(cov)
        ar = float(np.sqrt(eig[-1]/eig[0]))
        safe = float(clearance[ix].min())
    else:
        center = None
        ar = safe = None
    return dict(water=float(v.sum()), wet=int(wet.sum()), pools=int(np.count_nonzero(shares)),
                share=float(shares[lead]/max(v.sum(), 1e-30)), pocket_centroid=center.tolist() if center is not None else None,
                pocket_axis=ar, lead_clearance=safe, crossing=int(((clearance<=0.) & wet).sum()),
                lead=[g.pairs[k] for k in ix], graph_contacts=len(g.pairs), apertures=len(links),
                new_wet_pairs=mergers), wet_names, links


def marker_readout(net, amounts, fit, addresses):
    y = net.concentrations(amounts.T.ravel())
    n = len(addresses)
    labels = net.kinetics.classify(y)
    gentle = net.kinetics.classify(y, (.15, .85))
    inner = fit["walls"] <= 1e-7
    c = y[2*n:]
    root = np.array([a[:1] for a in addresses])
    delta = float(c[root=="0"].mean()-c[root=="1"].mean()) if np.any(root=="0") and np.any(root=="1") else None
    founders = {a: [int(np.sum((root == a) & inner & (labels == sign))) for sign in (1,-1,0)] for a in ("0","1")}
    inner_freq = [int(np.sum(inner & (labels == sign))) for sign in (1,-1,0)]
    return dict(f_sd=float(np.std(c)), f_log_sd=float(np.std(np.log(np.maximum(c, 1e-100)))), f_bias=delta,
                counts=[int(np.sum(labels == sign)) for sign in (1,-1,0)], inner_counts=inner_freq,
                inner_counts_wide=[int(np.sum(inner & (gentle == sign))) for sign in (1,-1,0)], founders=founders,
                state=y.reshape(3, n).T.tolist(), labels=labels.tolist(), inner=inner.tolist(), addresses=list(addresses))


def run(seed, name, dt, end=END, fixed_signal=None):
    clock = ("Radau", 1.e-8, 1.e-10) if dt==COARSE else ("BDF", 1.e-9, 1.e-11)
    arm = ARMS[name]
    plan, schedule = division_schedule(seed)
    sites = np.zeros((1,3))
    affine, strain = EYE.copy(), np.zeros((3,3))
    normals, offsets, _ = envelope(strain, 0.)
    addresses = [""]
    vols = np.array([ref.V_CELLS_TOT])
    rates = np.array([[ref.Q_TOT, ref.U_TOT]])
    pol = np.zeros(1)
    fit = solve_geometry(sites, vols, normals, offsets)
    dry_volume = fit["v_env"]
    unit = dry_volume * VUNIT_FRACTION
    net = kinetics(vols, rates, np.zeros((1,1)), CFG["eta"]*vols)
    y = net.kinetics.uniform()
    nstar, gstar = y[:2]
    y[2] = ref.F_INIT
    n = 1
    amounts = net.amounts(y).reshape(3,n).T
    initial_ligand = float(amounts[0,2])
    reaction = np.zeros(3)
    graph = None
    fluids = None
    stress = None
    water_budget = np.zeros(2)
    remap_lost = np.zeros(2)
    budget_err = np.zeros(2)
    ligand_err = 0.
    min_limiter = 1.
    max_vol = 0.
    max_face = 0.
    peak_crossing = 0
    snapshots = []
    dry_graphs = {}
    wet_prev, links_prev = set(), set()
    families = []
    clock_log = []
    first_wet = None
    first_open = None
    begin = time.monotonic()
    times = sorted(set(np.arange(round(end/dt)+1)*dt) | {t for t in schedule if t < end})
    for t, t_end in zip(times[:-1], times[1:]):
        step_dt = float(t_end-t)
        wave_batch = schedule.get(t)
        if wave_batch is not None:
            wave, batch = wave_batch
            if wave == 5:
                before = net.kinetics.classify(net.concentrations(amounts.T.ravel()))
                for a in batch:
                    i = addresses.index(a)
                    families.append(dict(mother=a, time=t, label=int(before[i]),
                                         inner=bool(fit["walls"][i] <= 1e-7), continued=True, birth=False))
            addresses, sites, vols, amounts, rates, pol = split(plan, addresses, batch, sites, vols, amounts, rates,
                                                                 pol, fit, normals, offsets, arm.cue)
            fit = solve_geometry(sites, vols, normals, offsets)
            n = len(addresses)
            if wave == 5:
                bare = kinetics(vols, rates, np.zeros((n,n)), CFG["eta"]*vols)
                lab = bare.kinetics.classify(bare.concentrations(amounts.T.ravel()))
                for family in families[-len(batch):]:
                    parent = family["mother"]
                    ix = [addresses.index(parent+s) for s in ("0","1")]
                    family["birth"] = bool(family["label"] != 0 and np.all(lab[ix] == family["label"]))
                    family["continued"] = family["birth"]
            clock_log.append(dict(t=t, cells=n))
            if n >= 16 and name!="dry_scaffold":
                new_graph = extract(sites, fit, (normals, offsets), addresses, dry_volume)
                fluids, loss = remap(graph, new_graph, fluids)
                remap_lost += loss
                supply, _ = supply_load(new_graph, affine, n)
                stress = 1. - supply if graph is None else stress[cdist(new_graph.xyz, graph.xyz).argmin(axis=1)]
                graph = new_graph

        if t >= 4.5:
            pol = ref.advance_polarity(pol, fit["areas"], fit["walls"], step_dt)
        seal, _ = ref.compute_tj_continuity(fit["areas"], fit["walls"], pol)
        rho = np.tanh(np.log(np.maximum(amounts[:,0]/vols,1e-12)/nstar)
                      - np.log(np.maximum(amounts[:,1]/vols,1e-12)/gstar)) * arm.identity

        if graph is not None:
            supply, load = supply_load(graph, affine, n)
            if first_open is None and np.any(load > 1. - .85*stress):
                first_open = [float(t), n]
            fluids, stress, b, limiter, crossed = hydraulic(graph, fluids, stress, supply, load,
                                                             rho[graph.cells].mean(axis=1), seal, step_dt, .025*dt/COARSE, arm)
            min_limiter = min(min_limiter, limiter)
            water_budget += b
            peak_crossing = max(peak_crossing, crossed)
        sites, fit, bounds, affine = move(sites, vols, fit, affine, strain, graph, fluids, rho, pol, step_dt, dry_volume)
        normals, offsets = bounds
        max_vol = max(max_vol, float(fit["rel_vol_err"]))
        max_face = max(max_face, float(fit["recip_err"]))
        if graph is not None:
            updated = extract(sites, fit, bounds, addresses, dry_volume)
            fluids, loss = remap(graph, updated, fluids)
            remap_lost += loss
            stress = stress[cdist(updated.xyz, graph.xyz).argmin(axis=1)]
            graph = updated
            result, wet_prev, links_prev = pocket_readout(graph, fluids, wet_prev, links_prev)
            if first_wet is None and result["wet"]:
                first_wet = [float(t_end), n]
            peak_crossing = max(peak_crossing, result["crossing"])
            budget_err = np.maximum(budget_err, abs(fluids.sum(axis=0)+remap_lost-water_budget))
        else:
            result = dict(water=0., wet=0, pools=0, share=0., pocket_centroid=None, pocket_axis=None,
                          lead_clearance=None, crossing=0, lead=[], graph_contacts=0, apertures=0, new_wet_pairs=[])
        g, cap = network(sites, fit, vols, rates, graph, unit, fluids[:,0] if fluids is not None else None)
        timestamp = round(float(t_end), 8)
        tick_name = f"{timestamp:g}"
        if name == "dry_scaffold":
            dry_graphs[tick_name] = (g.copy(), cap.copy())
        if not arm.live_signaling:
            g, cap = fixed_signal[tick_name]
            if len(cap) != n:
                raise ValueError("Scaffold mismatch at division")
        net = kinetics(vols, rates, g, cap)
        packed = np.r_[amounts.T.ravel(), reaction]
        _, trajectory = ref.integrate_grn_interval(net, packed, t, step_dt, None, clock)
        amounts = trajectory[:-3,-1].reshape(3,n).T
        reaction = trajectory[-3:,-1]
        ligand_err = max(ligand_err, abs(amounts[:,2].sum() - initial_ligand - reaction[0] + reaction[1] + reaction[2]))
        rec = marker_readout(net, amounts, fit, addresses)
        for family in families:
            parent = family["mother"]
            daughters = [addresses.index(parent+s) for s in ("0","1")]
            family["continued"] &= all(rec["labels"][k] == family["label"] for k in daughters)
        snapshots.append(dict(t=timestamp, n=n, seal=float(seal), env_axis=float(fit["env_axis_ratio"]),
                              cell_axis=float(fit["cells_axis_ratio"]), cap_total=float(cap.sum()),
                              contact_conductance=float(g.sum()/2), marker_tension_spread=float(np.ptp(rho)),
                              **result, **rec))
        if timestamp%6.==0.:
            print(seed, name, dt, timestamp, n, result["wet"], round(time.monotonic()-begin, 1), flush=True)
    if max(budget_err) >= 1e-8 or ligand_err >= 1e-7 or max_vol >= 1e-8 or max_face >= 1e-10:
        raise ValueError(("Conservation", budget_err, ligand_err, max_vol, max_face))
    final = snapshots[-1]
    last_inner = dict(zip(final["addresses"], final["inner"]))
    last_labels = dict(zip(final["addresses"], final["labels"]))
    for family in families:
        parent = family["mother"]
        family["final_inner"] = all(last_inner[parent+s] for s in ("0","1"))
        family["final_match"] = family["label"] != 0 and all(last_labels[parent+s] == family["label"] for s in ("0","1"))
    tail = [s for s in snapshots if s["t"] >= end-5.]
    final_pool = {tuple(p) for p in final["lead"]}
    leads = [{tuple(p) for p in s["lead"]} for s in tail]
    prior_join = any(set(map(tuple, merge)) <= final_pool for s in snapshots for merge in s["new_wet_pairs"])
    cavity = (len(final_pool)>=2 and prior_join and peak_crossing==0
              and all(s["share"] >= .8 and s["lead_clearance"] >= .01 for s in tail)
              and all(bool(a&b) for a,b in zip(leads[:-1],leads[1:])))
    qualified = [f for f in families if f["inner"] and f["final_inner"] and f["label"] != 0]
    readout = dict(seed=seed, arm=name, config=asdict(arm), dt=dt, clock=list(clock), first_open=first_open,
                   first_wet=first_wet, max_crossing=peak_crossing, envelope_vol_error=max_vol,
                   reciprocity=max_face, max_ligand_error=float(ligand_err), water_salt_error=budget_err.tolist(),
                   remap_loss=remap_lost.tolist(), limiter=min_limiter, cavity=bool(cavity),
                   families=qualified, all_families=families, division=clock_log, snapshots=snapshots,
                   elapsed=time.monotonic()-begin)
    return readout, dry_graphs, sites/R0, affine


def dry_job(seed):
    result, geometry, _, _ = run(seed, "dry_scaffold", COARSE)
    folder = HERE / "branches"
    np.savez_compressed(folder/f"scaffold-{seed}.npz",
                        **{f"{time}:{key}": array for time,(g,cap) in geometry.items()
                           for key,array in (("g",g),("cap",cap))})
    write_json(folder/f"{seed}-dry_scaffold-{COARSE:g}.json", result)


def trial(args):
    seed,name,dt = args
    folder = HERE / "branches"
    frozen = None
    if name=="signal_geometry_cut":
        with np.load(folder/f"scaffold-{seed}.npz") as data:
            frozen = {k[:-2]:(data[k],data[k[:-2]+":cap"]) for k in data.files if k.endswith(":g")}
    result, _, sites, affine = run(seed,name,dt,fixed_signal=frozen)
    stem = f"{seed}-{name}-{dt:g}"
    write_json(folder/f"{stem}.json",result)
    np.savez_compressed(folder/f"{stem}.npz",sites=sites,affine=affine)
    print(seed,name,dt,"complete",result["cavity"],result["snapshots"][-1]["inner_counts"],flush=True)
    return result["elapsed"]


def main():
    if hashlib.sha256((HERE/"protocol.md").read_bytes()).hexdigest() != LOCK:
        raise ValueError("Protocol changed")
    (HERE/"branches").mkdir(exist_ok=True)
    jobs = [(seed,name,COARSE) for seed in SEEDS
            for name in ("full","no_cue","identity_cut","pump_off")]
    jobs += [(seed,"full",FINE) for seed in SEEDS]
    jobs += [(1314,"reverse_cue",COARSE),(1314,"fast_slit",COARSE)]
    with ProcessPoolExecutor(max_workers=8) as pool:
        futures = [pool.submit(dry_job, seed) for seed in SEEDS]
        trials = [pool.submit(trial, args) for args in jobs]
        for f in futures:
            f.result()
        trials += [pool.submit(trial,(seed,"signal_geometry_cut",COARSE)) for seed in SEEDS]
        for f in trials:
            f.result()


if __name__ == "__main__":
    main()
