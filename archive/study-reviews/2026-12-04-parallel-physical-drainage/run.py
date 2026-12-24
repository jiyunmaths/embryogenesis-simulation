"""Test a fully supported, physically sized strip network during 3D development."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve

from retaining_remap import RetainingRemap

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
START = 18.
STEPS = (.5, .25)
GAPS = (0., 20., 50., 100.)
PINS = {
    "physical-curvature-dry-junction/run.py": "0bad8768b44deca659204a2de34f6ab070da852545f7f1a9102ff515740d9724",
    "zygote-pocket-angle-screen/checkpoint_1314.npz": "2e5275d896f755e45fc79d6984a42a34160ad8cf88b7112a2b1944085db8e9cb",
}


def load_sources():
    for suffix, digest in PINS.items():
        path = ROOT/("2026-12-04-"+suffix)
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Pinned input changed: {path}")
    path = ROOT/"2026-12-04-physical-curvature-dry-junction"/"run.py"
    spec = importlib.util.spec_from_file_location("calibrated_head", path)
    physical = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = physical
    spec.loader.exec_module(physical)
    return physical, physical.film_reference()


physical, film = load_sources()
base, early, routes = film.base, film.live.early, film.routes
native_rates = base.rates
WATER = physical.water_unit(physical.RADIUS)
CLOCK = physical.T_PER_UNIT
SEED = physical.SEED
LAPLACE = physical.PRESSURE_UNIT*physical.coefficient(physical.RADIUS, physical.TENSION)


class Strips:
    def __init__(self, g, geo, normals, offsets, gap_nm):
        scale = physical.RADIUS/(np.cbrt(3.*g.dry_volume/(4.*np.pi))/geo.R0)
        gap_um = gap_nm/1000.
        length, width, margin = film.geometry(g, normals, offsets/geo.R0, gap_um/scale)
        safe = (margin >= base.MARGIN) & (length > 0.) & (width > 0.)
        length_um, width_um = scale*length[safe], scale*width[safe]
        self.edges = g.edge[safe]
        self.water_inventory_pl = float(np.sum(length_um*width_um)*gap_um/1000.)
        # Dimensions are model-volume / model-time / Pa.
        self.mobility = width_um*gap_um**3/(12.*physical.VISCOSITY*length_um)*CLOCK/WATER
        a, b = self.edges.T
        one_way = coo_matrix((self.mobility, (a, b)), shape=(len(g.pairs),)*2).tocsr()
        self.adjacency = one_way + one_way.T
        self.signature = None

    def reduce(self, wet, *, wet_only=False):
        signature = wet.tobytes(), wet_only
        if self.signature == signature:
            return self.reduced
        if wet_only:
            active = wet[self.edges].all(axis=1)
            edges = self.edges[active]
            mobility = self.mobility[active]
            self.signature = signature
            self.reduced = edges, mobility, np.zeros(len(edges))
            return self.reduced
        edges, mobility = routes.reduce_routes(self.adjacency, np.flatnonzero(wet))
        if len(edges):
            direct = np.asarray(self.adjacency[edges[:, 0], edges[:, 1]]).ravel()
            dry_fraction = np.clip(1.-direct/mobility, 0., 1.)
        else:
            dry_fraction = np.empty(0)
        self.signature = signature
        self.reduced = edges, mobility, dry_fraction
        return self.reduced


def physical_exchange(edges, conductance, free, fluid, native_delta, film_floor, dt):
    """Apply a conservative exchange substep using one common donor budget."""
    a, b = edges.T
    pressure_drop = LAPLACE*(free[a]**(-1/3)-free[b]**(-1/3))
    donor = np.where(pressure_drop >= 0., a, b)
    sink = np.where(pressure_drop >= 0., b, a)
    want = dt*conductance*np.abs(pressure_drop)
    n = len(free)
    total = np.bincount(donor, want, minlength=n)
    # Existing modeled slits keep their stored water during this substep.
    available = np.maximum(0., free+native_delta[:, 0])
    limit = np.divide(available, total, out=np.ones(n), where=total>0.)
    amount = want*np.minimum(1., limit[donor])
    updated = fluid+native_delta
    concentration = (updated[:, 1]+film_floor)/(updated[:, 0]+film_floor)
    salt = amount*concentration[donor]
    delta = np.column_stack([
        np.bincount(sink, values, minlength=n)-np.bincount(donor, values, minlength=n)
        for values in (amount, salt)
    ])
    return delta, np.copysign(amount, pressure_drop), float(limit.min(initial=1.))


class Network(base.EdgeNetwork):
    def __init__(self, *args):
        super().__init__(*args)
        self.strips = None
        self.dry_step = 0.
        self.net_step = np.zeros(len(self.g.pairs))

    def recover(self, owned, t):
        self.age = t
        result = super().recover(owned, t)
        self.last_free, _, self.last_clear, *_ = result
        self.last_owned = owned
        return result


class Recorder(early.TimingRecorder):
    def __init__(self):
        super().__init__()
        self.flow_via_dry = 0.
        self.max_strips = 0
        self.max_inventory = 0.
        self.max_terminal_pairs = 0
        self.directed_inflow = {}
        self.individual_tail = []
        self.trace = []

    @staticmethod
    def individual(g, t, owned, free, clear, wet):
        i = int(np.argmax(np.where(wet, free, 0.)))
        return dict(t=t, label=g.pairs[i] if wet[i] else None,
                    share=float(free[i]/max(owned.sum(), 1e-30)) if wet[i] else 0.,
                    clearance=float(clear[i]) if wet[i] else None, wet=int(wet.sum()),
                    water=float(owned.sum()), free=float(free[i]) if wet[i] else 0.)

    def record(self, t, dt, net, owned, free, store, width, open_edge, q, rim, clear):
        # The base recorder owns its own gross native-slit counter.
        super().record(t, dt, net, owned, free, store, width, open_edge, q, rim, clear)
        self.flow_via_dry += net.dry_step
        if net.strips is not None:
            self.max_strips = max(self.max_strips, len(net.strips.edges))
            self.max_inventory = max(self.max_inventory, net.strips.water_inventory_pl)
            self.max_terminal_pairs = max(self.max_terminal_pairs, len(net.strips.reduced[0]))
        for i in np.flatnonzero(net.net_step):
            key = net.g.pairs[i]
            self.directed_inflow[key] = self.directed_inflow.get(key, 0.)+float(net.net_step[i])
        if t >= START and (t >= 31. or abs(2*t-round(2*t))<1e-9):
            wet = free>=net.geo.WET
            row = self.individual(net.g, t, owned, free, clear, wet)
            if abs(2*t-round(2*t))<1e-9:
                self.trace.append(row)
            if t >= 31.:
                self.individual_tail.append(row)


class Motion(early.TimingMotion):
    def __init__(self, step, gap_nm, refs, wet_only):
        super().__init__(SEED, step, "first_wet", *refs)
        self.gap_nm = gap_nm
        self.wet_only = wet_only
        self.record = Recorder()
        self.net = None
        self.film_water = 0.
        self.lowest_film_limiter = 1.
        self.balance = np.zeros(2)

    def graph(self, g, normals, offsets):
        self.net = Network(g, self.geo, self.neck, normals, offsets, self.intervals,
                           self.modes, self.blocked)
        return self.net

    def rates(self, model, g, fluid, free, pressure, mobility, clearance, row, stress, seal, dt):
        native_delta, bath, q, native_limit = native_rates(model, g, fluid, free, pressure, mobility,
                                                          clearance, row, stress, seal, dt)
        net = self.net
        if net.age < START or self.gap_nm == 0.:
            return native_delta, bath, q, native_limit
        if net.strips is None:
            net.strips = Strips(g, self.geo, net.normals, net.offsets*self.geo.R0, self.gap_nm)
        wet = (free >= self.geo.WET) & (clearance >= base.MARGIN)
        edges, conductance, dry_fraction = net.strips.reduce(wet, wet_only=self.wet_only)
        delta, amount, limit = physical_exchange(edges, conductance, free, fluid, native_delta, model.FILM, dt)
        net.dry_step = float(dry_fraction@np.abs(amount))
        net.net_step = delta[:, 0]
        self.film_water += float(np.abs(amount).sum())
        self.lowest_film_limiter = min(limit, self.lowest_film_limiter)
        self.balance = np.maximum(self.balance, np.abs(delta.sum(axis=0)))
        return native_delta+delta, bath, q, native_limit


def live(step, gap_nm, wet_only=False, retain=False, end=36.):
    refs = base.load()
    _, local, model, _, _ = refs
    motion = Motion(step, gap_nm, refs, wet_only)
    allocator = RetainingRemap(model.remap, motion.geo, lambda: motion.angle_switched,
                               base.MARGIN, lambda: motion.net.age)
    remap = allocator if retain else model.remap
    with patch.object(model, "hydraulic", motion.hydraulics), patch.object(model, "move", motion.move), \
         patch.object(model, "pocket_readout", motion.readout), patch.object(base, "rates", motion.rates), \
         patch.object(model, "remap", remap):
        result, _, _, _ = model.run(SEED, "full", step, end=end)
    assert result["snapshots"][-1]["t"] == end
    result.update(base.scores(motion, result))
    r = motion.record
    assert len(r.individual_tail) == round((end-31.)/motion.small)
    assert r.balance<1e-9 and max(motion.balance)<1e-12
    net = motion.net
    free = net.last_free
    # Use the final readout geometry and recompute the bulk clearance.
    final_owned = net.last_owned
    clear = net.last_clear
    last = r.individual(net.g, end, final_owned, free, clear, free>=motion.geo.WET)
    tail = [*[row for row in r.individual_tail if row["t"]>=end-5.], last]
    single = (all(x["share"]>=.8 and x["clearance"]>=base.MARGIN for x in tail)
              and all(x["label"]==last["label"] for x in tail)
              and not result["max_crossing"] and not r.failures)
    result.update(gap_nm=gap_nm, wet_only=wet_only, hydraulic_dt=motion.small, aperture_intervals=motion.intervals,
                  individual_persistent_cavity=single, individual_tail=tail, individual_trace=[*r.trace,last],
                  individual_tail_min=min(x["share"] for x in tail), final_bulk=last,
                  supported_gross=motion.film_water, supported_dry=r.flow_via_dry,
                  net_to_final_contact=r.directed_inflow.get(last["label"], 0.),
                  peak_supported_edges=r.max_strips, peak_reduced_pairs=r.max_terminal_pairs,
                  peak_inventory_pl=r.max_inventory, min_film_limiter=motion.lowest_film_limiter,
                  micro_water_salt_exchange_error=motion.balance.tolist())
    if retain:
        result.update(retaining_remap=True, retained_on_contact_loss=allocator.retained.tolist(),
                      retained_nonlocal_water=allocator.global_fallback_water,
                      retention_error=allocator.max_residual, contact_loss_events=allocator.events)
    folder = "wet-only" if wet_only else "branches"
    if end>36.:
        result["individual_from31"] = [*r.individual_tail,last]
        folder = "extended-"+folder
    elif retain:
        folder = "retained-"+folder
    (HERE/folder).mkdir(exist_ok=True)
    local.screen.save(HERE/folder/f"{step:g}-{gap_nm:g}.json", result)
    print(f"live dt={step:g} gap={gap_nm:g} nm: share {last['share']:.6f}, cavity {single}", flush=True)


def fixed():
    _, local, model, geo, _ = base.load()
    local.screen.params(model, geo, physical.ANGLE, .8)
    stream = local.screen.snapshots(geo, SEED)
    path = ROOT/"2026-12-04-zygote-pocket-angle-screen"/f"checkpoint_{SEED}.npz"
    out = []
    with np.load(path) as source:
        for k, row in enumerate(stream):
            t = row["t"]
            if t not in (18., 24.):
                continue
            g = row["g"]
            normals = source[f"{k:03d}:outer_normals"]
            offsets = (g.outer_base[0]+g.xyz[0]@normals.T)*geo.R0
            volume = row["fluid"][:, 0]
            wet = (volume>=geo.WET)&(g.clearance(g.radius(volume))>=base.MARGIN)
            target = int(np.argmax(np.where(wet, volume, 0.)))
            p = np.zeros(len(wet))
            p[wet] = physical.cap(volume[wet])[2]
            for gap in GAPS[1:]:
                strips = Strips(g, geo, normals, offsets, gap)
                edges, mobility, dry_fraction = strips.reduce(wet)
                a, b = edges.T
                signed = mobility*(p[a]-p[b])
                net = np.bincount(b, signed, minlength=len(wet))-np.bincount(a, signed, minlength=len(wet))
                # Independent full sparse Dirichlet pressure solve.
                adj = strips.adjacency
                components = connected_components(adj, directed=False)[1]
                interior = np.flatnonzero(~wet & np.isin(components, components[wet]))
                lap = diags(np.asarray(adj.sum(axis=1)).ravel())-adj
                check = p.copy()
                if len(interior):
                    lap = lap.tocsr()
                    check[interior] = spsolve(lap[interior][:,interior].tocsc(), adj[interior]@p)
                residual = -(lap@check)
                np.testing.assert_allclose(residual[wet], net[wet], rtol=1e-10, atol=1e-11)
                np.testing.assert_allclose(residual[interior], 0., rtol=0., atol=1e-11)
                formerly_largest_needed=max(0., .8*volume.sum()-volume[target])*WATER/1000.
                out.append(dict(t=t, gap_nm=gap, eligible_strips=len(strips.edges), wet=int(wet.sum()),
                                reduced_pairs=len(edges), inventory_pl=strips.water_inventory_pl,
                                water_pl=float(volume.sum())*WATER/1000., recipient=g.pairs[target],
                                to_leader_pl_min=float(net[target])*WATER/1000.*60./CLOCK,
                                to_leader_by31_pl=float(net[target])*(31.-t)*WATER/1000.,
                                to_leader_by36_pl=float(net[target])*(36.-t)*WATER/1000.,
                                redistribution_to80_pl=float(formerly_largest_needed),
                                gross_pl_min=float(np.abs(signed).sum())*WATER/1000.*60./CLOCK,
                                below_wet_flow_share=float((dry_fraction@np.abs(signed))/np.abs(signed).sum()),
                                max_flux_check_error=float(np.max(np.abs(residual[wet]-net[wet])))))
    (HERE/"fixed.json").write_text(json.dumps(out, indent=2)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("fixed", "live"))
    parser.add_argument("--wet-only", action="store_true")
    parser.add_argument("--retain-contact-loss", action="store_true")
    parser.add_argument("--paired-wet-only", action="store_true", help="also run the 100 nm wet-end pathway control")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--end", type=float, choices=(36.,42.), default=36.)
    parser.add_argument("--gaps", type=float, nargs="+", default=GAPS, choices=GAPS)
    args = parser.parse_args()
    if args.mode == "fixed":
        fixed()
    else:
        tasks = [(step, gap, args.wet_only, args.retain_contact_loss, args.end) for step in STEPS for gap in args.gaps]
        if args.paired_wet_only:
            tasks.extend((step, 100., True, args.retain_contact_loss, args.end) for step in STEPS)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for job in as_completed([pool.submit(live, *task) for task in tasks]):
                job.result()
