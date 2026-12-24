"""Separate persistent transport across dry sites from active replenishment."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
WET = HERE.parent/"2026-12-04-wet-pocket-connectivity"
PINS = {
    "run.py": "ebc3a2547b1e947461339965cf38fb99588889107fd775f844cc3c0bfd3e9f45",
    "audit.py": "116e589d9a97c42fef690b9a2d747d8f78d8477a1647e2322ef7c4a33d32e5d9",
}
STRENGTH = .08
PUMP_SWITCH = 18.


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


for filename, digest in PINS.items():
    if hashlib.sha256((WET/filename).read_bytes()).hexdigest() != digest:
        raise ValueError(f"Pinned wet-bridge source changed: {filename}")
wet_bridge = load("wet_bridge", WET/"run.py")
prior = wet_bridge.prior
base = wet_bridge.base
native_rates = base.rates


def effective_edges(edges, conductance, wet):
    """Eliminate dry junctions, retaining conductances between wet terminals."""
    if not len(edges):
        return edges.copy(), conductance.copy()
    nodes, inverse = np.unique(edges, return_inverse=True)
    local = inverse.reshape(-1, 2)
    a, b = local.T
    graph = coo_matrix((conductance, (a, b)), shape=(len(nodes), len(nodes))).tocsr()
    _, components = connected_components(graph, directed=False)
    graph = (graph+graph.T).toarray()
    lap = np.diag(graph.sum(axis=0))-graph
    starts, ends, rates = [], [], []
    has_wet = wet[nodes]
    for label in np.unique(components):
        inside = components==label
        keep, dry = np.flatnonzero(inside&has_wet), np.flatnonzero(inside&~has_wet)
        if len(keep)<2:
            continue
        reduced = lap[np.ix_(keep, keep)]
        if len(dry):
            offdiag = lap[np.ix_(dry, keep)]
            reduced -= offdiag.T @ np.linalg.solve(lap[np.ix_(dry,dry)], offdiag)
        i, j = np.triu_indices(len(keep), k=1)
        values = -reduced[i, j]
        assert values.min(initial=0.)>=-1e-12
        positive = values>0.
        starts.extend(nodes[keep[i[positive]]])
        ends.extend(nodes[keep[j[positive]]])
        rates.extend(values[positive])
    return np.column_stack((starts, ends)).astype(int), np.asarray(rates, dtype=float)


class Recorder(wet_bridge.Recorder):
    def __init__(self):
        super().__init__()
        self.dry_route_time = 0.
        self.gross_after_switch = 0.
        self.dry_route_gross = 0.
        self.interior_dry_route_gross = 0.
        self.peak_dry_sites = 0.

    def record(self, t, dt, net, owned, free, store, width, open_edge, q, clear, pocket_clear):
        prior.ScreenRecorder.record(self, t, dt, net, owned, free, store, width, open_edge, q, clear, pocket_clear)
        volume = dt*float(np.abs(net.virtual_flow).sum())
        self.virtual_gross += volume
        if t>=PUMP_SWITCH-1e-10:
            self.gross_after_switch += volume
        wet = free>=net.geo.WET
        if net.dry_count:
            self.dry_route_time += dt
            self.peak_dry_sites = max(self.peak_dry_sites, net.dry_count)
            self.dry_route_gross += volume
            self.interior_dry_route_gross += dt*float(np.abs(net.virtual_flow_via_dry).sum())
        row = dict(t=t, **wet_bridge.describe(net.g, owned, wet, pocket_clear, open_edge|net.active))
        self.connected_peak = max(self.connected_peak, row["group_size"])
        if row["group_size"]>=3:
            self.three_time += dt
        if abs(2*t-round(2*t))<1e-10:
            self.hist.append(row)
        if t>=31.-1e-10:
            self.after.append(row)


class Network(base.EdgeNetwork):
    def __init__(self, *args, motion):
        super().__init__(*args)
        self.motion = motion
        self.active = np.zeros(len(self.keys), dtype=bool)
        self.last_signature = None

    def recover(self, owned, t):
        free, store, clear, width, area, physical, rim, error = super().recover(owned, t)
        wet = free>=self.geo.WET
        safe = (clear[self.g.edge]>=base.MARGIN).all(axis=1)
        both_wet = wet[self.g.edge].all(axis=1)
        if self.motion.persistent:
            self.motion.latched.intersection_update(key for key, enclosed in zip(self.keys, safe, strict=True) if enclosed)
            self.motion.latched.update(self.keys[i] for i in np.flatnonzero(safe & both_wet))
            self.active = np.fromiter((key in self.motion.latched for key in self.keys), dtype=bool)
        else:
            self.active = safe & both_wet
        self.physical = physical
        self.age = t
        self.virtual_flow = np.zeros(0)
        self.dry_count = 0
        if t==36.:
            geometric = ((width>=base.WIDTH)&(area>=base.AREA)&(rim>=base.MARGIN)&both_wet)
            self.motion.record.finish_window(t, self.g, owned, wet, clear, geometric|self.active)
        return free, store, clear, width, area, physical, rim, error

    def transport(self, free):
        wet = free>=self.geo.WET
        signature = (self.active.tobytes(), wet.tobytes())
        if signature != self.last_signature:
            g = self.g
            chosen = g.edge[self.active]
            strength = STRENGTH*g.length[self.active]/.1
            nodes = np.unique(chosen)
            # Attribute only extra conductance above direct terminal-to-terminal
            # links to the routes that traverse a dry junction.
            direct = {tuple(sorted(edge)):k for edge,k in zip(chosen, strength, strict=True) if wet[edge].all()}
            self.eff, self.mobility = effective_edges(chosen, strength, wet)
            self.route_dry_fraction = np.array([
                np.clip((k-direct.get(tuple(edge),0.))/k,0.,1.)
                for edge,k in zip(self.eff, self.mobility, strict=True)])
            self.dry_sites = int((~wet[nodes]).sum())
            self.last_signature = signature
        self.dry_count = self.dry_sites
        return self.eff, self.mobility


class Motion(prior.ReplayMotion):
    def __init__(self, seed, dt, refs, persistent, pump_off):
        super().__init__(seed, dt, refs, .25)
        self.persistent, self.pump_off = persistent, pump_off
        self.latched = set()
        self.record = Recorder()
        self.net = None

    def graph(self, g, normals, offsets):
        self.net = Network(g, self.geo, self.neck, normals, offsets, self.intervals, self.modes, self.blocked, motion=self)
        return self.net

    def rates(self, model, g, fluid, free, pressure, mobility, clearance, row, stress, seal, dt):
        net = self.net
        if self.pump_off and net.age>=PUMP_SWITCH-1e-10:
            row = dict(row, supply=np.zeros_like(row["supply"]))
        if not self.persistent:
            added = STRENGTH*g.length/.1 * net.active
            combined = mobility+added
            delta, bath, q, limiter = native_rates(model,g,fluid,free,pressure,combined,clearance,row,stress,seal,dt)
            net.virtual_flow = np.divide(q*added,combined,out=np.zeros_like(q),where=combined>0.)
            return delta,bath,q-net.virtual_flow,limiter

        edges, extra = net.transport(free)
        augmented = SimpleNamespace(edge=np.concatenate((g.edge,edges)),length=np.r_[g.length,np.zeros(len(edges))],
                                    areas=g.areas,rim=g.rim)
        delta,bath,q,limiter = native_rates(model,augmented,fluid,free,pressure,np.r_[mobility,extra],
                                           clearance,row,stress,seal,dt)
        net.virtual_flow = q[len(g.edge):]
        net.virtual_flow_via_dry = net.virtual_flow*net.route_dry_fraction
        return delta,bath,q[:len(g.edge)],limiter


def replay(seed, dt, persistent, pump_off):
    action = "retained" if persistent else "wet"
    pump = "off" if pump_off else "on"
    motion = None
    write = prior.early.write

    def factory(h, step, refs, _):
        nonlocal motion
        motion = Motion(h, step, refs, persistent, pump_off)
        return motion

    def rate_wrapper(*args):
        return motion.rates(*args)

    def save(_, row):
        r = motion.record
        assert len(r.after) == round(5./motion.small)+1
        path = HERE/"branches"/f"{seed}-{dt:g}-{action}-{pump}.json"
        write(path, dict(row, bridge_strength=STRENGTH, retained=persistent, pump_off=pump_off,
                         virtual_gross=r.virtual_gross, virtual_gross_after_t18=r.gross_after_switch,
                         dry_route_time=r.dry_route_time, peak_dry_sites=r.peak_dry_sites,
                         dry_route_gross=r.dry_route_gross, flow_via_dry=r.interior_dry_route_gross,
                         maximum_exchange_group=r.connected_peak,time_exchange_group_three=r.three_time,
                         exchange_trace=r.hist,exchange_tail=r.after))
        print(seed, dt, action, pump, "saved", flush=True)

    with patch.object(prior,"ReplayMotion",factory), patch.object(base,"rates",rate_wrapper), patch.object(prior.early,"write",save):
        prior.replay(seed, dt, .25)


def main():
    for path, digest in prior.PINS.items():
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError(f"Pinned input changed: {path}")
    (HERE/"branches").mkdir(exist_ok=True)
    tasks = [(seed, dt, retained, off) for seed in base.SEEDS for dt in (.5,.25)
             for retained in (False,True) for off in (False,True)]
    with ProcessPoolExecutor(max_workers=6) as pool:
        for job in as_completed([pool.submit(replay,*task) for task in tasks]):
            job.result()


if __name__=="__main__":
    main()
