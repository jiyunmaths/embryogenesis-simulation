"""Factorial geometry and film-pressure controls with finite water at every node."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"2026-12-05-unsupported-film-drainage"/"run.py"
PIN = "a0bc3aed286332c3cab45aecdd29bee2eec7c625a39ecb9bab52a7ec71e4f6f0"
if hashlib.sha256(SOURCE.read_bytes()).hexdigest()!=PIN:
    raise ValueError("Pinned pressure-driven model changed")
spec = importlib.util.spec_from_file_location("unsupported_film", SOURCE)
engine = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = engine
spec.loader.exec_module(engine)

prior, sparse, base = engine.prior, engine.sparse, engine.base
START, END, WATER_PL = engine.START, engine.END, engine.WATER_PL
ARMS = {
    "geometry": (True, None),
    "pressure": (False, "all"),
    "both": (True, "all"),
    "observed": (False, "observed"),
}
solve_pressure = engine.liquid_network


def terminal_heads(free, wet, reference, anchored, clamp):
    head = np.zeros(len(free))
    head[wet] = prior.LAPLACE*free[wet]**(-1/3)
    locked = wet if clamp=="all" else wet&anchored if clamp=="observed" else np.zeros_like(wet)
    head[locked] = reference[locked]
    return head


def ranked_routes(g, edges, safe, inverse, free, clear, cutoff, count, head):
    wet = (free>=cutoff)&(clear>=base.MARGIN)
    if wet.sum()<2:
        return None,[]
    target = int(np.argmax(np.where(wet,free,-1.)))
    traversable = free<cutoff
    traversable[target] = True
    a,b = edges.T
    use = safe&traversable[a]&traversable[b]
    graph = coo_matrix((inverse[use],(a[use],b[use])),shape=(len(wet),)*2).tocsr()
    distance,parent = dijkstra(graph+graph.T,directed=False,indices=target,return_predecessors=True)
    index = {tuple(sorted(edges[i])):int(i) for i in np.flatnonzero(use)}
    best = {}
    for e in np.flatnonzero(safe&(wet[a]^wet[b])):
        donor, relay = (a[e],b[e]) if wet[a[e]] else (b[e],a[e])
        drop = head[donor]-head[target]
        if drop<=0. or not np.isfinite(distance[relay]):
            continue
        item = (float(drop/(inverse[e]+distance[relay])),int(e),int(relay))
        if donor not in best or item>best[donor]:
            best[donor] = item
    paths = []
    for donor,(_,first,relay) in sorted(best.items(),key=lambda x:x[1],reverse=True)[:count]:
        chain = [first]
        while relay!=target:
            next_node = parent[relay]
            chain.append(index[tuple(sorted((relay,next_node)))])
            relay = next_node
        paths.append((g.pairs[donor],chain))
    return g.pairs[target],paths


def exchange_at_heads(edges, conductance, head, free, bulk, native_delta, floor, dt):
    a,b = edges.T
    drop = head[a]-head[b]
    donor = np.where(drop>=0.,a,b)
    sink = np.where(drop>=0.,b,a)
    want = dt*conductance*abs(drop)
    n = len(free)
    total = np.bincount(donor,want,minlength=n)
    available = np.maximum(0.,free+native_delta[:,0])
    limit = np.divide(available,total,out=np.ones(n),where=total>0.)
    amount = want*np.minimum(1.,limit[donor])
    updated = bulk+native_delta
    concentration = (updated[:,1]+floor)/(updated[:,0]+floor)
    moved_salt = amount*concentration[donor]
    delta = np.column_stack([np.bincount(sink,q,minlength=n)-np.bincount(donor,q,minlength=n)
                             for q in (amount,moved_salt)])
    return delta,np.copysign(amount,drop),float(limit.min(initial=1.))


def geometry_hash(graph, normals, offsets):
    check = hashlib.sha256(repr(graph.pairs).encode())
    for a in (graph.xyz,graph.areas,graph.normals,graph.edge,graph.length,graph.outer_base,normals,offsets):
        check.update(a.tobytes())
    return check.hexdigest()


class Network(engine.Network):
    def __init__(self,*args,motion):
        super().__init__(*args,motion=motion)
        self.unanchored_step = 0.
        self.unanchored_dry_step = 0.
        self.head_drops = 0.
        self.wet_range = 0.
        self.open_pairs = 0

    def state(self,free,clear):
        wet = (free>=self.geo.WET)&(clear>=base.MARGIN)
        m = self.motion
        if m.reference is None:
            assert abs(self.age-START)<1e-10 and wet.any()
            initial = prior.LAPLACE*free[wet]**(-1/3)
            m.reference = {self.g.pairs[i]:float(p) for i,p in zip(np.flatnonzero(wet),initial,strict=True)}
            m.fallback = float(np.median(initial))
        if not hasattr(self,"reference_vector"):
            self.anchored = np.fromiter((key in m.reference for key in self.g.pairs),dtype=bool)
            self.reference_vector = np.array([m.reference.get(key,m.fallback) for key in self.g.pairs])
        self.terminal = terminal_heads(free,wet,self.reference_vector,self.anchored,m.clamp)
        self.wet_range = float(np.ptp(self.terminal[wet])) if wet.any() else 0.
        if m.clamp is None:
            result = super().state(free,clear)
        else:
            def fixed(n,edges,mobility,wet_mask,_):
                assert np.array_equal(wet_mask,wet)
                return solve_pressure(n,edges,mobility,wet_mask,self.terminal)
            with patch.object(engine,"liquid_network",fixed):
                result = super().state(free,clear)
            np.testing.assert_array_equal(result[4][wet],self.terminal[wet])
        edges,mobility,dry,*_ = result
        self.last_edges,self.last_dry = edges,dry
        self.open_pairs = len(edges)
        if len(edges):
            a,b = edges.T
            active = mobility*dry
            self.head_drops = float(active@abs(self.terminal[a]-self.terminal[b])/active.sum()) if active.sum() else 0.
        else:
            self.head_drops = 0.
        return result


class Recorder(engine.Recorder):
    def __init__(self):
        super().__init__()
        self.anonymous = 0.
        self.anonymous_dry = 0.
        self.dry_head_flow = 0.
        self.first_late_flow = None

    def record(self,t,dt,net,owned,free,store,width,open_edge,q,rim,clear):
        super().record(t,dt,net,owned,free,store,width,open_edge,q,rim,clear)
        self.anonymous += net.unanchored_step
        self.anonymous_dry += net.unanchored_dry_step
        self.dry_head_flow += net.head_drops*net.dry_step
        if abs(2*t-round(2*t))<1e-9 and t>=START:
            self.inventory_trace[-1].update(wet_pressure_span_pa=net.wet_range, dry_head_pa=net.head_drops,
                                            linked_pairs=net.open_pairs, phase_geometry=net.motion.geometry_key)
        if t>=37.-1e-10 and self.first_late_flow is None:
            self.first_late_flow = self.flow_via_dry-net.dry_step


class Motion(engine.Motion):
    def __init__(self,step,arm,refs):
        super().__init__(step,1.,refs)
        self.frozen,self.clamp = ARMS[arm]
        self.record = Recorder()
        self.anchor_graph = None
        self.geometry_key = None
        self.geometries = set()
        self.reference = None

    def graph(self,g,normals,offsets):
        if self.angle_switched:
            if self.anchor_graph is None:
                self.anchor_graph = g
                self.anchor_bounds = (normals.copy(),offsets.copy())
            key = geometry_hash(g,normals,offsets)
            if self.frozen and self.geometries:
                assert g is self.anchor_graph and key in self.geometries
            self.geometries.add(key)
            self.geometry_key = key
        self.net = Network(g,self.geo,self.neck,normals,offsets,self.intervals,self.modes,self.blocked,motion=self)
        return self.net

    def move(self,sites,volume,fit,affine,strain,contact,fluid,rho,pol,dt,dry_volume):
        if self.frozen and self.anchor_graph is not None:
            assert contact is self.anchor_graph
            return sites,fit,self.anchor_bounds,affine
        return super().move(sites,volume,fit,affine,strain,contact,fluid,rho,pol,dt,dry_volume)

    def held_exchange(self,edges,mobility,free,bulk,delta,floor,dt):
        net = self.net
        out,signed,limit = exchange_at_heads(edges,mobility,net.terminal,free,bulk,delta,floor,dt)
        novel = (~net.anchored[edges]).any(axis=1)
        net.unanchored_step = float(abs(signed[novel]).sum())
        net.unanchored_dry_step = float(net.last_dry[novel]@abs(signed[novel]))
        return out,signed,limit

    def held_nomination(self,g,edges,safe,inverse,free,clear,cutoff,count):
        return ranked_routes(g,edges,safe,inverse,free,clear,cutoff,count,self.net.terminal)


def run(step,arm):
    refs = base.load()
    _,local,model,_,_ = refs
    motion = Motion(step,arm,refs)
    original_extract = model.extract
    original_exchange = prior.physical_exchange
    original_rank = sparse.ranked_routes
    allocator = prior.RetainingRemap(model.remap,motion.geo,lambda:motion.angle_switched,
                                     base.MARGIN,lambda:motion.net.age)

    def extract(*args):
        if motion.frozen and motion.anchor_graph is not None:
            return motion.anchor_graph
        return original_extract(*args)

    name=f"{step:g}-{arm}"
    print("start",name,flush=True)
    with patch.object(model,"hydraulic",motion.hydraulics),patch.object(model,"move",motion.move), \
         patch.object(model,"pocket_readout",motion.readout),patch.object(base,"rates",motion.rates), \
         patch.object(model,"remap",allocator),patch.object(model,"extract",extract), \
         patch.object(prior,"physical_exchange",motion.held_exchange if motion.clamp else original_exchange), \
         patch.object(sparse,"ranked_routes",motion.held_nomination if motion.clamp else original_rank):
        result,_,_,_ = model.run(prior.SEED,"full",step,end=END)
    result.update(base.scores(motion,result))
    r,net = motion.record,motion.net
    last = r.individual(net.g,END,net.last_owned,net.last_free,net.last_clear,net.last_free>=motion.geo.WET)
    rows = [*r.individual_tail,last]
    assert abs(motion.charged-motion.released-net.inventory)<1e-10
    assert max(motion.balance)<1e-12 and r.balance<1e-9 and result["snapshots"][-1]["t"]==END
    assert len(rows)==round((END-31.)/motion.small)+1
    assert (len(motion.geometries)==1)==motion.frozen
    result.update(intervention=arm,step=step,hydraulic_dt=motion.small,final_bulk=last,
                  trace=[*r.trace,last],tail=rows,inventory_trace=r.inventory_trace,choices=motion.choices,
                  initial_film_heads=[(key,p) for key,p in sorted(motion.reference.items())],
                  median_fallback_pa=motion.fallback,distinct_geometries=len(motion.geometries),
                  peak_gap_nm=r.peak_gap,peak_aspect=r.peak_aspect,peak_filled=r.peak_count,
                  peak_complete_routes=r.peak_complete_routes,open_time=r.open_time,
                  peak_stored_pl=r.peak_cost*WATER_PL,final_stored_pl=net.inventory*WATER_PL,
                  charged_pl=motion.charged*WATER_PL,released_pl=motion.released*WATER_PL,
                  gross_flow_pl=motion.film_water*WATER_PL,via_dry_pl=r.flow_via_dry*WATER_PL,
                  late_via_dry_pl=(r.flow_via_dry-r.first_late_flow)*WATER_PL,
                  exchange_with_unanchored_pl=r.anonymous*WATER_PL,relay_with_unanchored_pl=r.anonymous_dry*WATER_PL,
                  dry_flow_time=r.active_time,flow_weighted_relay_head_pa=(
                      r.dry_head_flow/r.flow_via_dry if r.flow_via_dry>0. else 0.),
                  net_to_final_pl=r.directed_inflow.get(last["label"],0.)*WATER_PL,
                  exchange_error=motion.balance.tolist(),reallocated_pl=float(allocator.retained[0])*WATER_PL,
                  remap_events=allocator.events,remap_error=allocator.max_residual)
    local.screen.save(HERE/"branches"/f"{name}.json",result)
    print("completed",name,last["share"],result["via_dry_pl"],result["late_via_dry_pl"],flush=True)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=8)
    args=p.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for job in as_completed([pool.submit(run,step,arm) for step in sparse.STEPS for arm in ARMS]):
            job.result()
