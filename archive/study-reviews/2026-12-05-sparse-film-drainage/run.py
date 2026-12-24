"""Conservatively charge sparse pressure-selected film routes in live history 1314."""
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
SOURCE = HERE.parent/"2026-12-04-parallel-physical-drainage"
PINS = {
    "run.py": "a9a5b08e18fe24357da444aa91404c6c4f48bf679bad30490c8935fcf29d1751",
    "retaining_remap.py": "c65742d7e091f4500a6bc1af7a3e9a2afbb21c0b426bbe6d582c47d4a005a92e",
}
for name, expected in PINS.items():
    if hashlib.sha256((SOURCE/name).read_bytes()).hexdigest()!=expected:
        raise ValueError(f"Pinned predecessor changed: {name}")
sys.path.insert(0, str(SOURCE))
spec = importlib.util.spec_from_file_location("physical_drainage", SOURCE/"run.py")
prior = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = prior
spec.loader.exec_module(prior)

base, film, physical = prior.base, prior.film, prior.physical
START, END, GAP_UM = prior.START, 42., .1
CAPS = (8, 16)
STEPS = prior.STEPS
WATER_PL = prior.WATER/1000.


def ranked_routes(g, edges, safe, inverse_mobility, free, clear, wet_threshold, count):
    """Pick one minimum-resistance dry relay per donor, then rank their flux."""
    wet = (free>=wet_threshold)&(clear>=base.MARGIN)
    if wet.sum()<2:
        return None, []
    target = int(np.argmax(np.where(wet, free, -1.)))
    traversable = free<wet_threshold
    traversable[target] = True
    a,b = edges.T
    use = safe&traversable[a]&traversable[b]
    graph = coo_matrix((inverse_mobility[use], (a[use],b[use])), shape=(len(free),)*2).tocsr()
    distance,parent = dijkstra(graph+graph.T, directed=False, indices=target, return_predecessors=True)
    index = {tuple(sorted(edges[i])):int(i) for i in np.flatnonzero(use)}
    head = np.zeros(len(free))
    head[wet] = prior.LAPLACE*free[wet]**(-1/3)-prior.LAPLACE*free[target]**(-1/3)
    best = {}
    for e in np.flatnonzero(safe&(wet[a]^wet[b])):
        donor, relay = (a[e],b[e]) if wet[a[e]] else (b[e],a[e])
        if head[donor]<=0. or not np.isfinite(distance[relay]):
            continue
        rate = head[donor]/(inverse_mobility[e]+distance[relay])
        item = (float(rate), int(e), int(relay))
        if donor not in best or item>best[donor]:
            best[donor] = item
    paths = []
    for donor, (_, first, relay) in sorted(best.items(), key=lambda x:x[1], reverse=True)[:count]:
        chain = [first]
        while relay!=target:
            prev = parent[relay]
            chain.append(index[tuple(sorted((relay,prev)))])
            relay = prev
        paths.append((g.pairs[donor], chain))
    return g.pairs[target], paths


def owners(edges, bank, n):
    return np.column_stack([film.ownership(edges, bank[:,i], n) for i in (0,1)])


def charge(edges, capacity, bank, suppliers, free, bulk, floor):
    """Move a bounded amount from each donor into its prescribed film bank."""
    requested = np.maximum(0., capacity-bank[:,0])*(suppliers>=0)
    donor = np.maximum(0, suppliers)
    want = np.bincount(donor, requested, minlength=len(free))
    fraction = np.divide(np.maximum(0., free), want, out=np.ones_like(free), where=want>0.)
    water = requested*np.minimum(1., fraction[donor])
    concentration = (bulk[:,1]+floor)/(bulk[:,0]+floor)
    amount = np.column_stack((water, water*concentration[donor]))
    withdrew = np.column_stack([np.bincount(donor, amount[:,i], minlength=len(free)) for i in (0,1)])
    return amount, owners(edges, amount, len(free))-withdrew


class Network(prior.Network):
    def __init__(self, *args, motion):
        super().__init__(*args)
        self.motion = motion
        self.bank = None
        self.active_edges = np.empty(0,dtype=int)
        self.diagnostic = (0,0.,0.,0)
        if not motion.angle_switched:
            return
        scale = physical.RADIUS/(np.cbrt(3.*self.g.dry_volume/(4.*np.pi))/self.geo.R0)
        length,breadth,margin = film.geometry(self.g,self.normals,self.offsets,GAP_UM/scale)
        self.safe = (margin>=base.MARGIN)&(length>0.)&(breadth>0.)
        self.capacity = np.where(self.safe, breadth*length*scale**2*GAP_UM/prior.WATER, 0.)
        self.inverse_mobility = np.divide(12.*physical.VISCOSITY*length*prior.WATER,
                                         breadth*GAP_UM**3*prior.CLOCK,
                                         out=np.full(len(length), np.inf), where=self.safe)
        self.key_index = {key:i for i,key in enumerate(self.keys) if self.safe[i]}
        self.pocket_index = {key:i for i,key in enumerate(self.g.pairs)}
        self.bank = np.array([motion.bank.get(key,(0.,0.)) for key in self.keys])
        self.configure()
        self.motion.released += max(0., sum(v[0] for v in motion.bank.values())-
                                    float(self.bank[:,0].sum()))

    def configure(self):
        supplier = {}
        self.connected_routes = 0
        for donor, chain in self.motion.plan:
            if all(key in self.key_index for key in chain):
                self.connected_routes += 1
                for key in chain:
                    supplier.setdefault(self.key_index[key], self.pocket_index.get(donor,-1))
        self.active_edges = np.array(sorted(supplier),dtype=int)
        self.suppliers = np.array([supplier[i] for i in self.active_edges],dtype=int)
        active_capacity = np.zeros(len(self.bank))
        active_capacity[self.active_edges] = self.capacity[self.active_edges]
        factor = np.divide(active_capacity, self.bank[:,0], out=np.ones(len(self.bank)),
                           where=self.bank[:,0]>0.)
        self.bank *= np.minimum(1.,factor)[:,None]
        self.refresh_storage()
        self.signature = None

    def refresh_storage(self):
        self.held = owners(self.g.edge, self.bank, len(self.g.pairs))
        self.inventory = float(self.bank[:,0].sum())

    def recover(self, owned, t):
        if self.bank is None:
            return super().recover(owned,t)
        bulk = owned-self.held[:,0]
        if bulk.min(initial=0.) < -1e-11:
            raise ValueError(("Film water exceeded owner inventory",t,float(bulk.min())))
        result = super().recover(np.maximum(0.,bulk),t)
        self.last_owned = owned
        return result

    def get_network(self, wet):
        active = self.active_edges
        full = (self.bank[active,0]>=self.capacity[active]*(1.-1e-10)
                if self.motion.paid else np.ones(len(active),dtype=bool))
        chosen = active[full]
        signature = wet.tobytes(), chosen.tobytes()
        self.diagnostic = (len(chosen),self.inventory,float(self.capacity[active].sum()),self.connected_routes)
        if signature != self.signature:
            a,b = self.g.edge[chosen].T
            one = coo_matrix((1./self.inverse_mobility[chosen], (a,b)), shape=(len(wet),)*2).tocsr()
            adjacency = one+one.T
            edges,mobility = prior.routes.reduce_routes(adjacency,np.flatnonzero(wet))
            direct = (np.asarray(adjacency[edges[:,0],edges[:,1]]).ravel() if len(edges) else np.empty(0))
            self.reduced = edges,mobility,np.clip(1.-direct/mobility,0.,1.)
            self.signature = signature
        return self.reduced

    def export(self):
        if self.bank is not None:
            self.motion.bank = {self.keys[i]:tuple(self.bank[i]) for i in np.flatnonzero(self.bank[:,0])}
        return super().export()


class Recorder(prior.Recorder):
    def __init__(self):
        super().__init__()
        self.inventory_trace = []
        self.peak_count = 0
        self.peak_routes = 0
        self.peak_cost = 0.
        self.peak_potential = 0.
        self.active_time = 0.

    def record(self,t,dt,net,owned,free,store,width,open_edge,q,rim,clear):
        super().record(t,dt,net,owned,free,store,width,open_edge,q,rim,clear)
        if t<START:
            return
        count,current,capacity,routes = net.diagnostic
        self.peak_count = max(self.peak_count,count)
        self.peak_routes = max(self.peak_routes,routes)
        self.peak_cost = max(self.peak_cost,current)
        self.peak_potential = max(self.peak_potential,capacity)
        if net.dry_step>1e-13:
            self.active_time += dt
        if abs(2*t-round(2*t))<1e-9:
            self.inventory_trace.append(dict(t=t, strips=count, routes=routes, stored_pl=current*WATER_PL,
                                             capacity_pl=capacity*WATER_PL, dry_transfer_pl=self.flow_via_dry*WATER_PL))


class Motion(prior.Motion):
    def __init__(self,step,cap,paid,refs):
        super().__init__(step,100.,refs,False)
        self.cap,self.paid = cap,paid
        self.record = Recorder()
        self.bank = {}
        self.plan = []
        self.last_rank = -1.
        self.choices = []
        self.charged = 0.
        self.released = 0.

    def graph(self,g,normals,offsets):
        self.net = Network(g,self.geo,self.neck,normals,offsets,self.intervals,self.modes,self.blocked,motion=self)
        return self.net

    def rates(self,model,g,fluid,free,pressure,mobility,clearance,row,stress,seal,dt):
        net = self.net
        bulk = fluid if net.bank is None else fluid-net.held
        delta,bath,q,limit = prior.native_rates(model,g,bulk,free,pressure,mobility,clearance,row,stress,seal,dt)
        if net.bank is None:
            return delta,bath,q,limit
        wet = (free>=self.geo.WET)&(clearance>=base.MARGIN)
        edges,mobility,dry = net.get_network(wet)
        extra,amount,limiter = prior.physical_exchange(edges,mobility,free,bulk,delta,model.FILM,dt)
        net.net_step = extra[:,0]
        net.dry_step = float(dry@np.abs(amount))
        self.film_water += float(np.abs(amount).sum())
        self.lowest_film_limiter = min(self.lowest_film_limiter,limiter)
        delta += extra
        rank_tick = np.floor(2.*net.age+1e-9)/2.
        if rank_tick>self.last_rank:
            lead, paths = ranked_routes(g,g.edge,net.safe,net.inverse_mobility,free,clearance,self.geo.WET,self.cap)
            if paths:
                self.plan = [(donor,[net.keys[e] for e in chain]) for donor,chain in paths]
                before = net.inventory
                net.configure()
                self.released += max(0.,before-net.inventory)
            self.choices.append(dict(t=float(net.age), lead=lead, renewed=bool(paths),
                                     paths=len(self.plan), intact=net.connected_routes))
            self.last_rank = rank_tick
        if self.paid and len(net.active_edges):
            ix = net.active_edges
            inflow, charge_delta = charge(g.edge[ix],net.capacity[ix],net.bank[ix],net.suppliers,
                                          free+delta[:,0],bulk+delta,model.FILM)
            if inflow[:,0].any():
                net.bank[ix] += inflow
                net.refresh_storage()
                self.charged += float(inflow[:,0].sum())
                delta += charge_delta
        self.balance = np.maximum(self.balance,abs(delta.sum(axis=0)-bath))
        return delta,bath,q,limit


def run(step,cap,paid):
    refs = base.load()
    _,local,model,_,_ = refs
    motion = Motion(step,cap,paid,refs)
    allocator = prior.RetainingRemap(model.remap,motion.geo,lambda:motion.angle_switched,
                                     base.MARGIN,lambda:motion.net.age)
    name = f"{step:g}-{cap}-{'paid' if paid else 'zero'}"
    print("start", name, flush=True)
    with patch.object(model,"hydraulic",motion.hydraulics),patch.object(model,"move",motion.move), \
         patch.object(model,"pocket_readout",motion.readout),patch.object(base,"rates",motion.rates), \
         patch.object(model,"remap",allocator):
        result,_,_,_ = model.run(prior.SEED,"full",step,end=END)
    result.update(base.scores(motion,result))
    r,net = motion.record,motion.net
    last = r.individual(net.g,END,net.last_owned,net.last_free,net.last_clear,net.last_free>=motion.geo.WET)
    rows = [*r.individual_tail,last]
    stored = net.inventory
    assert abs(motion.charged-motion.released-stored)<1e-10
    assert max(motion.balance)<1e-12 and r.balance<1e-9 and result["snapshots"][-1]["t"]==END
    assert len(rows)==round((END-31.)/motion.small)+1
    result.update(route_cap=cap,paid=paid,step=step,hydraulic_dt=motion.small,
                  final_bulk=last,trace=[*r.trace,last],tail=rows,inventory_trace=r.inventory_trace,
                  choices=motion.choices,peak_filled=r.peak_count,peak_routes=r.peak_routes,
                  peak_stored_pl=r.peak_cost*WATER_PL,peak_required_pl=r.peak_potential*WATER_PL,
                  final_stored_pl=stored*WATER_PL,charged_pl=motion.charged*WATER_PL,
                  released_pl=motion.released*WATER_PL,
                  gross_flow_pl=motion.film_water*WATER_PL,via_dry_pl=r.flow_via_dry*WATER_PL,
                  dry_flow_time=r.active_time,net_to_final_pl=r.directed_inflow.get(last["label"],0.)*WATER_PL,
                  exchange_error=motion.balance.tolist(),reallocated_pl=float(allocator.retained[0])*WATER_PL,
                  remap_events=allocator.events,remap_error=allocator.max_residual)
    local.screen.save(HERE/"branches"/f"{name}.json",result)
    print("completed",name,last["share"],r.peak_cost*WATER_PL,flush=True)


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--caps",nargs="+",type=int,choices=CAPS,default=CAPS)
    args = p.parse_args()
    (HERE/"branches").mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for job in as_completed([pool.submit(run,step,cap,paid)
                                  for step in STEPS for cap in args.caps for paid in (True,False)]):
            job.result()
