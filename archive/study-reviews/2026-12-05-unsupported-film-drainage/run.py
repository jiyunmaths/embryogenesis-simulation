"""Open and close charged films under Laplace pressure, contact load and wall tension."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.sparse.linalg import spsolve

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"2026-12-05-sparse-film-drainage"/"run.py"
PIN = "843bd5c2a0ec53487606073049c7ced5b0b3dc4fea14aa76ebf91f7259c6257c"
if hashlib.sha256(SOURCE.read_bytes()).hexdigest()!=PIN:
    raise ValueError("Pinned charged film source changed")
spec = importlib.util.spec_from_file_location("charged_sparse_film", SOURCE)
sparse = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = sparse
spec.loader.exec_module(sparse)
prior, physical, base, film = sparse.prior, sparse.physical, sparse.base, sparse.film
START,END = sparse.START,sparse.END
WATER_PL = sparse.WATER_PL
LOADS = (.5,1.,1.5)
ENTRY = float(physical.CAPTURE)
TENSION = 1000.*physical.TENSION   # Pa micrometres


def advance_gap(h, pressure, load, stiffness, length, dt):
    """Advance constant-net-load squeeze mobility, bounded by wall equilibrium."""
    drive = pressure-load-stiffness*h
    equilibrium = np.divide(pressure-load, stiffness, out=np.full_like(h,np.inf), where=stiffness>0.)
    equilibrium = np.maximum(0.,equilibrium)
    ratio = 1.-2.*dt*prior.CLOCK*drive*h**2/(3.*physical.VISCOSITY*length**2)
    raw = np.divide(h,np.sqrt(np.maximum(ratio,1e-60)))
    return np.where(drive>=0.,np.minimum(raw,equilibrium),np.maximum(raw,equilibrium))


def liquid_network(n, edges, conductance, wet, terminal_pressure):
    """Return dry-node pressures and nearby wet sources in the axial network."""
    a,b = edges.T
    one = coo_matrix((conductance,(a,b)),shape=(n,n)).tocsr()
    adj = one+one.T
    pressure = terminal_pressure.copy()
    source = np.full(n,-1,dtype=int)
    source[wet] = np.flatnonzero(wet)
    if not (len(edges) and wet.any()):
        return pressure,source,adj
    _,label = connected_components(adj,directed=False)
    linked = np.unique(edges)
    actual = linked[wet[linked]]
    if not len(actual):
        return pressure,source,adj
    interior = linked[~wet[linked]&np.isin(label[linked],label[actual])]
    if len(interior):
        lap = diags(np.asarray(adj.sum(axis=1)).ravel(),format="csr")-adj
        pressure[interior] = spsolve(lap[interior][:,interior].tocsc(),adj[interior]@pressure)
    resist = adj.copy()
    resist.data = 1./resist.data
    _,_,near = dijkstra(resist,directed=False,indices=actual,min_only=True,return_predecessors=True)
    on = near>=0
    source[on] = near[on]
    return pressure,source,adj


class Network(sparse.Network):
    def __init__(self,*args,motion):
        prior.Network.__init__(self,*args)
        self.motion = motion
        self.bank = None
        self.active_edges = np.empty(0,dtype=int)
        self.diagnostic = (0,0.,0.,0)
        self.gap_stats = (0.,0.,0.,0,0.)
        if not motion.angle_switched:
            return
        scale = physical.RADIUS/(np.cbrt(3.*self.g.dry_volume/(4.*np.pi))/self.geo.R0)
        length,width,margin = film.geometry(self.g,self.normals,self.offsets,0.)
        self.length,self.width = scale*length,scale*width
        self.safe = (margin>=base.MARGIN)&(length>0.)&(width>0.)
        open_width = (2.*(margin-base.MARGIN)+width)*scale
        self.max_gap = np.sqrt(np.maximum(0.,open_width**2-self.width**2))*self.safe
        self.safe &= self.max_gap>=ENTRY
        self.cross_area = self.width*self.length/prior.WATER
        self.capacity = self.cross_area*self.max_gap
        self.inverse_mobility = np.divide(12.*physical.VISCOSITY*self.length*prior.WATER,
                                         self.width*prior.CLOCK,out=np.full(len(length),np.inf),where=self.safe)
        self.stiffness = np.divide(6.*TENSION,self.width**2,out=np.zeros(len(width)),where=self.safe)
        area = self.g.areas
        face = area[self.g.edge].mean(axis=1)
        n_cells = len(np.unique(self.g.cells))
        cell_radius = physical.RADIUS/np.cbrt(n_cells)
        factor = np.clip(np.sqrt(np.median(area)/np.maximum(face,1e-30)),.5,2.)
        self.load = ((0. if motion.load_factor is None else motion.load_factor)
                     *2.*TENSION/cell_radius*factor)
        self.key_index = {key:i for i,key in enumerate(self.keys) if self.safe[i]}
        self.pocket_index = {key:i for i,key in enumerate(self.g.pairs)}
        self.bank = np.array([motion.bank.get(key,(0.,0.)) for key in self.keys])
        self.configure()
        self.motion.released += max(0.,sum(v[0] for v in motion.bank.values())-
                                    float(self.bank[:,0].sum()))

    def state(self,free,clear):
        ix = self.active_edges
        h = self.bank[ix,0]/self.cross_area[ix]
        flowing = h>=ENTRY*(1.-1e-10)
        chosen = ix[flowing]
        wet = (free>=self.geo.WET)&(clear>=base.MARGIN)
        previous_pressure = np.zeros(len(free))
        previous_pressure[wet] = prior.LAPLACE*free[wet]**(-1/3)
        p,source,adj = liquid_network(len(free),self.g.edge[chosen],
                                      h[flowing]**3/self.inverse_mobility[chosen],wet,previous_pressure)
        edges,mobility = prior.routes.reduce_routes(adj,np.flatnonzero(wet))
        direct = np.asarray(adj[edges[:,0],edges[:,1]]).ravel() if len(edges) else np.empty(0)
        dry = np.clip(1.-direct/mobility,0.,1.)
        hydrated = set(chosen)
        full_routes = sum(all(key in self.key_index and self.key_index[key] in hydrated for key in chain)
                          for _,chain in self.motion.plan)
        self.diagnostic = (len(chosen),self.inventory,self.inventory,self.connected_routes)
        self.gap_stats = (1000.*float(h.max(initial=0.)),
                          1000.*float(np.median(h[flowing])) if len(chosen) else 0.,
                          float(np.max(h/self.width[ix],initial=0.)),
                          full_routes,float(np.max(self.load[ix],initial=0.)))
        return edges,mobility,dry,h,p,source

    def change(self,h,p,source,free,bulk,delta,floor,dt):
        ix = self.active_edges
        if not len(ix):
            return
        ends = self.g.edge[ix]
        accessible = source[ends]>=0
        pressures = np.where(accessible,p[ends],-np.inf)
        proper_source = source[ends[np.arange(len(ix)),np.argmax(pressures,axis=1)]]
        linked = accessible.any(axis=1)
        # Closing patch pressures are averaged over its two ports. Prior to
        # invasion the fluid is only connected at its upstream port.
        load, stiffness = self.load[ix],self.stiffness[ix]
        mean = np.where(accessible,p[ends],0.).sum(axis=1)/np.maximum(1,accessible.sum(axis=1))
        seed_pressure = np.maximum(pressures.max(axis=1),0.)
        opening = (h<ENTRY*(1.-1e-10))&linked
        candidate = advance_gap(h,mean,load,stiffness,self.length[ix],dt)
        seed = seed_pressure>=load+stiffness*ENTRY
        trial = np.where(opening,np.where(seed,ENTRY,0.),candidate)
        trial = np.where((trial<ENTRY*(1.-1e-10))&(trial<h)&linked,0.,trial)
        trial = np.where(linked,np.minimum(trial,self.max_gap[ix]),h)
        target = trial*self.cross_area[ix]
        old = self.bank[ix].copy()
        retained = np.divide(target,old[:,0],out=np.ones(len(ix)),where=old[:,0]>0.)
        self.bank[ix] *= np.minimum(1.,retained)[:,None]
        self.motion.released += float(np.sum(old[:,0]-self.bank[ix,0]))
        amount, debit = sparse.charge(ends,target,self.bank[ix],proper_source,
                                      free+delta[:,0],bulk+delta,floor)
        self.bank[ix] += amount
        self.motion.charged += float(amount[:,0].sum())
        delta += debit
        self.refresh_storage()


class Recorder(sparse.Recorder):
    def __init__(self):
        super().__init__()
        self.peak_gap = 0.
        self.peak_transit_gap = 0.
        self.peak_aspect = 0.
        self.peak_complete_routes = 0
        self.open_time = 0.

    def record(self,t,dt,net,owned,free,store,width,open_edge,q,rim,clear):
        super().record(t,dt,net,owned,free,store,width,open_edge,q,rim,clear)
        if t<START:
            return
        gap,median,aspect,complete,max_load = net.gap_stats
        self.peak_gap = max(self.peak_gap,gap)
        self.peak_aspect = max(self.peak_aspect,aspect)
        self.peak_complete_routes = max(self.peak_complete_routes,complete)
        if net.dry_step>1e-13:
            self.peak_transit_gap = max(self.peak_transit_gap,gap)
        if net.diagnostic[0]:
            self.open_time += dt
        if abs(2*t-round(2*t))<1e-9:
            self.inventory_trace[-1].update(max_gap_nm=gap,median_conducting_nm=median,
                                            completed_routes=complete,max_contact_load_pa=max_load)


class Motion(sparse.Motion):
    def __init__(self,step,load,refs):
        super().__init__(step,8,True,refs)
        self.load_factor = load
        self.record = Recorder()

    def graph(self,g,normals,offsets):
        self.net = Network(g,self.geo,self.neck,normals,offsets,self.intervals,self.modes,self.blocked,motion=self)
        return self.net

    def rates(self,model,g,fluid,free,pressure,mobility,clearance,row,stress,seal,dt):
        net = self.net
        bulk = fluid if net.bank is None else fluid-net.held
        delta,bath,q,limit = prior.native_rates(model,g,bulk,free,pressure,mobility,clearance,row,stress,seal,dt)
        if net.bank is None:
            return delta,bath,q,limit
        if self.load_factor is None:
            net.gap_stats = (0.,0.,0.,0,0.)
            return delta,bath,q,limit
        edges,mobility,dry,h,p,source = net.state(free,clearance)
        extra,amount,limiter = prior.physical_exchange(edges,mobility,free,bulk,delta,model.FILM,dt)
        net.net_step = extra[:,0]
        net.dry_step = float(dry@np.abs(amount))
        self.film_water += float(np.abs(amount).sum())
        self.lowest_film_limiter = min(self.lowest_film_limiter,limiter)
        delta += extra
        rank_tick = np.floor(2.*net.age+1e-9)/2.
        # Integrate existing films using their old geometry and release the
        # remaining liquid when the route list is renewed for the next step.
        net.change(h,p,source,free,bulk,delta,model.FILM,dt)
        if rank_tick>self.last_rank:
            lead,paths = sparse.ranked_routes(g,g.edge,net.safe,net.inverse_mobility,free,clearance,self.geo.WET,self.cap)
            if paths:
                self.plan = [(donor,[net.keys[e] for e in chain]) for donor,chain in paths]
                before = net.inventory
                net.configure()
                self.released += max(0.,before-net.inventory)
            self.choices.append(dict(t=float(net.age), lead=lead, renewed=bool(paths),
                                     paths=len(self.plan), intact=net.connected_routes))
            self.last_rank = rank_tick
        self.balance = np.maximum(self.balance,abs(delta.sum(axis=0)-bath))
        return delta,bath,q,limit


def run(step,load):
    refs = base.load()
    _,local,model,_,_ = refs
    motion = Motion(step,load,refs)
    allocator = prior.RetainingRemap(model.remap,motion.geo,lambda:motion.angle_switched,
                                     base.MARGIN,lambda:motion.net.age)
    name = f"{step:g}-{'sealed' if load is None else format(load,'g')}"
    print("start",name,flush=True)
    with patch.object(model,"hydraulic",motion.hydraulics),patch.object(model,"move",motion.move), \
         patch.object(model,"pocket_readout",motion.readout),patch.object(base,"rates",motion.rates), \
         patch.object(model,"remap",allocator):
        result,_,_,_ = model.run(prior.SEED,"full",step,end=END)
    result.update(base.scores(motion,result))
    r,net = motion.record,motion.net
    last = r.individual(net.g,END,net.last_owned,net.last_free,net.last_clear,net.last_free>=motion.geo.WET)
    rows = [*r.individual_tail,last]
    assert abs(motion.charged-motion.released-net.inventory)<1e-10
    assert max(motion.balance)<1e-12 and r.balance<1e-9 and result["snapshots"][-1]["t"]==END
    assert len(rows)==round((END-31.)/motion.small)+1
    result.update(load_factor=load,step=step,hydraulic_dt=motion.small,final_bulk=last,
                  trace=[*r.trace,last],tail=rows,inventory_trace=r.inventory_trace,
                  choices=motion.choices,peak_filled=r.peak_count,peak_gap_nm=r.peak_gap,
                  peak_aspect=r.peak_aspect,peak_transit_gap_nm=r.peak_transit_gap,
                  peak_complete_routes=r.peak_complete_routes,open_time=r.open_time,
                  peak_stored_pl=r.peak_cost*WATER_PL,final_stored_pl=net.inventory*WATER_PL,
                  charged_pl=motion.charged*WATER_PL,released_pl=motion.released*WATER_PL,
                  gross_flow_pl=motion.film_water*WATER_PL,via_dry_pl=r.flow_via_dry*WATER_PL,
                  dry_flow_time=r.active_time,net_to_final_pl=r.directed_inflow.get(last["label"],0.)*WATER_PL,
                  exchange_error=motion.balance.tolist(),reallocated_pl=float(allocator.retained[0])*WATER_PL,
                  remap_events=allocator.events,remap_error=allocator.max_residual)
    local.screen.save(HERE/"branches"/f"{name}.json",result)
    print("completed",name,last["share"],r.peak_gap,r.flow_via_dry*WATER_PL,flush=True)


if __name__=="__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=8)
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for job in as_completed([pool.submit(run,step,load)
                                  for step in sparse.STEPS for load in (*LOADS,None)]):
            job.result()
