"""Couple capillary film growth, stored water and drainage to live 3D contacts."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent
PINS = {
    "live-curvature-cavity": "38fda62ce7dc7074f38b747a67c16981593166fcc61acc4cfbd67c173ccd127a",
    "pocket-drainage-reach": "1761c22c1915c47349302b9bfbb7d9268734a4bd48b2e40e86bab6d2c5406717",
}
GAPS = (.004, .007)
START = 18.
DEWET = 1.5


def load(name,path):
    spec = importlib.util.spec_from_file_location(name,path)
    obj = importlib.util.module_from_spec(spec)
    sys.modules[name] = obj
    spec.loader.exec_module(obj)
    return obj


def reference(name):
    path = ARCHIVE/f"2026-12-04-{name}"/"run.py"
    if hashlib.sha256(path.read_bytes()).hexdigest()!=PINS[name]:
        raise ValueError(f"Pinned source changed: {path}")
    return load(name.replace("-","_"),path)


live = reference("live-curvature-cavity")
routes = reference("pocket-drainage-reach")
base = live.base
native_rates = base.rates


def geometry(g, normals, offsets, gap):
    """Length and minimum envelope margin of a narrow two-segment contact strip."""
    a,b = g.edge.T
    p,q = g.xyz[a],g.xyz[b]
    n,m = g.normals[a],g.normals[b]
    direction = np.cross(n,m)
    direction /= np.linalg.norm(direction,axis=1)[:,None]
    reverse = (np.einsum("ij,ij->i",direction,q-p)*(g.z[:,1]-g.z[:,0]))<0.
    direction[reverse] *= -1.
    matrix = np.stack((n,m,direction),axis=1)
    rhs = np.column_stack((np.einsum("ij,ij->i",n,p),np.einsum("ij,ij->i",m,q),
                           np.einsum("ij,ij->i",direction,p)-g.z[:,0]))
    origin = np.linalg.solve(matrix,rhs[...,None])[...,0]
    bend = ((g.d[:,1]*g.z[:,0]+g.d[:,0]*g.z[:,1])
            /np.maximum(g.d.sum(axis=1),1e-30))
    seam = origin+np.clip(bend,0.,g.length)[:,None]*direction
    length = np.linalg.norm(p-seam,axis=1)+np.linalg.norm(q-seam,axis=1)
    breadth = np.minimum(g.length,.04)
    margin = (offsets-np.maximum(np.maximum(p@normals.T,q@normals.T),seam@normals.T)).min(axis=1)
    margin -= .5*np.hypot(breadth,gap)
    return length,breadth,margin


def film_growth(film, capacity, length, supply, pressure, free_remaining, gap, dt):
    """Grow supplied films and charge donors without withdrawing stored water."""
    supplied = supply>=0
    donor = np.maximum(supply,0)
    filled = np.divide(film,capacity,out=np.zeros_like(film),where=capacity>0.)
    new_length = np.sqrt((filled*length)**2+.05*(gap/.004)**2*dt*(1.+pressure[donor]))
    want = np.where(supplied, np.maximum(0.,capacity*np.minimum(new_length/np.maximum(length,1e-30),1.)-film),0.)
    by_donor = np.bincount(donor,want,minlength=len(free_remaining))
    scale = np.divide(free_remaining,by_donor,out=np.ones_like(free_remaining),where=by_donor>0.)
    taken = want*np.minimum(1.,scale[donor])
    retained = np.where(supplied,film,film*np.exp(-dt/DEWET))
    return np.minimum(capacity,retained+taken),donor,taken


def ownership(edges, amounts, n):
    return .5*np.bincount(edges.ravel(),np.repeat(amounts,2),minlength=n)


class Network(live.Network):
    def __init__(self,*args,motion):
        super().__init__(*args)
        self.motion = motion
        self.enabled = motion.angle_switched
        self.film = np.zeros(len(self.keys))
        self.signature = None
        if self.enabled:
            self.length,self.breadth,self.margin = geometry(self.g,self.normals,self.offsets,motion.gap)
            self.capacity = np.where(self.margin>=base.MARGIN,
                                     self.length*self.breadth*motion.gap/(.01*self.g.dry_volume),0.)
            carry = np.array([motion.films.get(k,0.) for k in self.keys])
            self.film = np.minimum(carry,self.capacity)
            motion.geometry_release += max(0.,sum(motion.films.values())-float(self.film.sum()))
            self.conductance = np.where(self.capacity>0.,
                .08*(self.breadth/.02)*(motion.gap/.01)**3*(.02/np.maximum(self.length,.02)),0.)

    def recover(self,owned,t):
        held = ownership(self.g.edge,self.film,len(owned))
        remaining = owned-held
        if remaining.min(initial=0.) < -1e-11:
            raise ValueError(("Film storage exceeds owner inventory",t,float(remaining.min())))
        free,store,clear,width,area,mobility,rim,error = super().recover(np.maximum(remaining,0.),t)
        self.film_balance = float(abs(free+held+ownership(self.g.edge,store,len(owned))-owned).max(initial=0.))
        self.last = dict(owned=owned,free=free,clear=clear)
        return free,store,clear,width,area,mobility,rim,max(error,self.film_balance)

    def network(self,free,clear):
        wet = (free>=self.geo.WET)&(clear>=base.MARGIN)
        full = (self.capacity>0.)&(self.film>=self.capacity*(1.-1e-10))
        signature = (wet.tobytes(),full.tobytes())
        if signature != self.signature:
            graph = self.g
            n = len(wet)
            a,b = graph.edge[full].T
            flow = coo_matrix((self.conductance[full],(a,b)),shape=(n,n)).tocsr()
            flow = flow+flow.T
            terminals = np.flatnonzero(wet)
            self.ends,self.coeff = routes.reduce_routes(flow,terminals)
            distance = coo_matrix((self.length[full],(a,b)),shape=(n,n)).tocsr()
            if len(terminals):
                dist,_,source = dijkstra(distance,directed=False,indices=terminals,
                                         min_only=True,return_predecessors=True)
                left,right = graph.edge.T
                self.supply = np.where(dist[left]<=dist[right],source[left],source[right])
            else:
                self.supply = np.full(len(self.keys),-1)
            direct = {tuple(sorted(e)):k for e,k in zip(graph.edge[full],self.conductance[full],strict=True)
                      if wet[e].all()}
            self.dry_fraction = np.array([np.clip(1.-direct.get(tuple(e),0.)/k,0.,1.)
                                          for e,k in zip(self.ends,self.coeff,strict=True)])
            if len(self.ends):
                ids, inverse = np.unique(self.ends[:,0],return_inverse=True)
                hops = dijkstra(distance,directed=False,indices=ids,unweighted=True)
                self.hops = hops[inverse,self.ends[:,1]].astype(int)
            else:
                self.hops = np.zeros(0,dtype=int)
            self.full,self.wet = full,wet
            self.signature = signature

    def export(self):
        self.motion.films = {self.keys[i]:float(self.film[i]) for i in np.flatnonzero(self.film)}
        return super().export()


class Recorder(live.PhysicalRecorder):
    def __init__(self):
        super().__init__()
        self.first_film = None
        self.peak_completed = 0
        self.peak_volume = 0.
        self.hops = 0
        self.film_gross = 0.
        self.dry_gross = 0.
        self.dry_time = 0.
        self.dry_streak = 0.
        self.longest_dry = 0.
        self.sources = {}
        self.history = []
        self.bulk_tail = []

    def record(self,t,dt,net,owned,free,store,width,open_edge,q,rim,clear):
        super().record(t,dt,net,owned,free,store,width,open_edge,q,rim,clear)
        if not net.enabled:
            return
        if t>=31.-1e-10:
            wet=free>=net.geo.WET
            j=int(np.argmax(np.where(wet,free,0.)))
            self.bulk_tail.append(dict(t=t, label=net.g.pairs[j] if wet[j] else None,
                       share=float(free[j]/max(owned.sum(),1e-30)) if wet[j] else 0.,
                       clearance=float(clear[j]) if wet[j] else None))
        count = int(net.full.sum())
        amount = float(net.current_storage)
        if count and self.first_film is None:
            self.first_film=t
        self.peak_completed=max(self.peak_completed,count)
        self.peak_volume=max(self.peak_volume,amount)
        if len(net.ends):
            film = dt*net.film_flow
            dry = float(np.dot(abs(film),net.dry_fraction))
            self.film_gross+=float(abs(film).sum())
            self.dry_gross+=dry
            if dry>1e-12*dt:
                self.dry_time+=dt
                self.dry_streak+=dt
                self.longest_dry=max(self.longest_dry,self.dry_streak)
            else:
                self.dry_streak=0.
            self.hops=max(self.hops,int(net.hops[abs(film)>1e-12*dt].max(initial=0)))
            a,b=net.ends.T
            net_amount=np.bincount(b,film,minlength=len(owned))-np.bincount(a,film,minlength=len(owned))
            for i in np.flatnonzero(net_amount):
                key=net.g.pairs[i]
                self.sources[key]=self.sources.get(key,0.)+float(net_amount[i])
        else:
            self.dry_streak=0.
        if abs(2*t-round(2*t))<1e-10:
            self.history.append(dict(t=t,completed=count,film_volume=amount,film_flow=self.film_gross,
                          dry_flow=self.dry_gross,available_pairs=len(net.ends),wet=int(net.wet.sum())))
        if abs(t-round(t/6)*6)<1e-10:
            print(net.motion.dt,net.motion.gap,"films",t,count,round(amount,6),self.hops,flush=True)


class Motion(live.Motion):
    def __init__(self,step,refs,gap):
        super().__init__(step,refs)
        self.gap=gap
        self.films={}
        self.geometry_release=0.
        self.record=Recorder()

    def graph(self,g,normals,offsets):
        self.net=Network(g,self.geo,self.neck,normals,offsets,self.intervals,self.modes,self.blocked,motion=self)
        return self.net

    def rates(self,model,g,fluid,free,pressure,mobility,clearance,row,stress,seal,dt):
        net=self.net
        if not net.enabled:
            return native_rates(model,g,fluid,free,pressure,mobility,clearance,row,stress,seal,dt)
        net.network(free,clearance)
        augmented=SimpleNamespace(edge=np.concatenate((g.edge,net.ends)),
                        length=np.r_[g.length,np.zeros(len(net.ends))],areas=g.areas,rim=g.rim)
        delta,bath,q,limiter=native_rates(model,augmented,fluid,free,pressure,np.r_[mobility,net.coeff],
                                       clearance,row,stress,seal,dt)
        net.current_storage=net.film.sum()
        net.film_flow=q[len(g.edge):]
        free_remaining=np.maximum(0.,np.minimum(free,free+delta[:,0]))
        new,source,taken=film_growth(net.film,net.capacity,net.length,net.supply,pressure,
                                      free_remaining,self.gap,dt)
        c=(fluid[:,1]+model.FILM)/(fluid[:,0]+model.FILM)
        n=len(free)
        for k,amount in enumerate((taken,taken*c[source])):
            delta[:,k]+=ownership(g.edge,amount,n)-np.bincount(source,amount,minlength=n)
        net.film=new
        return delta,bath,q[:len(g.edge)],limiter


def run(step,gap):
    ref=base.load()
    _,local,model,_,_=ref
    motion=Motion(step,ref,gap)
    with patch.object(model,"hydraulic",motion.hydraulics),patch.object(model,"move",motion.move),patch.object(
            model,"pocket_readout",motion.readout),patch.object(base,"rates",motion.rates):
        result,_,sites,affine=model.run(live.SEED,"full",step)
    r=motion.record
    result.update(base.scores(motion,result))
    r.expanded.end()
    assert motion.switch_anchors is not None and result["snapshots"][-1]["t"]==36.
    assert r.balance<1e-9 and len(r.individual_tail)==round(5./motion.small)
    final=motion.net.last
    owned,free,clear = (final[k] for k in ("owned","free","clear"))
    wet=free>=motion.geo.WET
    j=int(np.argmax(np.where(wet,free,0.)))
    lead=motion.net.g.pairs[j] if wet[j] else None
    result.update(curvature_factor=live.FACTOR,film_gap=gap,first_film=r.first_film,
        final_total_free_water=float(free.sum()),final_free_water_below_cutoff=float(free[~wet].sum()),
        final_bulk_neck_water=float(motion.net.store.sum()),
        first_wet_pair=r.first_wet_pair,first_aperture=r.first_open,film_volume_peak=r.peak_volume,
        film_volume_final=float(motion.net.film.sum()),film_geometry_return=motion.geometry_release,
        film_count_peak=r.peak_completed,film_hops=r.hops,film_gross=r.film_gross,film_dry_gross=r.dry_gross,
        film_dry_time=r.dry_time,film_longest_dry=r.longest_dry,film_trace=r.history,
        signed_film_transfer=[[k,v] for k,v in sorted(r.sources.items())],final_film_winner=lead,
        final_film_winner_clear=float(clear[j]) if wet[j] else None,final_film_free_share=float(free[j]/owned.sum()) if wet[j] else 0.,
        net_film_to_winner=r.sources.get(lead,0.),individual_tail=r.bulk_tail,
        time_with_multiple_apertures=r.two_at_once,time_with_three_connected=r.three_in_group,
        maximum_connected_pockets=r.max_group,
        expanded_peak_slits=r.expanded.peak_open,expanded_edge_episodes=r.expanded.closed,
        four_hop_time=r.four_hop_time,maximum_physical_hops=r.max_hops)
    path=HERE/"branches"/f"1314-{step:g}-{gap:g}"
    local.screen.save(Path(str(path)+".json"),result)
    np.savez_compressed(str(path)+".npz",sites=sites,affine=affine)
    print(step,gap,"complete",r.hops,r.dry_gross,result["final_film_free_share"],result["persistent_cavity"],flush=True)


def main():
    (HERE/"branches").mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        for job in as_completed([pool.submit(run,step,gap) for step in (.5,.25) for gap in GAPS]):
            job.result()


if __name__=="__main__":
    main()
