"""Run fourfold pressure feedback with resolved, conservative, moving slits."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

HERE=Path(__file__).resolve().parent
PRE=HERE.parent/"2026-12-04-pocket-pressure-feedback"
PIN="17ff37aabc409dbb29be9a9b9aa1e0222a8e50ec2d104d77d8715d89fae0302d"
SEED=1314
FACTOR=4.


def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    obj=importlib.util.module_from_spec(spec)
    sys.modules[name]=obj
    spec.loader.exec_module(obj)
    return obj


if hashlib.sha256((PRE/"run.py").read_bytes()).hexdigest()!=PIN:
    raise ValueError("Pinned curvature pressure code changed")
pressure=load("archived_pressure_feedback",PRE/"run.py")
base=pressure.base
early=pressure.prior.early


class Network(base.EdgeNetwork):
    def recover(self,owned,t):
        result=super().recover(owned,t)
        _,self.store,_,self.width,self.area,_,_,_=result
        self.age=t
        return result


class PhysicalRecorder(early.TimingRecorder):
    def __init__(self):
        super().__init__()
        self.expanded=base.Recorder()
        self.expanded_peak_wet=1
        self.expanded_peak_sites=1
        self.max_hops=0
        self.four_hop_time=0.
        self.below_wet_edge_time=0.
        self.relay_time=0.
        self.relay_water=0.
        self.peak_storage=0.
        self.peak_gap_to_length=0.
        self.individual_tail=[]

    def record(self,t,dt,net,owned,free,store,width,open_edge,q,rim,clear):
        super().record(t,dt,net,owned,free,store,width,open_edge,q,rim,clear)
        wet=free>=net.geo.WET
        physical=(open_edge | ((store>0.) & (net.width>=base.WIDTH) & (net.area>=base.AREA)
                               & (rim>=base.MARGIN) & (free[net.g.edge]>1e-13).all(axis=1)))
        self.expanded.record(t,dt,net,owned,free,store,width,physical,q,rim,clear)
        self.peak_storage=max(self.peak_storage,float(store.sum()))
        if physical.any():
            self.connected(t,dt,net,owned,wet,physical,q)
        if t>=31.-1e-10:
            i=int(np.argmax(np.where(wet,owned,0.)))
            self.individual_tail.append(dict(t=t, label=net.g.pairs[i] if wet[i] else None,
                       share=float(owned[i]/max(owned.sum(),1e-30)) if wet[i] else 0.,
                       clearance=float(clear[i]) if wet[i] else None))

    def connected(self,t,dt,net,owned,wet,physical,q):
        g=net.g
        n=len(wet)
        edges=g.edge[physical]
        labels=base.groups(g,physical)
        self.expanded_peak_wet=max(self.expanded_peak_wet,int(np.bincount(labels,wet).max()))
        self.expanded_peak_sites=max(self.expanded_peak_sites,int(np.bincount(labels).max()))
        self.peak_gap_to_length=max(self.peak_gap_to_length,
            float((net.area[physical]/net.width[physical]).max()/net.neck.LENGTH))
        if (~wet[edges]).any():
            self.below_wet_edge_time+=dt
            a,b=edges.T
            signed=q[physical]
            sources=np.where(signed>=0.,a,b)
            sinks=np.where(signed>=0.,b,a)
            incoming=np.bincount(sinks,abs(signed),minlength=n)
            outgoing=np.bincount(sources,abs(signed),minlength=n)
            lateral=np.minimum(incoming,outgoing)[~wet]
            if lateral.max(initial=0.)>1e-12:
                self.relay_time+=dt
                self.relay_water+=dt*float(lateral.sum())
        if len(edges)>=4:
            a,b=edges.T
            terminals=np.flatnonzero(wet & np.isin(np.arange(n),edges))
            adjacency=coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n)).tocsr()
            dist=dijkstra(adjacency,directed=False,unweighted=True,indices=terminals)[:,terminals]
            widest=int(dist[np.isfinite(dist)].max(initial=0.))
            self.max_hops=max(self.max_hops,widest)
            if widest>=4:
                self.four_hop_time+=dt
        else:
            # Every connected component with fewer than four edges is
            # small, but its shortest-path diameter can still be 1 to 3.
            for label in np.unique(labels[edges.ravel()]):
                terminal=np.flatnonzero(wet & (labels==label))
                if len(terminal)<2:
                    continue
                a,b=edges[labels[edges[:,0]]==label].T
                adjacency=coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n)).tocsr()
                dist=dijkstra(adjacency,directed=False,unweighted=True,indices=terminal)[:,terminal]
                self.max_hops=max(self.max_hops,int(dist[np.isfinite(dist)].max(initial=0.)))


class Motion(pressure.Motion):
    def __init__(self,step,refs):
        super().__init__(SEED,step,refs,FACTOR,False)
        self.record=PhysicalRecorder()

    def pressure_driver(self,model,g,owned,free,rho):
        # The motion at the end of the preceding interval also sees t=18.
        # Its pressures must stay native until the t=18 hydraulics start.
        if not self.angle_switched:
            return self.nominal(model,g,owned,free,rho)
        return super().pressure_driver(model,g,owned,free,rho)

    def graph(self,g,normals,offsets):
        self.net=Network(g,self.geo,self.neck,normals,offsets,self.intervals,self.modes,self.blocked)
        return self.net


def run(step):
    refs=base.load()
    _,local,model,_,_=refs
    motion=Motion(step,refs)
    with patch.object(model,"hydraulic",motion.hydraulics),patch.object(model,"move",motion.move),patch.object(
            model,"pocket_readout",motion.readout):
        result,_,sites,affine=model.run(SEED,"full",step)
    assert motion.switch_anchors is not None and result["snapshots"][-1]["t"]==36.
    result.update(base.scores(motion,result))
    r=motion.record
    r.expanded.end()
    result.update(curvature_factor=FACTOR,case="first_wet",first_wet_pair=r.first_wet_pair,first_aperture=r.first_open,
                  time_with_multiple_apertures=r.two_at_once,time_with_three_connected=r.three_in_group,
                  maximum_connected_pockets=r.max_group,expanded_maximum_sites=r.expanded_peak_sites,
                  expanded_maximum_wet_pockets=r.expanded_peak_wet,expanded_peak_slits=r.expanded.peak_open,
                  expanded_edge_episodes=r.expanded.closed,four_hop_time=r.four_hop_time,
                  maximum_physical_hops=r.max_hops,below_wet_edge_time=r.below_wet_edge_time,
                  relay_time=r.relay_time,relay_flow=r.relay_water,peak_gap_to_length=r.peak_gap_to_length,
                  peak_storage=r.peak_storage,individual_tail=r.individual_tail,anchors_at_switch=motion.switch_anchors)
    assert r.balance<1e-9 and len(r.individual_tail)==round(5./motion.small)
    path=HERE/"branches"/f"1314-{step:g}-4"
    local.screen.save(Path(str(path)+".json"),result)
    np.savez_compressed(str(path)+".npz",sites=sites,affine=affine)
    print(step,"completed",result["persistent_cavity"],r.expanded.peak_open,r.max_hops,
          result["snapshots"][-1]["share"],flush=True)


def main():
    (HERE/"branches").mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=2) as pool:
        for job in as_completed([pool.submit(run,step) for step in (.5,.25)]):
            job.result()


if __name__=="__main__":
    main()
