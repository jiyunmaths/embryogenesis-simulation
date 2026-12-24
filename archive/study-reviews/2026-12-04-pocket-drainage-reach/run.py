"""Restrict hypothetical hydraulic transport to routes along real contacts."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.sparse.linalg import splu

HERE = Path(__file__).resolve().parent
PRE = HERE.parent/"2026-12-04-pocket-pressure-feedback"
PINS = {
    "run.py": "17ff37aabc409dbb29be9a9b9aa1e0222a8e50ec2d104d77d8715d89fae0302d",
    "audit.py": "c651bc362912d347c8ea3695157188f24e2891994f49e404b8d4fc83456df778",
}
MODES = ("hop1", "hop2", "hop3", "hop4", "hop6", "routed", "series-low", "series", "ideal")


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    sys.modules[name] = obj
    spec.loader.exec_module(obj)
    return obj


for file,digest in PINS.items():
    if hashlib.sha256((PRE/file).read_bytes()).hexdigest()!=digest:
        raise ValueError(f"Pinned pressure replay changed: {file}")
pressure=load("archived_pressure_feedback",PRE/"run.py")
prior=pressure.prior
drain=pressure.drain
base=pressure.base


def reduce_routes(adjacency, terminals):
    """Return wet-to-wet conductance after eliminating interior dry junctions."""
    if len(terminals)<2:
        return np.empty((0,2),dtype=int),np.empty(0)
    _,component=connected_components(adjacency,directed=False)
    lap=diags(np.asarray(adjacency.sum(axis=1)).ravel(),format="csr")-adjacency
    eff_edges,coeff=[],[]
    wet=np.zeros(adjacency.shape[0],dtype=bool)
    wet[terminals]=True
    for label in np.unique(component[terminals]):
        ids=np.flatnonzero(wet & (component==label))
        if len(ids)<2:
            continue
        dry=np.flatnonzero(~wet & (component==label))
        reduced=lap[ids][:,ids].toarray()
        if len(dry):
            block=lap[dry][:,ids].toarray()
            dry_system=splu(lap[dry][:,dry].tocsc())
            reduced-=block.T@dry_system.solve(block)
        i,j=np.triu_indices(len(ids),k=1)
        values=-reduced[i,j]
        assert values.min(initial=0.)>=-1e-12
        np.testing.assert_allclose(reduced.sum(axis=1),0.,atol=2e-12,rtol=0.)
        active=values>0.
        eff_edges.extend(np.column_stack((ids[i[active]],ids[j[active]])))
        coeff.extend(values[active])
    return np.asarray(eff_edges,dtype=int).reshape(-1,2),np.asarray(coeff)


def build_routes(g,safe,terminals,mode):
    i,j=np.triu_indices(len(terminals),k=1)
    pairs=terminals[np.column_stack((i,j))]
    nominal=drain.STRENGTH/max(len(terminals)-1,1)
    if mode=="ideal" or len(terminals)<2:
        return pairs,np.full(len(pairs),nominal),np.zeros(len(pairs))
    present=safe[g.edge].all(axis=1)
    a,b=g.edge[present].T
    n=len(safe)
    values=drain.STRENGTH*g.length[present]/.1
    graph=coo_matrix((values,(a,b)),shape=(n,n)).tocsr()
    graph=graph+graph.T
    max_hops=int(mode[3:]) if mode.startswith("hop") else np.inf
    dist=dijkstra(graph,directed=False,indices=terminals,unweighted=True,limit=max_hops)
    if mode.startswith("series"):
        if mode=="series-low":
            graph=graph*.1
        paths,values=reduce_routes(graph,terminals)
        row=np.searchsorted(terminals,paths[:,0])
        return paths,values,dist[row,paths[:,1]]
    distance=dist[i,terminals[j]]
    allowed=np.isfinite(distance)
    return pairs[allowed],np.full(allowed.sum(),nominal),distance[allowed]


class Network(drain.Network):
    def __init__(self,*args,motion):
        super().__init__(*args,motion=motion)
        self.routing_signature=None

    def recover(self,owned,t):
        result=super().recover(owned,t)
        free,_,clear,width,area,_,rim,_=result
        if t>=pressure.START-1e-10:
            safe=clear>=base.MARGIN
            wet=free>=self.geo.WET
            terminals=np.flatnonzero(safe&wet)
            signature=(safe.tobytes(),terminals.tobytes())
            if self.routing_signature!=signature:
                self.possible,self.link_strength,self.length_in_hops=build_routes(self.g,safe,terminals,self.motion.mode)
                self.routing_signature=signature
            if t==36.:
                physical=((width>=base.WIDTH)&(area>=base.AREA)&(rim>=base.MARGIN)&wet[self.g.edge].all(axis=1))
                self.motion.record.replace(t,self,owned,free,clear,physical)
        return result

    def transport(self,free):
        if self.age>=pressure.START-1e-10:
            self.eff=self.possible
            self.route_dry_fraction=np.zeros(len(self.eff))
            return self.eff,self.link_strength
        return super().transport(free)


class Recorder(pressure.Recorder):
    def __init__(self):
        super().__init__(True)
        self.flow_by_hops={}

    def record(self,t,dt,net,owned,free,store,width,open_edge,q,clear,pocket_clear):
        super().record(t,dt,net,owned,free,store,width,open_edge,q,clear,pocket_clear)
        if t>=pressure.START-1e-10 and len(net.eff):
            dist=net.length_in_hops.astype(int)
            flow=np.bincount(dist,dt*np.abs(net.virtual_flow))
            for hops in np.flatnonzero(flow):
                self.flow_by_hops[int(hops)]=self.flow_by_hops.get(int(hops),0.)+float(flow[hops])


class Motion(pressure.Motion):
    def __init__(self,seed,step,refs,mode,factor):
        super().__init__(seed,step,refs,factor,True)
        self.mode=mode
        self.record=Recorder()

    def graph(self,g,normals,offsets):
        self.net=Network(g,self.geo,self.neck,normals,offsets,self.intervals,self.modes,self.blocked,motion=self)
        return self.net


def run(seed,step,mode,factor):
    motion=None
    write=prior.early.write

    def factory(h,dt,refs,_):
        nonlocal motion
        motion=Motion(h,dt,refs,mode,factor)
        return motion

    def dispatch(*args):
        return motion.rates(*args)

    def save(_,row):
        r=motion.record
        assert len(r.after)==round(5./motion.small)+1
        write(HERE/"branches"/f"{seed}-{step:g}-{mode}-{factor:g}.json",
              dict(row,curvature_factor=factor,routing=mode,bridge_strength=drain.STRENGTH,retained=True,
                   pump_off=False,virtual_gross=r.virtual_gross,maximum_exchange_group=r.connected_peak,
                   time_exchange_group_three=r.three_time,exchange_trace=r.hist,exchange_tail=r.after,
                   pressure_trace=r.pressure_trace,pressure_audit=r.totals,last_connected=r.last_connected,
                   flow_by_hops=r.flow_by_hops,anchors_at_switch=motion.switch_anchors))
        print(seed,step,mode,factor,"saved",flush=True)

    with patch.object(prior,"ReplayMotion",factory),patch.object(base,"rates",dispatch),patch.object(prior.early,"write",save):
        prior.replay(seed,step,.25)


def main():
    for path,expected in prior.PINS.items():
        if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError(f"Pinned geometry changed: {path}")
    (HERE/"branches").mkdir(exist_ok=True)
    if len(sys.argv)>1:
        mode=sys.argv[1]
        if mode not in ("series","series-low"):
            raise ValueError("The history-transfer conditions must use series resistance")
        tasks=[(seed,step,mode,factor) for seed,factor in ((1314,1.),(1315,1.),(1315,4.)) for step in (.5,.25)]
    else:
        tasks=[(1314,step,mode,4.) for mode in MODES for step in (.5,.25)]
    with ProcessPoolExecutor(max_workers=6) as pool:
        for f in as_completed([pool.submit(run,*task) for task in tasks]):
            f.result()


if __name__=="__main__":
    main()
