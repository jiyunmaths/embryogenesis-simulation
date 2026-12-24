"""Activate pressure-opening on every wetted shared edge in two moving embryos."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
import inspect
import json
from math import expm1
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from neck_network import EdgeNetwork, AREA, WIDTH, MARGIN

HERE = Path(__file__).resolve().parent
PRE = HERE.parent/"2026-12-04-moving-pocket-neck"
SOURCE = HERE.parent/"2026-12-04-zygote-closed-loop"
LOCK = "88924fcc46c37285608440b0a6ca355f7b300af8f53a8362cde9a52582027549"
PIN = "a0ccc3d1029fbfc63b1445033a59c03e1bc74a7dccfcd7dd6e596672a968b64c"
ACTIVATE = 18.
SEEDS = (1314,1315)


def load():
    path = PRE/"run.py"
    if hashlib.sha256(path.read_bytes()).hexdigest()!=PIN:
        raise ValueError("Target-junction source changed")
    spec = importlib.util.spec_from_file_location("targeted_moving_neck",path)
    trial = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = trial
    spec.loader.exec_module(trial)
    local,model,geo,neck = trial.refs()
    local.screen.params(model,geo,45,.8)
    return trial,local,model,geo,neck


def rates(model,g,fluid,free,pressure,mobility,clearance,row,stress,seal,dt):
    # Retain the finite-slit exchange, membrane flux, and donor limiter of the matched model.
    owned,salt = fluid.T
    c = (salt+model.FILM)/(owned+model.FILM)
    eligible = (row["load"]>1.-.85*stress)|(free>=model.WET)
    face = g.areas*eligible
    seal_factor = float(model.ref.smoothstep01((seal-model.ref.S_SEAL)/model.ref.DELTA_S_SEAL))
    head = .8*face/max(face.sum(),1e-15)*(c-1.-pressure)
    inlet = np.maximum(head,0.)
    outlet = -np.minimum(head,0.)*free/(free+model.FILM)
    leak = (2.*np.clip(-clearance/.02,0.,1.)+2.*g.rim*(1.-seal_factor))*free
    ions = .18*np.minimum(face/np.median(g.areas),1.)*(1.-c+1.10*seal_factor*row["supply"])
    a,b = g.edge.T
    dP = pressure[a]-pressure[b]
    up = np.where(dP>=0,a,b)
    down = np.where(dP>=0,b,a)
    f = abs(dP)*eligible[down]*free[up]/(free[up]+model.FILM)
    eq = (mobility+.08*model.ref.SLIT_CONDUCTANCE_SCALE*g.length/.1)*f
    discharge = np.bincount(up,eq,minlength=len(free))+outlet+leak
    bound = np.minimum(1.,free/np.maximum(dt*discharge,1e-30))
    eq *= bound[up]
    bath = inlet-(outlet+leak)*bound
    ions -= c*leak*bound
    slit_flow = np.copysign(mobility*f*bound[up],dP)

    def difference(x,ext):
        return ext+np.bincount(down,x,minlength=len(free))-np.bincount(up,x,minlength=len(free))

    water_delta = dt*difference(eq,bath)
    salt_delta = dt*difference(c[up]*eq,ions)
    return np.column_stack((water_delta,salt_delta)),dt*np.array([bath.sum(),ions.sum()]),slit_flow,float(
        bound[discharge>0.].min(initial=1.))


def groups(g,connected):
    n = len(g.pairs)
    a,b = g.edge[connected].T
    matrix = coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n))
    return connected_components(matrix.tocsr(),directed=False)[1]


class Recorder:
    def __init__(self):
        self.open = {}
        self.closed = []
        self.events = []
        self.last_labels = {}
        self.last_wet = set()
        self.used = set()
        self.tail = []
        self.peak_open = 0
        self.merger = []
        self.gross = 0.
        self.local_gross = 0.
        self.failures = []
        self.balance = 0.

    def record(self,t,dt,net,owned,free,store,scale,open_edge,normal_rate,clear,pocket_clear):
        g = net.g
        wet = free>=net.geo.WET
        self.used.update(key for key,flag in zip(net.keys,net.engaged) if flag)
        seen = set()
        self.peak_open = max(self.peak_open,int(open_edge.sum()))
        self.gross += float(np.sum(abs(normal_rate))*dt)
        self.local_gross += float(np.sum(abs(normal_rate[open_edge]))*dt)
        labels = groups(g,open_edge)
        for e in np.flatnonzero(open_edge):
            i,j = g.edge[e]
            names = (g.pairs[i],g.pairs[j])
            key = net.keys[e]
            q = dt*float(normal_rate[e])*(1. if names==key else -1.)
            if key not in self.open:
                self.open[key] = dict(pockets=key,start=t,end=t,net=0.,gross=0.)
                if set(key)<=self.last_wet and self.last_labels[key[0]] != self.last_labels[key[1]]:
                    self.merger.append(dict(t=t,pockets=key))
            episode = self.open[key]
            episode["end"] = t+dt
            episode["net"] += q
            episode["gross"] += abs(q)
            seen.add(key)
        for edge in set(self.open)-seen:
            self.closed.append(self.open.pop(edge))
        self.last_wet = {g.pairs[k] for k in np.flatnonzero(wet)}
        self.last_labels = dict(zip(g.pairs,labels.tolist()))
        if t>=31.-1e-10:
            mass = np.bincount(labels,np.where(wet,owned,0.))
            winner = mass.argmax()
            members = np.flatnonzero(wet & (labels==winner))
            lead = [g.pairs[k] for k in members]
            share = float(mass[winner]/max(owned.sum(),1e-30))
            shape = (float(pocket_clear[members].min()) if len(members) else None)
            self.tail.append(dict(t=t,share=share,lead=lead,cap_min=shape,
                                  over_boundary=int((wet & (pocket_clear<=0.)).sum())))

    def end(self):
        for e in self.open.values():
            self.closed.append(e)
        self.open.clear()
        for e in self.closed:
            e["duration"] = e["end"]-e["start"]
            e["measurable"] = e["duration"]>=.25-1e-9 and e["gross"]>=1e-5


class Motion:
    def __init__(self,h,dt,trial,pressure,model,geo,neck):
        self.h,self.dt,self.trial,self.pressure = h,dt,trial,pressure
        self.model,self.geo,self.neck = model,geo,neck
        self.active = False
        self.small = dt*.01
        self.intervals = 256 if dt==.5 else 512
        self.modes = {}
        self.blocked = set()
        self.cached_free = None
        self.record = Recorder()
        self.geometry = []
        self.original = {k:getattr(model,k) for k in ("hydraulic","move","local_pressure","pocket_readout")}

    def activate(self,g,normals):
        self.pressure.screen.params(self.model,self.geo,35,.8)
        cos = abs(g.normals@normals.T)
        cap = self.geo.CAP_HEIGHT
        sphere = (1+cap**2)/(2*cap)
        shift = sphere-cap
        g.outer_slope = np.where(cos>=shift/sphere,sphere-shift*cos,np.sqrt(np.maximum(0.,1-cos**2)))
        self.active = True

    def graph(self,g,normals,offsets):
        return EdgeNetwork(g,self.geo,self.neck,normals,offsets,self.intervals,self.modes,self.blocked)

    def hydraulics(self,g,fluid,stress,supply,load,rho,seal,dt,small,arm):
        frame = inspect.currentframe().f_back.f_locals
        t = float(frame["t"])
        if t<ACTIVATE:
            return self.original["hydraulic"](g,fluid,stress,supply,load,rho,seal,dt,small,arm)
        normals,offsets = frame["normals"],frame["offsets"]
        if not self.active:
            assert t==ACTIVATE
            self.activate(g,normals)
        net = self.graph(g,normals,offsets)
        budget = np.zeros(2)
        limiter = 1.
        crossing = 0
        row = dict(supply=supply,load=load)
        for k in range(round(dt/self.small)):
            age = t+k*self.small
            owned = fluid[:,0]
            free,store,clear,width,area,mobility,rim,error = net.recover(owned,age)
            pressure = self.trial.radius_for_driver(self.model,g,owned,free,rho)
            wet = free>=self.geo.WET
            crossing = max(crossing,int((wet & (clear<=0.)).sum()))
            flows = (width>=WIDTH)&(area>=AREA)&(rim>=MARGIN)&wet[g.edge].all(axis=1)
            delta,b,q,limit = rates(self.model,g,fluid,free,pressure,mobility,clear,row,stress,seal,self.small)
            self.record.record(age,self.small,net,owned,free,store,width,flows,q,rim,clear)
            net.advance(free,pressure,area,self.small)
            fluid = fluid+delta
            budget += b
            if fluid[:,0].min()<-1e-12 or fluid[:,1].min()<=-self.model.FILM or not np.isfinite(fluid).all():
                raise ValueError(("Invalid fluid state",self.h,self.dt,age))
            fluid[:,0] = np.maximum(0.,fluid[:,0])
            stress += -expm1(-self.small/.8)*(1.-supply-stress)
            self.record.balance = max(self.record.balance,float(error))
            limiter = min(limiter,limit)
        free,*_,err = net.recover(fluid[:,0],t+dt)
        self.record.balance = max(self.record.balance,float(err))
        self.cached_free = free
        self.modes,self.blocked = net.export()
        self.record.failures.extend(net.failures)
        return fluid,stress,budget,limiter,crossing

    def move(self,sites,volume,fit,current_affine,strain,contact,fluid,rho,pol,dt,dry_volume):
        args = (sites,volume,fit,current_affine,strain,contact,fluid,rho,pol,dt,dry_volume)
        if not self.active:
            return self.original["move"](*args)

        def pressure(v,contrast):
            return self.trial.radius_for_driver(self.model,contact,v,self.cached_free,contrast)

        with patch.object(self.model,"local_pressure",pressure):
            return self.original["move"](*args)

    def readout(self,g,fluid,previous_wet,previous_links):
        if not self.active:
            return self.original["pocket_readout"](g,fluid,previous_wet,previous_links)
        scope = inspect.currentframe().f_back.f_locals
        t,normals,offsets = (scope[key] for key in ("t_end","normals","offsets"))
        t = float(t)
        net = self.graph(g,normals,offsets)
        free,store,clear,width,area,mobility,rim,error = net.recover(fluid[:,0],t)
        self.modes,self.blocked = net.export()
        self.record.balance = max(self.record.balance,float(error))
        self.record.failures.extend(net.failures)
        wet = free>=self.geo.WET
        open_edge = (width>=WIDTH)&(area>=AREA)&(rim>=MARGIN)&wet[g.edge].all(axis=1)
        labels = groups(g,open_edge)
        totals = np.bincount(labels,np.where(wet,fluid[:,0],0.))
        members = np.flatnonzero(wet & (labels==totals.argmax()))
        water = float(fluid[:,0].sum())
        share = float(totals.max()/max(water,1e-30))
        center = None
        axis = safe = None
        if len(members):
            mass = fluid[members,0]
            center = np.average(g.xyz[members],axis=0,weights=mass)
            delta = g.xyz[members]-center
            moment = (delta.T*mass)@delta/mass.sum()
            moment += np.eye(3)*np.average(g.radius(free[members])**2,weights=mass)/5.
            eig = np.linalg.eigvalsh(moment)
            axis = float(np.sqrt(eig[-1]/eig[0]))
            local = open_edge & (labels[g.edge[:,0]]==labels[members[0]])
            safe = float(min(clear[members].min(),rim[local].min(initial=np.inf)))
        wet_keys = {g.pairs[k] for k in np.flatnonzero(wet)}
        links = {net.keys[k] for k in np.flatnonzero(open_edge)}
        mergers = [edge for edge in sorted(links-previous_links) if set(edge)<=previous_wet]
        lead = [g.pairs[k] for k in members]
        self.geometry.append(dict(t=t,store=float(store.sum()),apertures=int(open_edge.sum()),
                                  modes=len(self.modes),share=share,
                                  largest_individual=float(fluid[wet,0].max(initial=0.)/max(water,1e-30)),
                                  peak_area=float(area.max(initial=0.)),lead=lead))
        out = dict(water=water,wet=int(wet.sum()),pools=int(np.count_nonzero(totals)),share=share,
                   pocket_centroid=center.tolist() if center is not None else None,
                   pocket_axis=axis,lead_clearance=safe,crossing=int((wet & (clear<=0.)).sum()),
                   lead=lead,graph_contacts=len(g.pairs),apertures=int(open_edge.sum()),new_wet_pairs=mergers)
        return out,wet_keys,links


def scores(state,result):
    r = state.record
    r.end()
    tail = r.tail[:]
    final = result["snapshots"][-1]
    tail.append(dict(t=final["t"],share=final["share"],lead=final["lead"],cap_min=final["lead_clearance"],
                     over_boundary=final["crossing"]))
    members = [set(map(tuple,entry["lead"])) for entry in tail]
    gate = bool(tail and tail[0]["t"]<31.+state.small/2
                and all(s["share"]>=.8 and s["cap_min"]>=MARGIN and not s["over_boundary"] for s in tail)
                and all(a&b for a,b in zip(members[:-1],members[1:])))
    recipients = set.intersection(*members) if members and all(members) else set()
    merged_edges = {e["pockets"] for e in r.merger}
    measurable = [e for e in r.closed if e["measurable"]]
    received = [e for e in measurable if e["pockets"] in merged_edges
                and (set(e["pockets"])<=members[-1]
                     or (abs(e["net"])>=1e-5 and e["pockets"][1 if e["net"]>0 else 0] in recipients))]
    cavity = bool(gate and received and not r.failures and result["max_crossing"]==0)
    # Keep microstep windows compact while preserving the measured minimum.
    return dict(persistent_cavity=cavity,fluid_dominance_tail=gate,
                tail_min_share=min(s["share"] for s in tail),
                tail_max_share=max(s["share"] for s in tail),
                peak_connected_slits=r.peak_open,eligible_edge_count=len(r.used),
                all_slit_transfer=r.gross,qualified_slit_transfer=r.local_gross,
                edge_episodes=r.closed,mergers=r.merger,
                measurable_edges=len({e["pockets"] for e in measurable}),measurable_episodes=len(measurable),
                longest=max((e["duration"] for e in measurable),default=0.),
                links_into_dominant_candidate=received,
                neck_failures=r.failures,storage_error=r.balance,
                constitutive_snapshots=state.geometry,
                final_lead_contains_pockets=len(members[-1]),tail_samples=len(tail))


def execute(job):
    h,dt = job
    trial,pressure,model,geo,neck = load()
    active = Motion(h,dt,trial,pressure,model,geo,neck)
    with patch.object(model,"hydraulic",active.hydraulics),patch.object(model,"move",active.move),patch.object(
        model,"pocket_readout",active.readout):
        ans,_,sites,affine = model.run(h,"full",dt)
    baseline = json.loads((SOURCE/"branches"/f"{h}-full-{dt:g}.json").read_text())
    assert baseline["division"]==ans["division"]
    for x,y in zip(ans["snapshots"],baseline["snapshots"],strict=True):
        if x["t"]>ACTIVATE:
            break
        assert x["addresses"]==y["addresses"] and x["labels"]==y["labels"]
        np.testing.assert_allclose([x["water"],x["env_axis"]],[y["water"],y["env_axis"]],rtol=0,atol=2e-12)
        np.testing.assert_allclose(x["state"],y["state"],rtol=0,atol=2e-12)
    stats = scores(active,ans)
    assert stats["storage_error"]<1e-9
    ans.update(stats)
    out = HERE/"branches"/f"{h}-all-{dt:g}"
    pressure.screen.save(Path(str(out)+".json"),ans)
    np.savez_compressed(str(out)+".npz",sites=sites,affine=affine)
    print(h,dt,"done",stats["persistent_cavity"],stats["measurable_edges"],stats["longest"],
          len(stats["neck_failures"]),ans["snapshots"][-1]["share"],flush=True)


def main():
    if hashlib.sha256((HERE/"protocol.md").read_bytes()).hexdigest()!=LOCK:
        raise ValueError("Protocol changed")
    (HERE/"branches").mkdir(exist_ok=True)
    with ProcessPoolExecutor(max_workers=4) as pool:
        for f in as_completed([pool.submit(execute,(h,dt)) for h in SEEDS for dt in (.5,.25)]):
            f.result()


if __name__=="__main__":
    main()
