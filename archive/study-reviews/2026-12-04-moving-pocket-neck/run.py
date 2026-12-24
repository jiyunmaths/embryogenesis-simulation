"""Place the verified pressure-loaded target junction back in moving development."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
import inspect
import json
from math import expm1
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.integrate import trapezoid

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent/"2026-12-04-pocket-pressure-opening"
SOURCE = HERE.parent/"2026-12-04-zygote-closed-loop"
LOCK = "eb9d47c4e1318e7c3e45c13dfedc4e0bc9faa56469b6667cc4c65e0948853d07"
PIN = "7f17cdf74d17511950e033495f6ed70dff4a79f370daf647ca6258744c3cf489"
START = 18.
SEEDS = (1314,1315)
REG = {1314:(("000100","101010"),("000100","101011")),
       1315:(("111001","111010"),("111001","111011"))}


def refs():
    path = PRIOR/"run.py"
    if hashlib.sha256(path.read_bytes()).hexdigest()!=PIN:
        raise ValueError("Local solver changed")
    spec = importlib.util.spec_from_file_location("local_pressure_opening",path)
    pressure = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = pressure
    spec.loader.exec_module(pressure)
    return pressure, *pressure.references()


def radius_for_driver(model, g, owned, free, rho):
    film = model.FILM
    gamma = 45*(.025+film)**(4/3)
    local = .25+1.5*free+gamma*(1.+.22*rho)*((free+film)**(-1/3)-film**(-1/3))
    return np.maximum(0.,local+30.*max(owned.sum()-.8,0.))


def flux(model,g,stage,state,free,p,section,clearance,tag,rho,stress,seal,dt,local):
    # Same donor limiter, bath and ordinary-edge laws as the local test.
    owned,salt = state.T
    c = (salt+model.FILM)/(owned+model.FILM)
    a = np.divide(tag,owned,out=np.zeros_like(tag),where=owned>0.)
    active = (stage["load"]>1.-.85*stress)|(free>=model.WET)
    area = g.areas*active
    gate = float(model.ref.smoothstep01((seal-model.ref.S_SEAL)/model.ref.DELTA_S_SEAL))
    head = .8*area/max(area.sum(),1e-15)*(c-1.-p)
    inlet = np.maximum(head,0.)
    outlet = -np.minimum(head,0.)*free/(free+model.FILM)
    leak = (2.*np.clip(-clearance/.02,0.,1.)+2.*g.rim*(1.-gate))*free
    pump = .18*np.minimum(area/np.median(g.areas),1.)*(1.-c+1.10*gate*stage["supply"])
    left,right = g.edge.T
    dp = p[left]-p[right]
    up = np.where(dp>=0.,left,right)
    down = np.where(dp>=0.,right,left)
    _,_,mobility = g.apertures(free)
    if local is not None:
        mobility[local.target] = section.conductance
    flow_factor = abs(dp)*active[down]*free[up]/(free[up]+model.FILM)
    flow = (.08*model.ref.SLIT_CONDUCTANCE_SCALE*g.length/.1+mobility)*flow_factor
    discharge = np.bincount(up,flow,minlength=len(free))+outlet+leak
    fraction = np.minimum(1.,free/np.maximum(dt*discharge,1e-30))
    flow *= fraction[up]
    outlet *= fraction
    leak *= fraction
    x_w = inlet-outlet-leak
    x_s = pump-c*leak
    x_tag = -a*(outlet+leak)
    q = new_tag = 0.
    if local is not None:
        e = local.target
        s = float(mobility[e]*flow_factor[e]*fraction[up[e]])
        direction = up[e]==local.donor
        q = s if direction else -s
        if direction:
            new_tag = s*(1.-a[local.donor])
            x_tag[local.receiver] += new_tag

    def vector(edge_flow,external):
        return external+np.bincount(down,edge_flow,minlength=len(free))-np.bincount(up,edge_flow,minlength=len(free))

    delta = dt*np.column_stack((vector(flow,x_w),vector(c[up]*flow,x_s)))
    tracer = dt*vector(a[up]*flow,x_tag)
    external = dt*np.array([x_w.sum(),x_s.sum()])
    return delta,tracer,external,x_tag.sum()*dt,q,new_tag*dt,float(fraction[discharge>0].min(initial=1.))


class Coupling:
    def __init__(self,h,name,dt,pressure,model,geo,neck):
        self.h,self.name,self.dt = h,name,dt
        self.pressure,self.model,self.geo,self.neck = pressure,model,geo,neck
        self.parents = REG[h]
        self.active = False
        self.local = None
        self.lift = 0.
        self.tag = None
        self.tag_loss = self.tag_source = self.tag_error = 0.
        self.generated = self.net = self.gross = self.qualified_flow = 0.
        self.trace = []
        self.live = []
        self.edge_events = []
        self.fails = []
        self.disabled = False
        self.had_edge = None
        self.peak_force = 0.
        self.normal_check = None
        self.ownership_error = 0.
        self.n = 256 if dt==.5 else 512
        self.small = dt*.01
        self.relax = -expm1(-self.small/pressure.WALL_TIME)
        self.cached_free = None
        self.original = {key:getattr(model,key) for key in
                         ("hydraulic","remap","pocket_readout","move","local_pressure")}

    def initialize(self,g,fluid,normals,t):
        assert t==START
        self.pressure.screen.params(self.model,self.geo,35,.8)
        cos = abs(g.normals@normals.T)
        cap = self.geo.CAP_HEIGHT
        sphere = (1+cap**2)/(2*cap)
        shift = sphere-cap
        g.outer_slope = np.where(cos>=shift/sphere,sphere-shift*cos,np.sqrt(np.maximum(0.,1-cos**2)))
        self.tag = np.zeros(len(fluid))
        self.active = True

    def locate(self,g,rho,normals,offsets):
        index = {p:k for k,p in enumerate(g.pairs)}
        if not all(p in index for p in self.parents):
            return None
        receiver,donor = (index[p] for p in self.parents)
        match = np.flatnonzero((g.edge==sorted((receiver,donor))).all(axis=1))
        if len(match)==0:
            return None
        e, = match
        loc = self.pressure.Local.__new__(self.pressure.Local)
        loc.model,loc.geo,loc.neck = self.model,self.geo,self.neck
        loc.g,loc.target,loc.pair,loc.receiver,loc.donor = g,int(e),g.edge[e],receiver,donor
        loc.row=dict(rho=rho)
        loc.slack = .8
        s = SimpleNamespace(i=g.edge[:,0],j=g.edge[:,1],x=g.xyz,normal=g.normals,p=g.z[:,0],q=g.z[:,1],
                            d=g.d[:,0],e=g.d[:,1],length=g.length,hull_volume=g.dry_volume,radii=g.radius)
        cap = SimpleNamespace(CAP_HEIGHT=self.geo.CAP_HEIGHT,THETA=self.geo.THETA,WATER_FRACTION=.01)
        loc.slit = self.neck.Slit(cap,s,int(e),self.n)
        loc.storage = SimpleNamespace(storage=True)
        loc.zone_norm = float(trapezoid(loc.slit.mode,loc.slit.z))*self.pressure.DECAY
        loc.projected_sq = (loc.slit.z[None,:]-g.z[e,:,None])**2
        loc.outer,loc.offset = normals,offsets/self.geo.R0
        return loc

    def state_view(self,g,rho,fluid,local,t):
        v = fluid[:,0]
        if local is not None and not self.disabled:
            try:
                free,store,p,aperture,c,safe = local.pocket_state(v,self.lift)
                error = abs(free.sum()+store-v.sum())
                self.ownership_error = max(self.ownership_error,float(error))
                if aperture.width>0. and safe<=0.:
                    self.fails.append(dict(t=t,cause="neck_outer_clearance",clearance=safe))
                    self.disabled = True
                else:
                    return free,store,p,aperture,c,safe
            except self.neck.InfeasibleNeck as exc:
                self.fails.append(dict(t=t,cause="insufficient_water_for_neck",**exc.args[0]))
                self.disabled = True
        self.lift = 0.
        p = self.model.local_pressure(v,rho)
        return v,0.,p,self.neck.Section(),g.clearance(g.radius(v)),None

    def hydraulics(self,g,fluid,stress,supply,load,rho,seal,dt,small,arm):
        frame = inspect.currentframe().f_back.f_locals
        t = float(frame["t"])
        if t<START:
            return self.original["hydraulic"](g,fluid,stress,supply,load,rho,seal,dt,small,arm)
        normals,offsets = frame["normals"],frame["offsets"]
        if not self.active:
            self.initialize(g,fluid,normals,t)
        local = self.locate(g,rho,normals,offsets)
        self.local = local
        if bool(local) != self.had_edge:
            self.edge_events.append(dict(t=t,available=bool(local)))
            self.had_edge = bool(local)
        if local is None:
            self.lift = 0.
        budget = np.zeros(2)
        min_limit = 1.
        maximum_cross = 0
        stage = dict(supply=supply,load=load)
        if local is not None and self.normal_check is None:
            self.normal_check = {"t":t,"pressure":self.model.local_pressure(fluid[:,0],rho)[local.pair].tolist(),
                                 "water":fluid[local.pair,0].tolist()}
        for k in range(round(dt/self.small)):
            age = t+k*self.small
            free,store,p,section,clearance,pair_safe = self.state_view(g,rho,fluid,local,age)
            act = local if not self.disabled else None
            wet = (free>=self.model.WET)
            maximum_cross = max(maximum_cross,int(np.sum(wet & (clearance<=0.))))
            opened = (act is not None and section.width>=.002 and section.area>=1e-6
                      and np.all(wet[act.pair]) and pair_safe>=.01)
            force = act.traction(free,p) if act is not None else 0.
            self.peak_force = max(self.peak_force,force)
            f,tag,b,x,q,create,limit = flux(self.model,g,stage,fluid,free,p,section,clearance,self.tag,
                                            rho,stress,seal,self.small,act)
            fluid = fluid+f
            self.tag += tag
            budget += b
            self.tag_source += x
            self.generated += create
            self.net += self.small*q
            self.gross += self.small*abs(q)
            self.qualified_flow += (self.small*abs(q) if opened else 0.)
            self.trace.append(dict(t=age,opened=bool(opened),area=section.area,width=section.width,
                                   lift=self.lift,store=store,gap_clearance=pair_safe,through=q,
                                   tagged_transfer=self.generated))
            if fluid[:,0].min() < -1e-12 or fluid[:,1].min()<=-self.model.FILM or not np.isfinite(fluid).all():
                raise ValueError("Invalid fluid amounts under moving feedback")
            if self.tag.min() < -1e-12 or (self.tag-fluid[:,0]).max()>1e-12 or not np.isfinite(self.tag).all():
                raise ValueError("Invalid target tracer under moving feedback")
            fluid[:,0] = np.maximum(0.,fluid[:,0])
            self.tag = np.maximum(0.,self.tag)
            self.tag_error = max(self.tag_error,abs(float(self.tag.sum())+self.tag_loss-self.tag_source))
            stress += -expm1(-self.small/.8)*(1.-supply-stress)
            if self.name=="mobile" and act is not None:
                self.lift += self.relax*(max(0.,.04*force)-self.lift)
            min_limit = min(min_limit,limit)
        self.cached_free = self.state_view(g,rho,fluid,local,t+dt)[0]
        return fluid,stress,budget,min_limit,maximum_cross

    def remap(self,old,new,values):
        state,loss = self.original["remap"](old,new,values)
        if self.active:
            update,removed = self.original["remap"](old,new,np.column_stack((self.tag,np.zeros_like(self.tag))))
            self.tag = update[:,0]
            self.tag_loss += float(removed[0])
            self.tag_error = max(self.tag_error,abs(float(self.tag.sum())+self.tag_loss-self.tag_source))
        return state,loss

    def move(self,sites,volume,fit,current_affine,strain,contact,fluid,rho,pol,dt,dry_volume):
        args = (sites,volume,fit,current_affine,strain,contact,fluid,rho,pol,dt,dry_volume)
        if not self.active:
            return self.original["move"](*args)

        def pressure(v,contrast):
            return radius_for_driver(self.model,contact,v,self.cached_free,contrast)

        with patch.object(self.model,"local_pressure",pressure):
            return self.original["move"](*args)

    def readout(self,g,fluid,previous_wet,previous_links):
        if not self.active:
            return self.original["pocket_readout"](g,fluid,previous_wet,previous_links)
        scope = inspect.currentframe().f_back.f_locals
        t,normals,offsets,rho = (scope[key] for key in ("t_end","normals","offsets","rho"))
        contrast = rho[g.cells].mean(axis=1)
        local = self.locate(g,contrast,normals,offsets)
        free,store,p,section,clearance,safe = self.state_view(g,contrast,fluid,local,float(t))
        if local is None:
            self.lift = 0.
        pure = g.apertures

        def apertures(values):
            width,area,mobility = pure(values)
            if local is not None and not self.disabled:
                observed = safe>=.01 and np.all(values[local.pair]>=self.model.WET)
                width[local.target] = section.width if observed else 0.
                area[local.target] = section.area if observed else 0.
                mobility[local.target] = section.conductance
            return width,area,mobility

        with patch.object(g,"apertures",apertures):
            out,w,links = self.original["pocket_readout"](g,np.column_stack((free,fluid[:,1])),previous_wet,previous_links)
        # Count both owned half-neck volumes with their connected leader.
        leader = set(map(tuple,out["lead"]))
        idx = [i for i,name in enumerate(g.pairs) if name in leader]
        out["water"] = float(fluid[:,0].sum())
        out["share"] = float(fluid[idx,0].sum()/max(out["water"],1e-30))
        if local is not None and safe is not None and all(name in leader for name in self.parents):
            out["lead_clearance"] = min(out["lead_clearance"],safe)
        where = {p:i for i,p in enumerate(g.pairs)}
        receiver,donor = (where.get(p) for p in self.parents)
        self.live.append(dict(t=float(t),connected_edge=bool(local),area=section.area,store=store,
                              donor_water=float(free[donor]) if donor is not None else 0.,
                              receiver_water=float(free[receiver]) if receiver is not None else 0.,
                              receiver_tag=float(self.tag[receiver]) if receiver is not None else 0.,
                              clearance=safe))
        return out,w,links


def branch(key):
    h,name,dt = key
    pressure,model,geo,neck = refs()
    pressure.screen.params(model,geo,45,.8)
    coupling = Coupling(h,name,dt,pressure,model,geo,neck)
    with patch.object(model,"hydraulic",coupling.hydraulics),patch.object(model,"remap",coupling.remap),patch.object(
        model,"move",coupling.move),patch.object(model,"pocket_readout",coupling.readout):
        ans,_,sites,affine = model.run(h,"full",dt)
    baseline = json.loads((SOURCE/"branches"/f"{h}-full-{dt:g}.json").read_text())
    assert baseline["division"]==ans["division"]
    for x,y in zip(ans["snapshots"],baseline["snapshots"],strict=True):
        if x["t"]>START:
            break
        assert x["addresses"]==y["addresses"] and x["labels"]==y["labels"]
        np.testing.assert_allclose([x["water"],x["env_axis"]],[y["water"],y["env_axis"]],rtol=0,atol=2e-12)
        np.testing.assert_allclose(x["state"],y["state"],rtol=0,atol=2e-12)
    if max(coupling.ownership_error,coupling.tag_error)>1e-8:
        raise ValueError("Moving neck budget did not close")
    ans.update(case=name,coupling=dt,target=coupling.parents,local=coupling.live,trace=coupling.trace,
               source_matches_pre_activation=True,tag_budget=coupling.tag_error,partition_budget=coupling.ownership_error,
               tag_release=coupling.tag_loss,first_edge=coupling.normal_check,edge_events=coupling.edge_events,
               contact_failures=coupling.fails,peak_force=coupling.peak_force,total_net=coupling.net,total_gross=coupling.gross,
               tag_generated=coupling.generated,qualified_gross=coupling.qualified_flow)
    path = HERE/"branches"/f"{h}-{name}-{dt:g}"
    pressure.screen.save(path.with_suffix(".json") if "." not in path.name else Path(str(path)+".json"),ans)
    np.savez_compressed(str(path)+".npz",sites=sites,affine=affine)
    gate = np.array([t["opened"] for t in coupling.trace])
    print(h,name,dt,"done",neck.longest_streak(gate,coupling.small),coupling.gross,
          ans["cavity"],ans["snapshots"][-1]["wet"],flush=True)


def main():
    if hashlib.sha256((HERE/"protocol.md").read_bytes()).hexdigest()!=LOCK:
        raise ValueError("Protocol changed")
    (HERE/"branches").mkdir(exist_ok=True)
    roster = [(h,c,dt) for h in SEEDS for c in ("fixed","mobile") for dt in (.5,.25)]
    with ProcessPoolExecutor(max_workers=8) as pool:
        for job in as_completed([pool.submit(branch,k) for k in roster]):
            job.result()


if __name__=="__main__":
    main()
