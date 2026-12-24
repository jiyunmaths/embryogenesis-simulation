"""Pressure-matched curvature perturbation on the archived drainage replay."""
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import importlib.util
from pathlib import Path
import sys
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
DRAIN = HERE.parent/"2026-12-04-pocket-drainage-persistence"
PINS = {
    "run.py": "4fd7808199ee362acbc0e79c1f85e5fe99a5b6277c0acfb6a2101a3f535f3b1d",
    "audit.py": "10b0f5c6c3617cd73cafc8ecf4533e46e548c89d16454e03403390d7cc6dcf56",
}
START = 18.
SEED = 1314
FACTORS = (1.,2.,4.)


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


for file, expected in PINS.items():
    if hashlib.sha256((DRAIN/file).read_bytes()).hexdigest()!=expected:
        raise ValueError(f"Pinned drainage replay changed: {file}")
drain = load("drainage_replay", DRAIN/"run.py")
prior = drain.prior
base = drain.base


class Network(drain.Network):
    def recover(self, owned, t):
        result = super().recover(owned,t)
        free,_,clear,width,area,_,rim,_ = result
        if self.motion.all_pairs and t>=START-1e-10:
            wet = (free>=self.geo.WET)&(clear>=base.MARGIN)
            self.terminals = np.flatnonzero(wet)
            i,j = np.triu_indices(len(self.terminals), k=1)
            self.possible = self.terminals[np.column_stack((i,j))]
            self.link_strength = np.full(len(i),drain.STRENGTH/max(len(self.terminals)-1,1))
            if t==36.:
                physical = ((width>=base.WIDTH)&(area>=base.AREA)&(rim>=base.MARGIN)
                            &(free[self.g.edge]>=self.geo.WET).all(axis=1))
                self.motion.record.replace(t,self,owned,free,clear,physical)
        return result

    def transport(self, free):
        if self.motion.all_pairs and self.age>=START-1e-10:
            self.eff = self.possible
            self.route_dry_fraction = np.zeros(len(self.eff))
            return self.eff,self.link_strength
        return super().transport(free)


class Recorder(drain.Recorder):
    def __init__(self, all_pairs):
        super().__init__()
        self.all_pairs = all_pairs
        self.pressure_trace = []
        self.totals = dict(connected_time=0., terminal_time=0., positive_pressure_pair_time=0.,
                           restoring_slope_pair_time=0., flat_pair_time=0., flow=0., restoring_pair_flow=0.)
        self.last_connected = None

    def replace(self,t,net,owned,free,clear,physical):
        effective = net.possible
        g = SimpleNamespace(edge=np.concatenate((net.g.edge,effective)), pairs=net.g.pairs)
        active = np.r_[physical,np.ones(len(effective),dtype=bool)]
        row = dict(t=t,**drain.wet_bridge.describe(g,owned,free>=net.geo.WET,clear,active))
        if self.hist and self.hist[-1]["t"]==t:
            self.hist[-1] = row
        if self.after and self.after[-1]["t"]==t:
            self.after[-1] = row
        self.connected_peak = max(self.connected_peak,row["group_size"])
        return row

    def record(self,t,dt,net,owned,free,store,width,open_edge,q,clear,pocket_clear):
        old_three = self.three_time
        super().record(t,dt,net,owned,free,store,width,open_edge,q,clear,pocket_clear)
        if self.all_pairs and t>=START-1e-10:
            row = self.replace(t,net,owned,free,pocket_clear,open_edge)
            self.three_time = old_three+dt*(row["group_size"]>=3)
        pressure,slope = net.motion.last_pressure,net.motion.last_slope
        group = net.eff
        if t>=START-1e-10 and len(group):
            self.last_connected = t
            p_pair = pressure[group]
            slope_pair = np.where(p_pair>0.,slope[group],0.)
            both = (p_pair>0.).all(axis=1)
            restoring = slope_pair.sum(axis=1)>0.
            flow = np.abs(net.virtual_flow)
            self.totals["connected_time"] += dt
            self.totals["terminal_time"] += dt*len(group)
            self.totals["positive_pressure_pair_time"] += dt*both.sum()
            self.totals["restoring_slope_pair_time"] += dt*restoring.sum()
            self.totals["flat_pair_time"] += dt*(p_pair==0.).all(axis=1).sum()
            self.totals["flow"] += dt*flow.sum()
            self.totals["restoring_pair_flow"] += dt*flow[restoring].sum()
        if abs(2*t-round(2*t))<1e-10:
            wet = np.flatnonzero(free>=net.geo.WET)
            self.pressure_trace.append(dict(t=t,wet=[dict(contact=net.g.pairs[i],free=float(free[i]),owned=float(owned[i]),
                pressure=float(pressure[i]),slope=float(slope[i])) for i in wet],
                paths=[dict(pockets=[net.g.pairs[i] for i in pair], flow=float(flow))
                       for pair,flow in zip(group,net.virtual_flow,strict=True)]))


class Motion(drain.Motion):
    def __init__(self,seed,step,refs,factor,all_pairs):
        super().__init__(seed,step,refs,True,False)
        self.factor = factor
        self.all_pairs = all_pairs
        self.anchors = {}
        self.anchored_geometry = None
        self.switch_anchors = None
        self.angle_switched = False
        self.nominal = self.trial.radius_for_driver
        self.trial.radius_for_driver = self.pressure_driver
        self.record = Recorder(all_pairs)

    def graph(self,g,normals,offsets):
        self.net = Network(g,self.geo,self.neck,normals,offsets,self.intervals,self.modes,self.blocked,motion=self)
        return self.net

    def pressure_driver(self,model,g,owned,free,rho):
        nominal = self.nominal(model,g,owned,free,rho)
        film = model.FILM
        gamma = 45*(.025+film)**(4/3)*(1.+.22*rho)
        shift = (free+film)**(-1/3)
        multiplier = self.factor if self.net.age>=START-1e-10 else 1.
        value = nominal
        if multiplier!=1.:
            if g is not self.anchored_geometry:
                self.anchors = {key:self.anchors.get(key,v) for key,v in zip(g.pairs,free,strict=True)}
                self.reference = np.array([self.anchors[key] for key in g.pairs])
                self.anchored_geometry = g
            local = .25+1.5*free + gamma*(shift-film**(-1/3))
            addition = (multiplier-1.)*gamma*(shift-(self.reference+film)**(-1/3))
            value = np.maximum(0.,local+30.*max(owned.sum()-.8,0.)+addition)
            if self.switch_anchors is None:
                np.testing.assert_allclose(value,nominal,rtol=0.,atol=2e-15)
                self.switch_anchors = {str(k):float(v) for k,v in self.anchors.items()}
        self.last_pressure = value
        self.last_slope = 1.5-multiplier*gamma/(3.*(free+film)**(4/3))
        return value


def run(step,factor,all_pairs):
    motion = None
    write = prior.early.write

    def factory(h,dt,refs,_):
        nonlocal motion
        motion = Motion(h,dt,refs,factor,all_pairs)
        return motion

    def dispatch(*args):
        return motion.rates(*args)

    def save(_,row):
        r = motion.record
        assert len(r.after)==round(5./motion.small)+1
        mode = "all" if all_pairs else "local"
        write(HERE/"branches"/f"{step:g}-{factor:g}-{mode}.json",
              dict(row,curvature_factor=factor,all_pairs=all_pairs,bridge_strength=drain.STRENGTH,retained=True,
                   pump_off=False,virtual_gross=r.virtual_gross,maximum_exchange_group=r.connected_peak,
                   time_exchange_group_three=r.three_time,exchange_trace=r.hist,exchange_tail=r.after,
                   pressure_trace=r.pressure_trace,pressure_audit=r.totals,last_connected=r.last_connected,
                   anchors_at_switch=motion.switch_anchors))
        print(step,factor,mode,"saved",flush=True)

    with patch.object(prior,"ReplayMotion",factory),patch.object(base,"rates",dispatch),patch.object(prior.early,"write",save):
        prior.replay(SEED,step,.25)


def main(all_pairs):
    for path,expected in prior.PINS.items():
        if hashlib.sha256(path.read_bytes()).hexdigest()!=expected:
            raise ValueError(f"Pinned geometry changed: {path}")
    (HERE/"branches").mkdir(exist_ok=True)
    tasks = [(dt,f,all_pairs) for dt in (.5,.25) for f in ((1.,4.) if all_pairs else FACTORS)]
    with ProcessPoolExecutor(max_workers=len(tasks)) as pool:
        for f in as_completed([pool.submit(run,*task) for task in tasks]):
            f.result()


if __name__=="__main__":
    main("--all-pairs" in sys.argv[1:])
