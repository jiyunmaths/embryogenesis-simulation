"""Compare immediate and delayed opening on the wet-pocket contact graph."""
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

HERE = Path(__file__).resolve().parent
PRE = HERE.parent/"2026-12-04-all-pocket-necks"
LOCK = "12bf2de0603f7a8861edd3f10a54c00eeeac4fe128da875881f1d3b07eb5773c"
PINS = {
    "run.py":"0278ca1cc773d9102eb1a59432e39ddbef9e2061854d8e575bd6e11001e87b8e",
    "neck_network.py":"e5a0078dca32d649386b33ea14e013d9c93c70bb0276664caa4497565b4e5d4f",
}


def load_all_edges():
    for name,value in PINS.items():
        if hashlib.sha256((PRE/name).read_bytes()).hexdigest()!=value:
            raise ValueError(f"Pinned all-edge source changed: {name}")
    sys.path.insert(0,str(PRE))
    spec = importlib.util.spec_from_file_location("all_pocket_necks",PRE/"run.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


base = load_all_edges()


class TimingRecorder(base.Recorder):
    def __init__(self):
        super().__init__()
        self.first_wet_pair = None
        self.first_open = None
        self.two_at_once = 0.
        self.three_in_group = 0.
        self.max_group = 1
        self.early_peak = 0
        self.early_transfer = 0.
        self.peak_joined_share = 0.
        self.early_duration = 0.
        self.pre18_total_both_wet = 0.

    def record(self,t,dt,net,owned,free,store,scale,open_edge,normal_rate,clear,pocket_clear):
        super().record(t,dt,net,owned,free,store,scale,open_edge,normal_rate,clear,pocket_clear)
        wet = free>=net.geo.WET
        if self.first_wet_pair is None and wet[net.g.edge].all(axis=1).any():
            self.first_wet_pair = t
        n = int(open_edge.sum())
        if t<base.ACTIVATE-1e-10:
            self.early_peak = max(self.early_peak,n)
            self.early_transfer += float(np.sum(np.abs(normal_rate[open_edge]))*dt)
            if wet[net.g.edge].all(axis=1).any():
                self.pre18_total_both_wet += dt
            if n:
                self.early_duration += dt
        if n==0:
            return
        if self.first_open is None:
            self.first_open = t
        if n>=2:
            self.two_at_once += dt
        labels = base.groups(net.g,open_edge)
        count = np.bincount(labels,wet)
        max_group = int(count.max())
        self.max_group = max(self.max_group,max_group)
        if max_group>=3:
            self.three_in_group += dt
        masses = np.bincount(labels,np.where(wet,owned,0.))
        joined_mass = masses[count>=2]
        self.peak_joined_share = max(self.peak_joined_share,float(joined_mass.max(initial=0.)/max(owned.sum(),1e-30)))


class TimingMotion(base.Motion):
    def __init__(self,seed,dt,case,*args):
        super().__init__(seed,dt,*args)
        self.case = case
        self.record = TimingRecorder()
        self.angle_switched = False
        self.allow_opening = case=="first_wet"

    def graph(self,g,normals,offsets):
        net = super().graph(g,normals,offsets)
        if not self.allow_opening:
            # Hydraulics use the same integration and flux code on both arms.
            # Remove only the elastic degree of freedom during the delay.
            net.support[:] = False
        return net

    def hydraulics(self,g,fluid,stress,supply,load,rho,seal,dt,small,arm):
        frame = inspect.currentframe().f_back.f_locals
        t = float(frame["t"])
        normals,offsets = frame["normals"],frame["offsets"]
        if not self.angle_switched and t>=base.ACTIVATE:
            assert t==base.ACTIVATE
            self.activate(g,normals)
            self.angle_switched = True
            self.allow_opening = True
        self.active = True
        net = self.graph(g,normals,offsets)
        budget = np.zeros(2)
        minimum_limiter = 1.
        maximum_crossing = 0
        row = dict(supply=supply,load=load)
        for k in range(round(dt/self.small)):
            age = t+k*self.small
            owned = fluid[:,0]
            free,store,clear,width,area,mobility,rim,error = net.recover(owned,age)
            p = self.trial.radius_for_driver(self.model,g,owned,free,rho)
            wet = free>=self.geo.WET
            maximum_crossing = max(maximum_crossing,int((wet & (clear<=0.)).sum()))
            is_open = (width>=base.WIDTH)&(area>=base.AREA)&(rim>=base.MARGIN)&wet[g.edge].all(axis=1)
            delta,b,q,limit = base.rates(self.model,g,fluid,free,p,mobility,clear,row,stress,seal,self.small)
            self.record.record(age,self.small,net,owned,free,store,width,is_open,q,rim,clear)
            if self.allow_opening:
                net.advance(free,p,area,self.small)
            fluid = fluid+delta
            budget += b
            if fluid[:,0].min() < -1e-12 or fluid[:,1].min()<=-self.model.FILM or not np.isfinite(fluid).all():
                raise ValueError(("Invalid fluid state",self.h,self.case,self.dt,age))
            fluid[:,0] = np.maximum(0.,fluid[:,0])
            stress += -expm1(-self.small/.8)*(1.-supply-stress)
            self.record.balance = max(self.record.balance,float(error))
            minimum_limiter = min(minimum_limiter,limit)
        free,*_,err = net.recover(fluid[:,0],t+dt)
        self.record.balance = max(self.record.balance,float(err))
        self.cached_free = free
        self.modes,self.blocked = net.export()
        self.record.failures.extend(net.failures)
        return fluid,stress,budget,minimum_limiter,maximum_crossing


def write(path,value):
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")


def execute(job):
    seed,case,dt = job
    trial,pressure,model,geo,neck = base.load()
    timed = TimingMotion(seed,dt,case,trial,pressure,model,geo,neck)
    with patch.object(model,"hydraulic",timed.hydraulics),patch.object(model,"move",timed.move),patch.object(
        model,"pocket_readout",timed.readout):
        ans,_,sites,affine = model.run(seed,"full",dt)
    assert timed.angle_switched and ans["snapshots"][-1]["t"]==36.
    stats = base.scores(timed,ans)
    recorder = timed.record
    ans.update(stats,case=case,first_wet_pair=recorder.first_wet_pair,first_aperture=recorder.first_open,
               time_with_multiple_apertures=recorder.two_at_once,time_with_three_connected=recorder.three_in_group,
               maximum_connected_pockets=recorder.max_group,early_aperture_peak=recorder.early_peak,
               early_transfer=recorder.early_transfer,early_open_time=recorder.early_duration,
               early_wet_neighbor_time=recorder.pre18_total_both_wet,peak_share_among_merged_pockets=recorder.peak_joined_share)
    out = HERE/"branches"/f"{seed}-{case}-{dt:g}"
    pressure.screen.save(Path(str(out)+".json"),ans)
    np.savez_compressed(str(out)+".npz",sites=sites,affine=affine)
    print(seed,case,dt,"done",stats["persistent_cavity"],stats["measurable_edges"],
          recorder.early_peak,recorder.peak_open,recorder.three_in_group,ans["snapshots"][-1]["share"],flush=True)


def main():
    if hashlib.sha256((HERE/"protocol.md").read_bytes()).hexdigest()!=LOCK:
        raise ValueError("Protocol changed")
    (HERE/"branches").mkdir(exist_ok=True)
    tasks = [(seed,mode,dt) for seed in base.SEEDS for mode in ("first_wet","delayed") for dt in (.5,.25)]
    with ProcessPoolExecutor(max_workers=8) as pool:
        for job in as_completed([pool.submit(execute,k) for k in tasks]):
            job.result()


if __name__=="__main__":
    main()
