"""Trace hydraulic branch events before testing rollback event alignment."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import sys
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"2026-12-05-common-state-hydraulic-refinement"
PIN="705ba53c6033da0e59b806b2b117b0f1b487d4647e7397d0fc005aa489f6f408"
if hashlib.sha256((SOURCE/"run.py").read_bytes()).hexdigest()!=PIN:
    raise ValueError("Common-state replay source changed")
spec=importlib.util.spec_from_file_location("common_state_replay",SOURCE/"run.py")
common=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=common
spec.loader.exec_module(common)
persistent=common.persistent
donor=common.donor
OriginalMotion=persistent.Motion
TraceSteps=(.005,.0025,.00125,.00015625)
ACTIVE=None


def initialize():
    for filename in ("common_state.pkl","inputs.json"):
        target=HERE/filename
        if not target.exists(): shutil.copy2(SOURCE/filename,target)
        assert common.digest(target)==common.digest(SOURCE/filename)
    link=HERE/"reference"
    if not link.exists(): link.symlink_to(SOURCE/"reference",target_is_directory=True)
    (HERE/"replay/fixtures").mkdir(parents=True,exist_ok=True)


def signature(net,free,clear,width,area,rim,donors):
    wet=(free>=net.geo.WET)&(clear>=donor.base.MARGIN)
    native=(width>=donor.base.WIDTH)&(area>=donor.base.AREA)&(rim>=donor.base.MARGIN)&wet[net.g.edge].all(axis=1)
    film=np.zeros(len(net.g.edge),dtype=bool)
    if net.bank is not None:
        ix=net.active_edges
        film[ix]=net.bank[ix,0]/net.cross_area[ix]>=donor.engine.ENTRY*(1.-1e-10)
    return dict(wet=np.flatnonzero(wet).tolist(),native=np.flatnonzero(native).tolist(),
                film=np.flatnonzero(film).tolist(),donors=donors.tolist())


class TracedMotion(OriginalMotion):
    def __init__(self,*args):
        global ACTIVE
        super().__init__(*args)
        ACTIVE=self
        self.event_trace=[]
        self.rate_trace=[]
        self.trace_signature=None
        self.graph_keys={}
        self.is_trial=False

    def audited_exchange(self,edges,mobility,free,fluid,native_delta,floor,dt):
        result=super().audited_exchange(edges,mobility,free,fluid,native_delta,floor,dt)
        delta,amount,_=result
        self.trace_exchange=dict(delta=delta.copy(),native=native_delta.copy(),
                                 free=free.copy(),dt=dt,amount=amount.copy())
        return result

    def rates(self,*args):
        result=super().rates(*args)
        if not self.is_trial:
            self.observe(args)
        return result

    def observe(self,args):
        model,g,fluid,free,pressure,mobility,clear,row,stress,seal,dt=args
        net=self.net
        info=self.trace_exchange
        ids=np.flatnonzero(self.pending_feed[:,0]>0.)
        state=signature(net,free,clear,*net.trace_aperture,ids)
        tick=round(float(np.floor(2.*net.age+1e-9)/2.),8)
        if tick not in self.graph_keys:
            self.graph_keys[tick]=dict(nodes=g.pairs,edges=net.keys)
        export=np.maximum(0.,-info["delta"][:,0])
        makeup=self.pending_feed[:,0]-export
        rate=self.pending_feed[:,0]/dt
        key=int(np.argmax(rate))
        self.rate_trace.append(dict(t=net.age,dt=dt,external_rate=float(rate.sum()),
            native_makeup_rate=float(makeup.sum()/dt),film_export_rate=float(export.sum()/dt),
            maximum_rate=float(rate[key]),maximum_node=key,native_open=len(state["native"]),
            wet=len(state["wet"]),film_open=len(state["film"]),donors=len(ids)))
        token=(tick,tuple(tuple(state[k]) for k in ("wet","native","film","donors")))
        if token!=self.trace_signature:
            details=[dict(node=int(i),name=g.pairs[i],free=float(free[i]),
                          external_rate=float(rate[i]),export_rate=float(export[i]/dt),
                          makeup_rate=float(makeup[i]/dt),pressure=float(pressure[i])) for i in ids]
            self.event_trace.append(dict(t=net.age,dt=dt,frame=tick,state=state,donor_details=details))
            self.trace_signature=token


NativeRecover=donor.engine.Network.recover


def recover_trace(net,owned,t):
    result=NativeRecover(net,owned,t)
    free,store,clear,width,area,mobility,rim,error=result
    net.trace_aperture=(width.copy(),area.copy(),rim.copy())
    return result


def trace(step):
    initialize()
    with patch.object(common,"HERE",HERE),patch.object(persistent,"Motion",TracedMotion), \
         patch.object(donor.engine.Network,"recover",recover_trace):
        common.replay(step)
    saved=json.loads((HERE/"replay/branches"/f"{step:g}.json").read_text())
    old=json.loads((SOURCE/"replay/branches"/f"{step:g}.json").read_text())
    assert saved==old,"Instrumentation changed a fixed-step replay"
    common.write(HERE/"traces"/f"{step:g}.json",dict(step=step,reference_match=True,
        rates=ACTIVE.rate_trace,events=ACTIVE.event_trace,graphs=ACTIVE.graph_keys))
    print("trace verified",step,len(ACTIVE.event_trace),flush=True)


def adaptive(job):
    spec=importlib.util.spec_from_file_location("aligned_events",HERE/"aligned.py")
    module=importlib.util.module_from_spec(spec)
    sys.modules[spec.name]=module
    spec.loader.exec_module(module)
    return module.execute(sys.modules[__name__],job)


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("action",choices=("trace","align"))
    parser.add_argument("--workers",type=int,default=2)
    args=parser.parse_args()
    initialize()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        if args.action=="trace": list(pool.map(trace,TraceSteps))
        else: list(pool.map(adaptive,((.005,1e-6),(.0025,1e-6),(.00125,1e-6),(.0025,5e-7))))
