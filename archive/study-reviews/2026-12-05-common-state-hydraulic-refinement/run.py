"""Restart one pre-contact-loss state against one recorded moving geometry path."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from dataclasses import fields
import hashlib
import importlib.util
import inspect
import json
from pathlib import Path
import pickle
import sys
from unittest.mock import patch

import numpy as np
from scipy.spatial.distance import cdist

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"2026-12-05-persistent-cavity-compartments"/"run.py"
PIN="437915ff24835fd3752842f4fe022c4775d82d4c2314856267ef2b0c44fead03"
if hashlib.sha256(SOURCE.read_bytes()).hexdigest()!=PIN:
    raise ValueError("Persistent compartment source changed")
spec=importlib.util.spec_from_file_location("persistent_cavity",SOURCE)
persistent=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=persistent
spec.loader.exec_module(persistent)
donor=persistent.donor
STEPS=(.005,.0025,.00125,.000625)
EXTRA=(.0003125,.00015625)
START,END=43.,48.
EXCLUDE={"trial","pressure","model","geo","neck","original","net","record","registry"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")


def graph_pack(g):
    return {f.name:deepcopy(getattr(g,f.name)) for f in fields(g)}


def graph_hash(g):
    return hashlib.sha256(pickle.dumps(graph_pack(g),protocol=5)).hexdigest()


def motion_pack(m):
    return dict(state=deepcopy({k:v for k,v in vars(m).items() if k not in EXCLUDE}),
                record=deepcopy({k:v for k,v in vars(m.record).items() if k!="motion"}),
                registry=deepcopy(vars(m.registry)))


def capture():
    folder=HERE/"reference"
    (folder/"fixtures").mkdir(parents=True,exist_ok=True)
    bundle=dict(frames=[])
    Native=persistent.Motion
    NativeRemap=persistent.Remap

    class CaptureMotion(Native):
        def hydraulics(self,g,fluid,stress,supply,load,rho,seal,dt,small,arm):
            scope=inspect.currentframe().f_back.f_locals
            t=float(scope["t"])
            normals,offsets=scope["normals"],scope["offsets"]
            if t>=START:
                if "checkpoint" not in bundle:
                    bundle["checkpoint"]=dict(t=t,g=graph_pack(g),fluid=fluid.copy(),
                                              stress=stress.copy(),motion=motion_pack(self))
                bundle["frames"].append(dict(t=t,dt=dt,normals=normals.copy(),offsets=offsets.copy(),
                     affine=scope["affine"].copy(),rho=scope["rho"].copy(),n=scope["n"],seal=seal,
                     input_graph_hash=graph_hash(g),supply=supply.copy(),load=load.copy()))
            return super().hydraulics(g,fluid,stress,supply,load,rho,seal,dt,small,arm)

        def move(self,*args):
            before=args[3].copy()
            output=super().move(*args)
            if bundle["frames"]:
                frame=bundle["frames"][-1]
                frame.update(transform=np.linalg.solve(before,output[3]),
                             next_normals=output[2][0].copy(),next_offsets=output[2][1].copy())
            return output

    class CaptureRemap(NativeRemap):
        def __call__(self,source,dest,value):
            if bundle["frames"]:
                bundle["frames"][-1]["destination"]=graph_pack(dest)
            return super().__call__(source,dest,value)

    with patch.object(persistent,"HERE",folder),patch.object(persistent,"Motion",CaptureMotion), \
         patch.object(persistent,"Remap",CaptureRemap):
        persistent.task(.5)
    archived=json.loads((SOURCE.parent/"qualified/persistent/branches/0.5-1.json").read_text())
    reference=json.loads((folder/"persistent/branches/0.5-1.json").read_text())
    for key in ("snapshots","tail","final_bulk","liquid_end","externally_added","native_budget",
                "persistent_events","charged_pl","released_pl"):
        assert reference[key]==archived[key],key
    assert len(bundle["frames"])==10 and bundle["checkpoint"]["t"]==START
    bundle["reference_match"]=True
    with (HERE/"common_state.pkl").open("wb") as file:
        pickle.dump(bundle,file,protocol=5)
    write(HERE/"inputs.json",dict(checkpoint_sha256=digest(HERE/"common_state.pkl"),
        source_sha256=PIN,archived_reference_sha256=digest(SOURCE.parent/"qualified/persistent/branches/0.5-1.json"),
        regenerated_reference_sha256=digest(folder/"persistent/branches/0.5-1.json"),
        matched_archived_reference=True,intervals=len(bundle["frames"]),start=START,end=END,
        registered_steps=STEPS,aperture_intervals=256))
    print("captured common state and geometry; archived reference matches",flush=True)


def hydraulic_call(m,g,fluid,stress,frame):
    # The inherited integrator reads these geometry/time locals from its caller.
    t=frame["t"]
    normals,offsets=frame["normals"],frame["offsets"]
    supply,load=m.model.supply_load(g,frame["affine"],frame["n"])
    rho=frame["rho"][g.cells].mean(axis=1)
    return m.hydraulics(g,fluid,stress,supply,load,rho,frame["seal"],frame["dt"],m.small,m.model.ARMS["full"])


def readout_call(m,g,fluid,frame,wet,links):
    t_end=frame["t"]+frame["dt"]
    normals,offsets=frame["next_normals"],frame["next_offsets"]
    return m.readout(g,fluid,wet,links)


def replay(step):
    inputs=json.loads((HERE/"inputs.json").read_text())
    assert digest(HERE/"common_state.pkl")==inputs["checkpoint_sha256"]
    with (HERE/"common_state.pkl").open("rb") as file:
        bundle=pickle.load(file)
    initial=bundle["checkpoint"]
    refs=donor.base.load()
    _,local,model,geo,_=refs
    local.screen.params(model,geo,35.,.8)
    m=persistent.Motion(.5,1.,refs,True)
    vars(m).update(initial["motion"]["state"])
    vars(m.record).update(initial["motion"]["record"])
    vars(m.registry).update(initial["motion"]["registry"])
    m.small=step
    persistent.current=m
    persistent.moving_geo=geo
    fluid,stress=initial["fluid"].copy(),initial["stress"].copy()
    g=geo.Contacts(**deepcopy(initial["g"]))
    allocator=persistent.Remap(model.remap,geo,lambda:True,donor.base.MARGIN,lambda:m.net.age)
    rows=[]
    boundary=[]
    wet,links=set(),set()
    model_input_hashes=[]
    maximum_crossing=0
    initial_totals=fluid.sum(axis=0)
    source0=m.native_budget.copy()+m.injected.copy()
    loss=np.zeros(2)
    initial_charge=m.charged-m.released
    with patch.object(donor.base,"rates",m.rates), \
         patch.object(donor.prior,"physical_exchange",m.audited_exchange), \
         patch.object(persistent.moving.solver,"HERE",HERE/"replay"), \
         patch.object(persistent.moving,"HERE",HERE/"replay"), \
         patch.object(persistent.moving.solver.base.EdgeNetwork,"solve_group",persistent.moving.volume_constraint):
        for frame in bundle["frames"]:
            model_input_hashes.append(frame["input_graph_hash"])
            if step==STEPS[0]:
                assert graph_hash(g)==frame["input_graph_hash"]
            fluid,stress,_,_,crossed=hydraulic_call(m,g,fluid,stress,frame)
            maximum_crossing=max(maximum_crossing,crossed)
            m.registry.advect(frame["transform"])
            m.bounds=(frame["next_normals"],frame["next_offsets"])
            dest=geo.Contacts(**deepcopy(frame["destination"]))
            fluid,missing=allocator(g,dest,fluid)
            loss+=missing
            stress=stress[cdist(dest.xyz,g.xyz).argmin(axis=1)]
            g=dest
            report,wet,links=readout_call(m,g,fluid,frame,wet,links)
            maximum_crossing=max(maximum_crossing,report["crossing"])
            net=m.net
            row=m.record.individual(g,frame["t"]+frame["dt"],fluid[:,0],net.last_free,
                                    net.last_clear,net.last_free>=geo.WET)
            boundary.append(row)
            print("replay",step,row["t"],row["share"],row["wet"],flush=True)
        micro=[r for r in m.record.individual_tail if r["t"]>=START]
        assert len(micro)==round((END-START)/step)
        rows=sorted(micro+boundary,key=lambda r:r["t"])
        label=rows[-1]["label"]
        budget_error=fluid.sum(axis=0)+loss-initial_totals-(m.native_budget+m.injected-source0)
        np.testing.assert_allclose(budget_error,0.,rtol=0.,atol=1e-10)
        assert abs(m.charged-m.released-m.net.inventory)<1e-10
        assert max(m.balance)<1e-12 and m.record.balance<1e-9
        gate=not maximum_crossing and not m.record.failures and all(
            r["share"]>=.8 and r["label"]==label and (r["clearance"] or 0.)>=donor.base.MARGIN for r in rows)
    result=dict(step=step,start=START,end=END,aperture_intervals=m.intervals,
        checkpoint_sha256=inputs["checkpoint_sha256"],input_graph_hashes=model_input_hashes,
        qualified=bool(gate),minimum_share=min(r["share"] for r in rows),final=rows[-1],
        minimum_clearance=min(r["clearance"] for r in rows),
        micro=micro,boundaries=boundary,fluid=fluid.tolist(),pairs=g.pairs,
        budget_error=budget_error.tolist(),film_ledger_error=m.charged-m.released-m.net.inventory,
        inventory_error=m.record.balance,exchange_error=m.balance.tolist(),
        source_delta=(m.native_budget+m.injected-source0).tolist(),remap_loss=loss.tolist(),
        maximum_crossing=maximum_crossing,native_rejections=len(m.record.failures),
        persistent_events=m.registry.events,compartment_remap_error=m.registry.max_error,
        projection_error=m.project_error,projections=m.projections,
        external_pl=float(m.injected[0])*donor.WATER_PL,
        final_stored_pl=m.net.inventory*donor.WATER_PL,
        initial_film_pl=initial_charge*donor.WATER_PL)
    if step==STEPS[0]:
        old=json.loads((HERE/"reference/persistent/branches/0.5-1.json").read_text())
        expected=[r for r in old["tail"] if START<=r["t"]<END]
        # JSON stores tuple-valued compartment names as lists.
        canonical=json.loads(json.dumps(result,allow_nan=False))
        assert canonical["micro"]==expected,"Baseline restart does not reproduce reference microsteps"
        assert canonical["final"]==old["final_bulk"],"Baseline restart final state differs"
        np.testing.assert_allclose(fluid.sum(axis=0),old["liquid_end"],rtol=0.,atol=1e-14)
        result["reference_reproduced"]=True
    write(HERE/"replay/branches"/f"{step:g}.json",result)
    print("completed replay",step,gate,result["minimum_share"],result["final"]["share"],flush=True)


if __name__=="__main__":
    parser=ArgumentParser()
    parser.add_argument("action",choices=("capture","replay","refine"))
    parser.add_argument("--workers",type=int,default=2)
    args=parser.parse_args()
    if args.action=="capture": capture()
    else:
        (HERE/"replay/fixtures").mkdir(parents=True,exist_ok=True)
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(replay,EXTRA if args.action=="refine" else STEPS))
