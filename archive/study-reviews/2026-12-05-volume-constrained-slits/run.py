"""Project water-limited native slit openings onto feasible mechanical states."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"2026-12-05-fixed-contact-donor-supply"/"run.py"
PIN="41c86141bece9f4fb91012d8ca2a0907bfa18e517aa8e8e23b13faa6d40fe94f"
if hashlib.sha256(SOURCE.read_bytes()).hexdigest()!=PIN:
    raise ValueError("Fixed contact source changed")
spec=importlib.util.spec_from_file_location("fixed_donor_model",SOURCE)
fixed=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=fixed
spec.loader.exec_module(fixed)
base=fixed.donor.base
original=base.EdgeNetwork.solve_group
ITERATIONS=12


def constrained_group(net,owned,free,edges):
    result,bad=original(net,owned,free,edges)
    if bad is None:
        net.motion.unconstrained_solves+=1
        return result,None
    asked=net.lift[edges].copy()
    zero=asked*0.
    net.lift[edges]=zero
    at_zero,zero_bad=original(net,owned,free,edges)
    if zero_bad is not None:
        raise ValueError(("No feasible slit at zero lift",net.age,edges.tolist()))
    motion=net.motion
    if len(motion.fixtures)<4:
        slot=len(motion.fixtures)
        fixture=HERE/"fixtures"/f"{motion.dt:g}-{slot}.npz"
        np.savez_compressed(fixture,owned=owned,free=free,edges=edges,lift=asked,
                            all_lift=net.lift,xyz=net.g.xyz,
                            normals=net.normals,offsets=net.offsets*net.geo.R0)
        motion.fixtures.append(str(fixture.name))
    lo,hi=0.,1.
    for _ in range(ITERATIONS):
        factor=(lo+hi)/2.
        net.lift[edges]=asked*factor
        trial,failed=original(net,owned,free,edges)
        if failed is None:
            lo=factor
        else:
            hi=factor
    factor=lo*(1.-1e-4)
    net.lift[edges]=asked*factor
    accepted,bad=original(net,owned,free,edges)
    if bad is not None:
        raise ValueError(("Feasibility bracket failed",net.age,lo,hi))
    nodes,volume=accepted["free"]
    share=.5*np.bincount(net.g.edge[accepted["edge"]].ravel(),
                          np.repeat(accepted["store"],2),minlength=len(owned))
    err=float(abs(volume+share[nodes]-owned[nodes]).max(initial=0.))
    if err>1e-10:
        raise ValueError(("Constrained reconstruction budget",err))
    motion.projections+=1
    motion.project_error=max(motion.project_error,err)
    motion.min_factor=min(motion.min_factor,factor)
    if len(motion.events)<200:
        motion.events.append(dict(t=net.age,edges=[net.keys[e] for e in edges],
                                  requested_lift=asked.tolist(),accepted_lift=net.lift[edges].tolist(),
                                  lower=lo,upper=hi,factor=factor,storage=float(sum(accepted["store"])),
                                  smallest_free=float(min(volume)),error=err))
    return accepted,None


class Motion(fixed.FrozenMotion):
    def __init__(self,*args):
        super().__init__(*args)
        self.projections=0
        self.unconstrained_solves=0
        self.events=[]
        self.fixtures=[]
        self.project_error=0.
        self.min_factor=1.


def task(step):
    active=None
    output=HERE/"maintenance"
    (output/"branches").mkdir(parents=True,exist_ok=True)

    def factory(*args):
        nonlocal active
        active=Motion(*args,True)
        extract=active.model.extract
        def held(*values):
            return active.anchor if active.anchor is not None else extract(*values)
        active.model.extract=held
        return active

    with patch.object(fixed.donor,"Motion",factory),patch.object(fixed.donor,"HERE",output), \
         patch.object(base.EdgeNetwork,"solve_group",constrained_group):
        fixed.donor.run(step,1.)
    path=output/"branches"/f"{step:g}-1.json"
    x=json.loads(path.read_text())
    assert active.projections>0
    assert not x["neck_failures"]
    assert len(active.geometry_hashes)==1 and x["reallocated_pl"]==0.
    x.update(maintenance=True,native_support_pl=active.native_support*fixed.donor.WATER_PL,
             frozen_geometry=True,distinct_geometries=len(active.geometry_hashes),
             projections=active.projections,unconstrained_solves=active.unconstrained_solves,
             projection_error=active.project_error,min_projection_factor=active.min_factor,
             projection_events=active.events,projection_fixtures=active.fixtures)
    path.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
    print("qualified solver",step,active.projections,x["final_bulk"]["share"],flush=True)


if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(task,fixed.donor.STEPS))
