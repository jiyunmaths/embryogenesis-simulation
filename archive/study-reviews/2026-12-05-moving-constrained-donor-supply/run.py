"""Restore live contacts while retaining the qualified water-constrained slit law."""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import fields
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/"2026-12-05-volume-constrained-slits"/"run.py"
PIN="f78c19bbec2b544ad63330f34ef81a2743a36069f02e6973fd3d6006736b8abb"
if hashlib.sha256(SOURCE.read_bytes()).hexdigest()!=PIN:
    raise ValueError("Water-constrained slit model changed")
spec=importlib.util.spec_from_file_location("volume_constrained_slits",SOURCE)
solver=importlib.util.module_from_spec(spec)
sys.modules[spec.name]=solver
spec.loader.exec_module(solver)
donor=solver.fixed.donor
END=48.
MovingMotion=donor.Motion


class Motion(solver.Motion):
    def graph(self,g,normals,offsets):
        if self.angle_switched:
            key=hashlib.sha256(repr(g.pairs).encode())
            for a in (g.xyz,g.areas,g.normals,g.edge,g.length,g.outer_base,g.outer_slope,normals,offsets):
                key.update(a.tobytes())
            self.geometry_hashes.add(key.hexdigest())
        return MovingMotion.graph(self,g,normals,offsets)

    def move(self,*args):
        return MovingMotion.move(self,*args)


def volume_constraint(net,owned,free,edges):
    # Store the exact live graph only when the unconstrained solve fails.
    _,bad=solver.original(net,owned,free,edges)
    if bad is not None and len(net.motion.fixtures)<4:
        index=len(net.motion.fixtures)
        data={field.name:getattr(net.g,field.name) for field in fields(net.g)}
        data["pairs"]=np.asarray(net.g.pairs)
        data.update(owned=owned,free=free,solve_edges=edges,lift=net.lift.copy(),
                    outer_normals=net.normals,outer_offsets=net.offsets*net.geo.R0)
        np.savez_compressed(HERE/"fixtures"/f"graph-{net.motion.dt:g}-{index}.npz",**data)
    return solver.constrained_group(net,owned,free,edges)


def task(step):
    active=None
    output=HERE/"moving"
    (output/"branches").mkdir(parents=True,exist_ok=True)

    def factory(*args):
        nonlocal active
        active=Motion(*args,True)
        return active

    with patch.object(donor,"Motion",factory),patch.object(donor,"HERE",output), \
         patch.object(donor,"END",END),patch.object(solver,"HERE",HERE), \
         patch.object(solver.base.EdgeNetwork,"solve_group",volume_constraint):
        donor.run(step,1.)
    path=output/"branches"/f"{step:g}-1.json"
    x=json.loads(path.read_text())
    assert len(active.geometry_hashes)>1
    x.update(maintenance=True,native_support_pl=active.native_support*donor.WATER_PL,
             frozen_geometry=False,distinct_geometries=len(active.geometry_hashes),
             projections=active.projections,unconstrained_solves=active.unconstrained_solves,
             projection_error=active.project_error,min_projection_factor=active.min_factor,
             projection_events=active.events,projection_fixtures=active.fixtures)
    path.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
    print("completed moving constrained",step,x["final_bulk"]["share"],len(x["neck_failures"]),
          x["max_crossing"],flush=True)


if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(task,donor.STEPS))
