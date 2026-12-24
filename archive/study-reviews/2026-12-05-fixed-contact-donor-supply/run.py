"""Fix contact geometry while the registered donor replacement rule supplies water."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"2026-12-05-donor-only-replenishment"
PINS = {
    "run.py":"04b9aa36007d152cc95539f18f1ff742abce5eb29b8a1955d090946347d57605",
    "maintenance.py":"601042ba2779b2f7610047f0abae7856ae9eee78d3765a4216e6f7395d67e432",
}
for name,digest in PINS.items():
    if hashlib.sha256((SOURCE/name).read_bytes()).hexdigest()!=digest:
        raise ValueError(f"Pinned donor model changed: {name}")

spec = importlib.util.spec_from_file_location("donor_replacement",SOURCE/"run.py")
donor = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = donor
spec.loader.exec_module(donor)


class FrozenMotion(donor.Motion):
    def __init__(self,step,fraction,refs,maintenance):
        super().__init__(step,fraction,refs)
        self.maintenance = maintenance
        self.native_support = 0.
        self.anchor = None
        self.geometry_hashes = set()
        self.geometry_trace = []

    def graph(self,g,normals,offsets):
        if self.angle_switched:
            if self.anchor is None:
                self.anchor = g
                self.bounds = (normals.copy(),offsets.copy())
            assert g is self.anchor
            key = hashlib.sha256(repr(g.pairs).encode())
            for a in (g.xyz,g.areas,g.normals,g.edge,g.length,g.outer_base,g.outer_slope,normals,offsets):
                key.update(a.tobytes())
            self.geometry_hashes.add(key.hexdigest())
            assert len(self.geometry_hashes)==1
        return super().graph(g,normals,offsets)

    def move(self,sites,volume,fit,affine,strain,contact,fluid,rho,pol,dt,dry_volume):
        if self.anchor is not None:
            assert contact is self.anchor
            return sites,fit,self.bounds,affine
        return super().move(sites,volume,fit,affine,strain,contact,fluid,rho,pol,dt,dry_volume)

    def audited_exchange(self,edges,mobility,free,fluid,native_delta,floor,dt):
        delta,amount,limit = super().audited_exchange(edges,mobility,free,fluid,native_delta,floor,dt)
        if self.maintenance:
            donors = self.pending_feed[:,0]>0.
            water = np.where(donors,np.maximum(0.,-native_delta[:,0]),0.)
            updated = fluid+native_delta
            c = (updated[:,1]+floor)/(updated[:,0]+floor)
            self.pending_feed += np.column_stack((water,water*c))
            self.native_support += float(water.sum())
        return delta,amount,limit


def task(job):
    step,maintenance = job
    mode = "maintenance" if maintenance else "film"
    output = HERE/mode
    (output/"branches").mkdir(parents=True,exist_ok=True)
    active = None

    def factory(*args):
        nonlocal active
        active = FrozenMotion(*args,maintenance)
        original_extract = active.model.extract

        def frozen_extract(*args):
            return active.anchor if active.anchor is not None else original_extract(*args)

        active.model.extract = frozen_extract
        return active

    # Each worker owns its imported model and cannot affect other workers.
    with patch.object(donor,"Motion",factory),patch.object(donor,"HERE",output):
        donor.run(step,1.)
    path = output/"branches"/f"{step:g}-1.json"
    x = json.loads(path.read_text())
    assert len(active.geometry_hashes)==1 and x["reallocated_pl"]==0.
    x.update(maintenance=maintenance,native_support_pl=active.native_support*donor.WATER_PL,
             frozen_geometry=True,distinct_geometries=len(active.geometry_hashes),
             contact_geometry_hash=next(iter(active.geometry_hashes)))
    path.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(task,[(step,maintenance) for step in donor.STEPS for maintenance in (False,True)]))
