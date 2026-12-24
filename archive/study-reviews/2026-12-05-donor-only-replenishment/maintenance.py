"""Replace net film export plus concurrent native losses in verified film donors."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

import run


HERE = Path(__file__).resolve().parent
EXPECTED = (HERE/"registration.sha256").read_text().splitlines()[1].split()[0]
if hashlib.sha256((HERE/"run.py").read_bytes()).hexdigest()!=EXPECTED:
    raise ValueError("Registered live donor replacement code changed")
OUTPUT = HERE/"maintenance"


class MaintainedMotion(run.Motion):
    native_support = 0.

    def audited_exchange(self,edges,mobility,free,fluid,native_delta,floor,dt):
        delta,amount,limit = super().audited_exchange(edges,mobility,free,fluid,native_delta,floor,dt)
        donor = self.pending_feed[:,0]>0.
        water = np.where(donor,np.maximum(0.,-native_delta[:,0]),0.)
        updated = fluid+native_delta
        concentration = (updated[:,1]+floor)/(updated[:,0]+floor)
        self.pending_feed += np.column_stack((water,water*concentration))
        self.native_support += float(water.sum())
        return delta,amount,limit


def task(step):
    print("start stronger donor maintenance",step,flush=True)
    OUTPUT.joinpath("branches").mkdir(parents=True,exist_ok=True)
    motion = None

    def initialize(*args):
        nonlocal motion
        motion = MaintainedMotion(*args)
        return motion

    with patch.object(run,"Motion",initialize),patch.object(run,"HERE",OUTPUT):
        run.run(step,1.)
    p = OUTPUT/"branches"/f"{step:g}-1.json"
    data = json.loads(p.read_text())
    data.update(maintenance=True,native_support_pl=motion.native_support*run.WATER_PL)
    p.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        list(pool.map(task,run.STEPS))
