"""Secondary above-plateau check after inspecting the primary coarse grid."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from benchmarks.stage_response import ligand_maintenance_time as A
from benchmarks.stage_response import ligand_maintenance_time_score as Q

GRID=[10500,11000,12000,14000,16000,20000]
PIN=A.PIN.with_name("upper_extension.json")


def register():
    A.verify()
    files=[Path(__file__),A.PIN]
    A.S.write(PIN,dict(utc=datetime.now(timezone.utc).isoformat(), grid=GRID,scale=100000,
        design="Secondary check after primary coarse results. The common doses exceed every own high plateau. "
               "If a new common dose retains 48/48 at 96 h on either timestep, subdivide the preceding "
               "interval from the preceding screen point (including 0.100) in increments of 0.00025. "
               "Use the original cumulative fixed-cell criteria, controls and both timesteps.",
        inputs={str(p):A.S.sha(p) for p in files}))


def run():
    A.verify()
    for p,sha in A.S.read(PIN)["inputs"].items():
        assert A.S.sha(Path(p))==sha
    cases={}
    with ProcessPoolExecutor(3,mp_context=get_context("spawn")) as pool:
        def execute(values):
            cases.update(pool.map(A.simulate,[("absolute",v,lv) for v in values for lv in range(2)]))
        execute(GRID)
        refine=set()
        for lv in range(2):
            for i,v in enumerate(GRID):
                mask=np.array(cases[A.M.name("absolute",v,lv)]["passing"])
                if mask[-1,:,2].all():
                    prev=GRID[i-1] if i else 10000
                    refine.update(range(prev+25,v,25))
                    break
        execute(sorted(refine))
    A.S.write(A.OUT/"upper_extension_runs.json",dict(pin=A.S.sha(PIN),refinement=sorted(refine),cases=cases))


def score():
    runs=A.S.read(A.OUT/"upper_extension_runs.json")
    assert runs["pin"]==A.S.sha(PIN)
    summary,rows,histories,checks=Q.score_axis("absolute",sorted(set(GRID)|set(runs["refinement"])),runs["cases"])
    A.REVIEW.mkdir(parents=True,exist_ok=True)
    for file,table in (("upper_doses.csv",rows),("upper_histories.csv",histories)):
        A.D.csv_write(A.REVIEW/file,table)
    A.S.write(A.REVIEW/"upper_extension_assessment.json",dict(summary=summary,checks=checks,
        balance=max(r["balance"] for r in runs["cases"].values()),
        tables={f:A.S.sha(A.REVIEW/f) for f in ("upper_doses.csv","upper_histories.csv")},
        runs=A.S.sha(A.OUT/"upper_extension_runs.json")))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("register","run","score"))
    {"register":register,"run":run,"score":score}[parser.parse_args().action]()
