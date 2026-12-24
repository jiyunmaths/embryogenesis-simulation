"""Inventory-limited pressure drive for the same physical junction."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import hashlib
import json
from pathlib import Path
from simulate import HERE, Case, run

def trial(job):
    case,n,zone,volume=job
    return run((case,n,'BDF'),inventory=volume,zone=zone)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    assert hashlib.sha256((HERE/'finite_donor_protocol.md').read_bytes()).hexdigest()=='e4ffff15a7686078895dab04261f2ef43a7961def3b42bd5ca92be9ce873bd60'
    source=json.loads((HERE.parent/'2026-12-02-e2-drainage/predictions.json').read_text())
    volume=source['measurements']['1.8'][2][0]
    tasks=[(Case(arm,plateau=hold),n,zone,volume)
           for n in (96,192) for hold in (5,23) for arm in ('rigid','thicken','peel')
           for zone in ((.25,1.) if arm=='peel' else (.25,))]
    args.output.mkdir(parents=True,exist_ok=True)
    with ProcessPoolExecutor(3) as pool:
        for row in pool.map(trial,tasks):
            filename=f"finite_{row['case']['arm']}_{row['case']['plateau']}_{row['n']}_{row['zone_um']}.json"
            (args.output/filename).write_text(json.dumps(row,allow_nan=False))
