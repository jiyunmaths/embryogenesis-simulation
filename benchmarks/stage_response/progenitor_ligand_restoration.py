"""Restore intact extracellular ligand to settled partially withdrawn cells."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_ligand_retention as parent
from embryo.reporting import write_json

prior = parent.prior
paired = prior.source.paired
NAME = '2026-11-23-progenitor-ligand-restoration'
OUT = parent.OUT.with_name('progenitor-ligand-restoration-v1')
REVIEW = prior.ROOT/'archive/study-reviews'/NAME
PINS = prior.ROOT/'archive/study-launches'/NAME/'registration_pins.json'
TICKS = (224, 192, 256)


def readout(times, path, baseline, scale):
    labels = paired.classify(path)
    first = None
    if labels[-1] == 'G':
        misses = np.flatnonzero(labels != 'G')
        first = float(times[misses[-1]+1] if len(misses) else times[0])
    error = paired.max_error(path[-1], baseline, scale)
    return first, error


def run_case(cell, start, level, hold, baseline, arrays, key):
    for attempt in (prior.run_path, parent.retry):
        times, paths, info = attempt(cell, start, level, hold)
        scores = [readout(times, paths[m], baseline, cell.upper_bounds) for m in prior.METHODS]
        (first, distance), (ref_first, ref_distance) = scores
        agrees = first == ref_first and (distance <= 1e-6) == (ref_distance <= 1e-6)
        info.update(first_sustained_G=first, baseline_distance=distance,
                    baseline_recovered=distance <= 1e-6, qualified=bool(info['qualified'] and agrees))
        if info['qualified'] or attempt is parent.retry:
            parent.save_paths(arrays, key, (times,paths,info))
            if attempt is parent.retry:
                info['first_attempt'] = first_attempt
            return info
        first_attempt = parent.save_paths(arrays, key+'_first', (times,paths,info))


def run_tag(task):
    folder, row = task
    path = parent.OUT/row['trace']
    prior.check(row['qualified'] and paired.digest(path)==row['sha256'], 'parent trace checksum')
    cell = prior.source.parent.model.make_cell(row['gain'])
    cases, arrays = {}, {}
    with np.load(path) as z:
        intact = float(z['intact'])
        prior.check(0 < intact == row['intact'] and z['focal'] == row['focal'] == 16*row['history']+row['cell_id']
                    and z['gain'] == row['gain'], 'tag and intact ligand match')
        baseline = z['starts']
        arrays.update(baseline=baseline, gain=row['gain'], focal=row['focal'], intact=intact)
        for tick in TICKS:
            level = intact*tick/parent.FULL
            for i, op in enumerate(parent.OPS):
                key = f'd{tick}_{op}'
                start = z[key+'_BDF'][-1]
                previous = row['doses'][str(tick)][op]
                prior.check(previous['qualified'] and previous['ligand']==level and
                            previous['stop']==z[key+'_time'][-1] and
                            previous['endpoint']==str(paired.classify(start)) and
                            paired.max_error(start,z[key+'_Radau'][-1],cell.upper_bounds)<=1e-6,
                            'qualified dose endpoint')
                for action in (('hold',) if tick==parent.FULL else ('hold','restore')):
                    name = key+'_'+action
                    hold = action=='hold'
                    cases[name] = run_case(cell,start,level if hold else intact,hold,baseline[i],arrays,name)
    dest = folder/row['trace']
    np.savez_compressed(dest, **arrays)
    record = {k:row[k] for k in ('history','spread','cell_id','focal','gain','trace','intact')}
    record.update(parent_sha256=row['sha256'], sha256=paired.digest(dest), cases=cases)
    write_json(dest.with_suffix('.json'),record)
    return record


def main(folder, workers):
    for name, sha in json.loads(PINS.read_text())['files'].items():
        prior.check(paired.digest(prior.ROOT/name)==sha, 'changed registration input '+name)
    rows = json.loads((parent.REVIEW/'cells.json').read_text())
    prior.check(json.loads((parent.REVIEW/'result.json').read_text())['qualified'] and
                len(prior.source.prior.keyed(rows))==23 and len({r['history'] for r in rows})==13, 'parent cohort')
    folder.mkdir(parents=True,exist_ok=False)
    with ProcessPoolExecutor(workers) as pool:
        records = list(pool.map(run_tag, [(folder,r) for r in rows]))
    cases = [c for r in records for c in r['cases'].values()]
    summary = dict(qualified=all(c['qualified'] for c in cases), paths=len(cases), cells=len(records), histories=13,
                   max_path_error=max(c['error'] for c in cases), max_bound=max(c['bound'] for c in cases),
                   max_hold_drift=max(c['hold_drift'] for c in cases if c['hold_drift'] is not None),
                   retried=sum('first_attempt' in c for c in cases), registration_sha256=paired.digest(PINS))
    write_json(folder/'result.json',summary)
    REVIEW.mkdir(parents=True,exist_ok=True)
    write_json(REVIEW/'cells.json',records)
    write_json(REVIEW/'result.json',summary)
    print(json.dumps(summary))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=6)
    args = parser.parse_args()
    main(args.output,args.workers)
