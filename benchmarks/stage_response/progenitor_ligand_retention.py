"""Estimate GATA6-high retention boundaries by matched, independent ligand steps."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from benchmarks.stage_response import progenitor_ligand_withdrawal as prior
from embryo.reporting import write_json

NAME = '2026-11-23-progenitor-ligand-retention'
OUT = prior.OUT.with_name('progenitor-ligand-retention-v1')
REVIEW = prior.ROOT / 'archive/study-reviews' / NAME
PINS = prior.ROOT / 'archive/study-launches' / NAME / 'registration_pins.json'
OPS = ('sham', 'G', 'N')
FULL = 256
SCREEN = tuple(range(0, FULL+1, 32))
check = prior.check


def retry(cell, start, level, hold):
    """Both reference solvers restart from the same checkpoint under stricter tolerances."""
    signal = SimpleNamespace(ligand=lambda t: np.full(np.shape(t), level))
    paths = {m: None for m in prior.METHODS}
    for left, right in ((0., 3400.), (3400., 6800.)):
        grid = (np.r_[np.arange(0., 100.5, .5), np.arange(105., right+1., 5.)]
                if left == 0 else np.arange(left, right+1., 5.))
        for method, old in paths.items():
            sol = prior.source.prior.solve_segment(cell, signal.ligand, left, right,
                                                  start if old is None else old[-1], method)
            path = sol(grid).T
            paths[method] = path if old is None else np.concatenate((old, path[1:]))
        times = grid if left == 0 else np.r_[times, grid[1:]]
        stable = all(prior.source.sw.settled(cell,signal,times,x) for x in paths.values())
        if stable:
            break
    b, r = (paths[m] for m in prior.METHODS)
    scale = cell.upper_bounds
    called = prior.source.paired.classify
    label = str(called(b[-1]))
    error = prior.source.paired.max_error(b,r,scale)
    bound = max(prior.source.paired.physical_excursion(v,np.maximum(start,scale)) for v in paths.values())
    drift = max(prior.source.paired.max_error(v,start,scale) for v in paths.values()) if hold else None
    ok = (stable and label == str(called(r[-1])) and error <= 1e-6 and bound <= 1e-9 and
          (not hold or (label == str(called(start)) and drift <= 1e-6)))
    return times, paths, dict(initial=str(called(start)), endpoint=label, stop=times[-1], stable=stable,
                              ligand=level, hold_drift=drift, error=error, bound=bound, qualified=ok)


def save_paths(arrays, key, solution):
    times, paths, info = solution
    arrays[key+'_time'] = times
    for method, path in paths.items():
        arrays[key+'_'+method] = path
    return info


def run_tag(task):
    folder, row, source_row = task
    path = prior.OUT/row['trace']
    check(prior.source.paired.digest(path) == row['sha256'], 'withdrawal source checksum')
    check((row['gain'], row['focal'], row['parent_sha256']) ==
          (source_row['gain'], 16*row['history']+row['cell_id'], source_row['sha256'])
          and source_row['focal']==row['focal'], 'tag and gain')
    cell = prior.source.parent.model.make_cell(row['gain'])
    starts, expected, levels = {}, {}, []
    with np.load(path) as z:
        for op in OPS:
            prefix = 'post_pulse_'+op+'_intact'
            p = row['cases'][prefix]
            starts[op] = z[prefix+'_BDF'][-1]
            levels.append(p['ligand'])
            check(p['qualified'] and z[prefix+'_time'][-1]==p['stop'] and
                  prior.source.paired.max_error(starts[op], z[prefix+'_Radau'][-1], cell.upper_bounds) <= 1e-6
                  and str(prior.source.paired.classify(starts[op]))==p['endpoint'], 'qualified starting state')
            expected[op] = {0: row['cases']['post_pulse_'+op+'_zero']['endpoint'], FULL: p['endpoint']}
    intact = levels[0]
    check(intact > 0 and all(f==intact for f in levels), 'common conditioning dose')
    arrays = dict(starts=np.stack([starts[op] for op in OPS]), gain=row['gain'], focal=row['focal'], intact=intact)
    doses = {}

    def evaluate(tick):
        tick = int(tick)
        if tick not in doses:
            level = intact*tick/FULL
            cases = {}
            for op in OPS:
                key = f'd{tick}_{op}'
                case = save_paths(arrays, key, prior.run_path(cell, starts[op], level, tick==FULL))
                if not case['qualified']:
                    for suffix in ('time', *prior.METHODS):
                        arrays[key+'_first_'+suffix] = arrays.pop(key+'_'+suffix)
                    first = case
                    case = save_paths(arrays, key, retry(cell, starts[op], level, tick==FULL))
                    case['first_attempt'] = first
                cases[op] = case
            doses[tick] = cases
        g = doses[tick]['G']
        return g['endpoint']=='G' if g['qualified'] else None

    for tick in SCREEN:
        evaluate(tick)
    pending = list(zip(SCREEN, SCREEN[1:]))
    brackets = []
    while pending:
        lo, hi = pending.pop()
        a, b = evaluate(lo), evaluate(hi)
        if a is None or b is None or a == b:
            continue
        if hi-lo == 1:
            brackets.append([lo,hi])
        else:
            mid = (lo+hi)//2
            pending.extend(((lo,mid),(mid,hi)))
    controls = all(doses[t][op]['endpoint']==expected[op][t] for t in (0,FULL) for op in OPS)
    cases = [c for group in doses.values() for c in group.values()]
    dest = folder/row['trace']
    np.savez_compressed(dest, **arrays)
    record = {k:row[k] for k in ('history','spread','cell_id','focal','gain','trace')}
    record.update(intact=intact, Kd=cell.parameters['Kd'], brackets=sorted(brackets), controls=controls,
                  qualified=all(c['qualified'] for c in cases) and controls, parent_sha256=row['sha256'],
                  sha256=prior.source.paired.digest(dest), doses={str(t):doses[t] for t in sorted(doses)})
    write_json(dest.with_suffix('.json'),record)
    return record


def main(folder, workers):
    for name, digest in json.loads(PINS.read_text())['files'].items():
        check(prior.source.paired.digest(prior.ROOT/name)==digest, 'changed registration '+name)
    check(json.loads((prior.REVIEW/'result.json').read_text())['qualified'], 'qualified parent')
    keyed = prior.source.prior.keyed
    rows = keyed(json.loads((prior.REVIEW/'cells.json').read_text()))
    original = keyed(json.loads((prior.source.REVIEW/'cells.json').read_text()))
    check(len(rows)==23 and rows.keys()==original.keys() and len({k[0] for k in rows})==13, 'cohort inventory')
    folder.mkdir(parents=True,exist_ok=False)
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(run_tag, [(folder,rows[k],original[k]) for k in sorted(rows)]))
    cases = [c for r in results for v in r['doses'].values() for c in v.values()]
    summary = dict(qualified=all(r['qualified'] for r in results), paths=len(cases), cells=len(rows), histories=13,
                   max_path_error=max(c['error'] for c in cases), max_bound=max(c['bound'] for c in cases),
                   retried=sum('first_attempt' in c for c in cases), registration_sha256=prior.source.paired.digest(PINS))
    write_json(folder/'result.json', summary)
    REVIEW.mkdir(parents=True,exist_ok=True)
    write_json(REVIEW/'cells.json', results)
    write_json(REVIEW/'result.json', summary)
    print(json.dumps(summary))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    main(args.output,args.workers)
