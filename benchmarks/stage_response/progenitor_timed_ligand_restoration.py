"""Restore intact ligand after finite exposures to 75% in the same GATA6-high tags."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from benchmarks.stage_response import progenitor_ligand_restoration as parent
from embryo.reporting import write_json

prior, paired = parent.prior, parent.paired
NAME = '2026-11-23-progenitor-timed-ligand-restoration'
OUT = parent.OUT.with_name('progenitor-timed-ligand-restoration-v1')
REVIEW = prior.ROOT/'archive/study-reviews'/NAME
PINS = prior.ROOT/'archive/study-launches'/NAME/'registration_pins.json'
TICKS_PER_UNIT = 16
SCREEN = tuple(t*TICKS_PER_UNIT for t in (*range(25), 32, 64, 2600))
METHODS = prior.METHODS
check = prior.check


def constant_signal(level):
    return lambda t: np.full(np.shape(t), level)


def restored_case(cell, starts, intact, baseline, tight=False):
    signal = constant_signal(intact)
    source = SimpleNamespace(ligand=signal)
    grid = np.r_[np.arange(201)*.5, np.arange(105.,2601.,5.)]
    paths = {}
    for stop in ((2600,3400,6800) if tight else (2600,3400)):
        left = grid[-1] if paths else 0.
        local = np.arange(left,stop+1.,5.) if paths else grid
        for method in METHODS:
            old = paths.get(method)
            x0 = starts[method] if old is None else old[-1]
            if tight:
                sol = prior.source.prior.solve_segment(cell, signal, left, stop, x0, method)
                part = sol(local).T
            else:
                part = prior.segment(cell, x0, intact, local, method)
            paths[method] = part if old is None else np.concatenate((old,part[1:]))
        if left:
            grid = np.r_[grid,local[1:]]
        stable = all(prior.source.sw.settled(cell,source,grid,path) for path in paths.values())
        if stable:
            break
    b,r = (paths[m] for m in METHODS)
    bounds = cell.upper_bounds
    path_error = paired.max_error(b,r,bounds)
    excursion = max(paired.physical_excursion(paths[m],np.maximum(bounds,starts[m])) for m in METHODS)
    calls = [(str(paired.classify(v[0])),str(paired.classify(v[-1])),
              paired.max_error(v[-1],baseline,bounds)<=1e-6) for v in (b,r)]
    ok = stable and calls[0]==calls[1] and path_error<=1e-6 and excursion<=1e-9
    return grid, paths, dict(initial=calls[0][0], endpoint=calls[0][1], recovered_state=calls[0][2],
                             distance=paired.max_error(b[-1],baseline,bounds), error=path_error, bound=excursion,
                             stable=bool(stable), qualified=bool(ok), stop=stop)


def classify_switches(evaluate):
    """Bisect every screened endpoint change, including any intermediate third class."""
    for tick in SCREEN:
        evaluate(tick)
    pending = list(zip(SCREEN,SCREEN[1:]))
    brackets = []
    while pending:
        left,right = pending.pop()
        a,b = evaluate(left),evaluate(right)
        if a is None or b is None or a==b:
            continue
        if right-left<=1:
            brackets.append([left,right])
        else:
            mid = (left+right)//2
            pending.extend(((left,mid),(mid,right)))
    return sorted(brackets)


def run_tag(task):
    folder, row, control = task
    file = parent.parent.OUT/row['trace']
    ref_file = parent.OUT/control['trace']
    check(row['qualified'] and paired.digest(file)==row['sha256']==control['parent_sha256']
          and paired.digest(ref_file)==control['sha256'], 'parent trajectory integrity')
    cell = prior.source.parent.model.make_cell(row['gain'])
    scale = cell.upper_bounds
    with np.load(file) as saved, np.load(ref_file) as ref:
        tag = row['focal']
        check(tag==row['history']*16+row['cell_id']==saved['focal']==ref['focal']==control['focal'] and
              row['gain']==saved['gain']==ref['gain']==control['gain'], 'paired tag and gain')
        baseline = saved['starts'][parent.parent.OPS.index('G')]
        intact = float(saved['intact'])
        check(intact==ref['intact']==row['intact'] and str(paired.classify(baseline))=='G'
              and row['doses']['192']['G']['ligand']==.75*intact, 'conditioning and starting marker')
        low_time = saved['d192_G_time']
        check(low_time[-1]==2600., 'registered low-ligand horizon')
        grid = np.unique(np.r_[low_time, np.arange(32*TICKS_PER_UNIT+1)/TICKS_PER_UNIT])
        dense,arrays,source_errors = {},dict(low_time=grid, focal=tag, gain=row['gain'], intact=intact),[]
        for m in METHODS:
            dense[m] = prior.source.prior.solve_segment(cell,constant_signal(.75*intact),0.,2600.,baseline,m)
            x = dense[m](grid).T
            arrays['low_'+m] = x
            source_errors.append(paired.max_error(x[np.searchsorted(grid,low_time)],saved['d192_G_'+m],scale))
            check(paired.physical_excursion(x,np.maximum(scale,baseline))<=1e-9, 'low-path bounds')
        source_errors.append(paired.max_error(arrays['low_BDF'],arrays['low_Radau'],scale))
        check(max(source_errors)<=1e-6 and np.array_equal(
            paired.classify(arrays['low_BDF']),paired.classify(arrays['low_Radau'])), 'low path and markers')
        cases = {}

        def evaluate(tick):
            if tick not in cases:
                duration = tick/TICKS_PER_UNIT
                starts = {m:dense[m](duration) if tick else baseline.copy() for m in METHODS}
                key = f't{tick}'
                solution = restored_case(cell,starts,intact,baseline)
                if not solution[2]['qualified']:
                    first = parent.parent.save_paths(arrays,key+'_first',solution)
                    solution = restored_case(cell,starts,intact,baseline,tight=True)
                    solution[2]['first_attempt'] = first
                cases[tick] = parent.parent.save_paths(arrays,key,solution)
            return cases[tick]['endpoint'] if cases[tick]['qualified'] else None

        brackets = classify_switches(evaluate)
        controls = {}
        for tick,case in ((0,'d256_G_hold'),(SCREEN[-1],'d192_G_restore')):
            reference_time = ref[case+'_time']
            times = arrays[f't{tick}_time']
            check(np.array_equal(times[:len(reference_time)],reference_time), 'control clock')
            controls[case] = max(paired.max_error(arrays[f't{tick}_{m}'][:len(reference_time)],
                                                  ref[case+'_'+m],scale) for m in METHODS)
            check(control['cases'][case]['qualified'] and
                  control['cases'][case]['endpoint']==cases[tick]['endpoint'], 'anchor markers')
    dest = folder/row['trace']
    np.savez_compressed(dest,**arrays)
    record = {k:row[k] for k in ('trace','history','spread','cell_id','focal','gain','intact')}
    record.update(sha256=paired.digest(dest), parent_sha256=row['sha256'], control_sha256=control['sha256'],
                  source_error=max(source_errors), control_errors=controls, brackets=brackets,
                  qualified=max(controls.values())<=1e-6 and all(c['qualified'] for c in cases.values()),
                  cases={str(t):cases[t] for t in sorted(cases)})
    write_json(dest.with_suffix('.json'),record)
    return record


def main(folder,workers):
    for name,sha in json.loads(PINS.read_text())['files'].items():
        check(paired.digest(prior.ROOT/name)==sha,'changed registration '+name)
    keyed = prior.source.prior.keyed
    for review in (parent.REVIEW,parent.parent.REVIEW):
        check(json.loads((review/'result.json').read_text())['qualified'],'qualified parent study')
    rows, refs = (keyed(json.loads((r/'cells.json').read_text())) for r in (parent.parent.REVIEW,parent.REVIEW))
    check(rows.keys()==refs.keys() and len(rows)==23 and len({k[0] for k in rows})==13,'parent cohort')
    folder.mkdir(parents=True,exist_ok=False)
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(run_tag,[(folder,rows[k],refs[k]) for k in sorted(rows)]))
    cases = [c for row in results for c in row['cases'].values()]
    summary = dict(qualified=all(r['qualified'] for r in results),cells=len(results),histories=13,
                   restored_paths=len(cases), retried=sum('first_attempt' in c for c in cases),
                   max_path_error=max(c['error'] for c in cases), max_bound=max(c['bound'] for c in cases),
                   max_source_error=max(r['source_error'] for r in results),
                   max_control_error=max(max(r['control_errors'].values()) for r in results),
                   registration_sha256=paired.digest(PINS))
    write_json(folder/'result.json',summary)
    REVIEW.mkdir(parents=True,exist_ok=True)
    write_json(REVIEW/'cells.json',results)
    write_json(REVIEW/'result.json',summary)
    print(json.dumps(summary))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=OUT)
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    main(args.output,args.workers)
