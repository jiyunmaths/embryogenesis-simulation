"""Remove the extracellular depletion cue from paired, settled single-cell states."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks.stage_response import progenitor_double_positive_rechallenge as source
from embryo.reporting import write_json

NAME = '2026-11-23-progenitor-ligand-withdrawal'
ROOT = source.prior.ROOT
OUT = source.OUT.with_name('progenitor-ligand-withdrawal-v1')
REVIEW = ROOT / 'archive/study-reviews' / NAME
PINS = ROOT / 'archive/study-launches' / NAME / 'registration_pins.json'
ARMS = ('post_pulse', 'original')
CUES = ('hold', 'intact', 'zero')
METHODS = ('BDF', 'Radau')
check = source.check


def dose(cue, operation, levels):
    return {'hold': levels[operation], 'intact': levels['sham'], 'zero': 0.}[cue]


def segment(cell, start, ligand, times, method):
    sol = solve_ivp(lambda t, x: cell.rhs(x, ligand), (times[0], times[-1]), start,
                    jac=lambda t, x: cell.jacobian(x, ligand), method=method, t_eval=times,
                    rtol=2e-11, atol=2e-13, max_step=20.)
    check(sol.success and np.array_equal(sol.t, times), 'withdrawal integration')
    return sol.y.T


def run_path(cell, x0, ligand, hold):
    times = np.r_[np.arange(0., 100.5, .5), np.arange(105., 2601., 5.)]
    paths = {m: segment(cell, x0, ligand, times, m) for m in METHODS}
    forcing = SimpleNamespace(ligand=lambda t: np.full(t.shape, ligand))
    def settled():
        return all(source.sw.settled(cell, forcing, times, arr) for arr in paths.values())

    stable = settled()
    if not stable:
        extra = np.arange(2600., 3401., 5.)
        for method, path in paths.items():
            tail = segment(cell, path[-1], ligand, extra, method)
            paths[method] = np.concatenate((path, tail[1:]))
        times = np.r_[times, extra[1:]]
        stable = settled()
    primary, reference = (paths[m] for m in METHODS)
    scale = cell.upper_bounds
    error = source.paired.max_error(primary, reference, scale)
    bound = max(source.paired.physical_excursion(v, np.maximum(scale, x0)) for v in paths.values())
    labels = [str(source.paired.classify(v[-1])) for v in paths.values()]
    initial = str(source.paired.classify(x0))
    drift = max(source.paired.max_error(v, x0, scale) for v in paths.values()) if hold else None
    qualified = (stable and labels[0] == labels[1] and error <= 1e-6 and bound <= 1e-9
                 and (not hold or (drift <= 1e-6 and labels[0] == initial)))
    return times, paths, dict(initial=initial, endpoint=labels[0], stop=times[-1], stable=stable,
                              ligand=ligand, hold_drift=drift, error=error, bound=bound, qualified=qualified)


def run_tag(task):
    folder, row = task
    parent_trace = source.OUT / row['trace']
    check(row['qualified'] and source.paired.digest(parent_trace) == row['sha256'], 'parent trace integrity')
    cell = source.parent.model.make_cell(row['gain'])
    records, arrays = {}, {}
    with np.load(parent_trace) as z:
        check(z['focal'] == row['focal'] == 16 * row['history'] + row['cell_id']
              and z['gain'] == row['gain'] and z['times'][-1] == row['stop'], 'parent tag and clock')
        levels = {op: float(z['ligand_'+op][-1]) for op in source.OPS}
        check(all(np.isfinite(v) and v >= 0 for v in levels.values()), 'finite physical ligand')
        for arm in ARMS:
            idx = z['names'].tolist().index(arm)
            for op_index, op in enumerate(source.OPS):
                x0 = z[op][-1, idx]
                check(str(source.paired.classify(x0)) == row['calls'][arm]['triple'][op_index], 'parent marker')
                for cue in CUES:
                    key = f'{arm}_{op}_{cue}'
                    times, paths, records[key] = run_path(cell, x0, dose(cue, op, levels), cue == 'hold')
                    arrays[key+'_time'] = times
                    for method, path in paths.items():
                        arrays[key+'_'+method] = path
    dest = folder / row['trace']
    np.savez_compressed(dest, **arrays)
    rec = {k:row[k] for k in ('spread', 'history', 'cell_id', 'focal', 'gain', 'trace')}
    rec.update(sha256=source.paired.digest(dest), parent_sha256=row['sha256'], cases=records)
    write_json(dest.with_suffix('.json'), rec)
    return rec


def main(folder, workers):
    for name, sha in json.loads(PINS.read_text())['files'].items():
        check(source.paired.digest(ROOT/name) == sha, 'changed registration input '+name)
    rows = json.loads((source.REVIEW/'cells.json').read_text())
    check(json.loads((source.REVIEW/'result.json').read_text())['qualified'] and
          len(source.prior.keyed(rows)) == 23 and len({r['history'] for r in rows}) == 13, 'parent cohort')
    folder.mkdir(parents=True, exist_ok=False)
    with ProcessPoolExecutor(workers) as pool:
        results = list(pool.map(run_tag, [(folder, r) for r in rows]))
    cases = [case for row in results for case in row['cases'].values()]
    summary = dict(cells=len(results), histories=13, paths=len(cases), qualified=all(c['qualified'] for c in cases),
                   max_path_error=max(c['error'] for c in cases), max_bound=max(c['bound'] for c in cases),
                   max_hold_drift=max(c['hold_drift'] for c in cases if c['hold_drift'] is not None),
                   registration_sha256=source.paired.digest(PINS))
    write_json(folder/'result.json', summary)
    REVIEW.mkdir(parents=True, exist_ok=True)
    write_json(REVIEW/'cells.json', results)
    write_json(REVIEW/'result.json', summary)
    print(json.dumps(summary))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=OUT)
    parser.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    main(args.output, args.workers)
