"""Extend the flagged ERK depletions and their controls in synchronized blocks."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from benchmarks.stage_response import progenitor_matched_erk as parent
from benchmarks.stage_response import progenitor_repair_scoring as audit
from embryo.reporting import write_json


STUDY = 'progenitor-matched-erk-settling-v1'
SOURCE = parent.model.PARENT.parent / parent.NAME
ROOT = parent.model.ROOT
PRIOR = ROOT / 'archive/study-reviews/2026-11-22-progenitor-matched-erk'
PINS = ROOT / 'archive/study-launches/2026-11-22-progenitor-matched-erk-settling/registration_pins.json'
START, BLOCK, WINDOW = 600, 200, 100


def affected():
    exceptions = json.loads((PRIOR/'result.json').read_text())['exceptions']
    keys = [e[0].split('/') for e in exceptions]
    return sorted({(t, int(s), int(p)) for t, s, p, _, _ in keys})


def branches():
    for group in affected():
        with np.load(parent.path_for(SOURCE, *group, 'BDF')) as old:
            for key in old.files:
                if key.endswith('_indices'):
                    yield (*group, key.removesuffix('_indices'))


def filename(folder, endpoint, branch):
    return folder / f't{endpoint}' / ('-'.join(map(str, branch))+'.npz')


def marker_history(path, n):
    return audit.classify(path[:, :4*n].reshape(len(path), n, 4))


def window(pool, times, path):
    tail = path[times >= times[-1]-WINDOW]
    scale = pool.scale()
    rate = max(np.max(np.abs(pool.physical_rhs(row))/scale) for row in tail)
    span = np.max(np.ptp(tail[:, :-2], axis=0)/scale)
    markers = marker_history(tail, pool.n)
    stable = bool(np.all(markers == markers[-1]))
    return {'rate': float(rate), 'span': float(span), 'constant_classes': stable,
            'settled': bool(rate <= 1e-6 and span <= 1e-6 and stable)}


def check_trajectory(pool, times, path, initial):
    checks = parent.model.X.path_checks(pool, times, path, initial)
    increments = path[:, -3:] - path[0, -3:]
    residual = pool.n*increments[:, 0] - (increments[:, 1]-increments[:, 2])
    block_budget = np.max(np.abs(residual))/max(1., pool.n*abs(path[0, -3]))
    return {'budget': checks['budget_relative'], 'block_budget': float(block_budget),
            'slack': checks['physical_slack']}


def advance(task):
    out, left, branch = task
    template, spread, history, arm = branch
    with np.load(parent.path_for(SOURCE, template, spread, history, 'BDF')) as old:
        previous = old[arm]
        gains = old[arm+'_gains']
        old_times = old['times']
    pool = parent.model.X.Pool([parent.model.make_cell(v) for v in gains], parent.model.ligand())
    scale = np.r_[np.tile(parent.model.make_cell().upper_bounds, pool.n), 1.]
    reference_check = {}
    saved = {}
    if left == START:
        ts, replay = parent.model.X.integrate(pool, previous[0], 0., START, 'Radau')
        audit.check(np.array_equal(ts, old_times), 'parent reference clock mismatch')
        reference_check = check_trajectory(pool, ts, replay, previous[0])
        reference_check['disagreement'] = float(np.max(np.abs(previous[:, :-2]-replay[:, :-2])/scale))
        reference_check['classes_agree'] = bool(np.array_equal(marker_history(previous, pool.n),
                                                                marker_history(replay, pool.n)))
        starts = {'BDF': previous[-1], 'Radau': replay[-1]}
        saved['reference_prefix'] = replay
    else:
        with np.load(filename(out, left, branch)) as old_block:
            starts = {method: old_block[method][-1] for method in ('BDF', 'Radau')}
    checks = {}
    for method, start in starts.items():
        times, path = parent.model.X.integrate(pool, start, left, left+BLOCK, method)
        audit.check(np.array_equal(times, np.arange(left, left+BLOCK+1, 5)) and
                    np.array_equal(path[0], start) and np.all(np.isfinite(path)), 'invalid continuation')
        saved[method] = path
        saved['times'] = times
        checks[method] = {**window(pool, times, path), **check_trajectory(pool, times, path, previous[0])}
    bdf, radau = saved['BDF'], saved['Radau']
    discrepancy = float(np.max(np.abs(bdf[:, :-2]-radau[:, :-2])/scale))
    agree = bool(np.array_equal(marker_history(bdf[-1:], pool.n), marker_history(radau[-1:], pool.n)))
    numeric = all(c[k] <= 1e-9 for c in checks.values() for k in ('budget', 'block_budget', 'slack'))
    if reference_check:
        numeric &= (reference_check['disagreement'] <= 1e-6 and reference_check['classes_agree']
                    and all(reference_check[k] <= 1e-9 for k in ('budget', 'block_budget', 'slack')))
    path = filename(out, left+BLOCK, branch)
    temporary = path.with_suffix('.part')
    with temporary.open('wb') as handle:
        np.savez_compressed(handle, **saved)
    temporary.replace(path)
    return {'branch': branch, 'end': left+BLOCK, 'reference': reference_check, 'solvers': checks,
            'disagreement': discrepancy, 'endpoint_classes_agree': agree,
            'numeric_ok': bool(numeric and discrepancy <= 1e-6 and agree),
            'settled': all(c['settled'] for c in checks.values()), 'sha256': audit.digest(path)}


def run(out, workers):
    pins = json.loads(PINS.read_text())
    for name, expected in pins['files'].items():
        audit.check(audit.digest(ROOT/name) == expected, f'changed pin: {name}')
    out.mkdir(parents=True, exist_ok=False)
    write_json(out/'registration.json', pins)
    keys = list(branches())
    left, consecutive = START, 0
    records = []
    with ProcessPoolExecutor(workers) as executor:
        while consecutive < 2:
            right = left+BLOCK
            (out/f't{right}').mkdir()
            rows = list(executor.map(advance, [(out, left, k) for k in keys]))
            write_json(out/f't{right}'/'checks.json', rows)
            all_settled = all(r['settled'] for r in rows)
            consecutive = consecutive+1 if all_settled else 0
            records.append({'end': right, 'settled_paths': sum(r['settled'] for r in rows),
                            'numeric_ok': all(r['numeric_ok'] for r in rows)})
            write_json(out/'progress.json', records)
            print(f't={right}: {records[-1]["settled_paths"]}/{len(keys)} paths settled', flush=True)
            if not records[-1]['numeric_ok']:
                raise RuntimeError(f'Numerical check failed at {right}. See saved block checks.')
            left = right
    write_json(out/'completed.json', {'stop': left, 'paths': len(keys), 'blocks': records,
                                      'pin_sha256': audit.digest(PINS)})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=SOURCE.parent/STUDY)
    parser.add_argument('--workers', type=int, default=8)
    args = parser.parse_args()
    run(args.output, args.workers)
