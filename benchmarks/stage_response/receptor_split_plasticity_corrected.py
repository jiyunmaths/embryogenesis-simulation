"""Corrected Part A for receptor-split-plasticity (receptor-split-plasticity-v1-corrected).

receptor-split-plasticity-v1 crashed after Part A (docs/receptor_split_plasticity_assessment.md):
natural continuation stepped over the upward fold of the uniform branch onto another branch
without recording it, and a failed edge bisection returned None. This wrapper keeps the v1
module's model, reference, variants and every Part B function unchanged and replaces only:

- continuation: a step is accepted only if Newton converges, the state moves by at most
  DZ_MAX, and the sign of det(uniform Jacobian) is unchanged (a sign change means the
  solution is on another branch). Rejected steps are halved down to U_TOL; then a fold is
  recorded at the last accepted point, which is kept as a branch point, and that direction
  stops. The grid is anchored at multiples of DU from 0 to U_MAX;
- edge refinement: bisection tracks the branch from the in-branch side with the same
  acceptance rule; an untrackable midpoint counts as off-branch and is flagged, so an edge
  is always a number;
- dynamic confirmation: the window midpoint is reached by branch tracking; failure is
  recorded instead of crashing.

Refuses to run until docs/receptor_split_plasticity_corrected_protocol.json exists.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import scipy

from benchmarks.stage_response import receptor_split_plasticity as B
from embryo.reporting import write_json

PROTOCOL = B.ROOT/'docs/receptor_split_plasticity_corrected_protocol.json'
DZ_MAX = .05


def det_sign(cell, lig, z):
    return int(np.sign(np.linalg.det(B.uniform_jacobian(cell, lig, z))))


def accept(cell, lig, z_from, u_to, sign):
    """Newton from z_from at u_to; return the state only if it stays on the same branch."""
    z, res = B.newton(cell, lig, z_from, u_to)
    if z is None or np.max(np.abs(z-z_from)) > DZ_MAX or det_sign(cell, lig, z) != sign:
        return None, np.inf
    return z, res


def track(cell, lig, z, u, target, sign):
    """Follow the branch from (z, u) to target in halving substeps; return (z, u, res, reached)."""
    zn, res = accept(cell, lig, z, target, sign)
    h = target-u
    while zn is None and abs(h) > B.U_TOL:
        h /= 2
        zs, rs = accept(cell, lig, z, u+h, sign)
        if zs is not None:
            z, u, res = zs, u+h, rs
            h = target-u
            zn, res2 = accept(cell, lig, z, target, sign)
            res = res2 if zn is not None else res
    if zn is None:
        return z, u, res, False
    return zn, float(target), res, True


def point(cell, lig, z, u, res, **extra):
    uni, diff = B.eig_pair(cell, lig, z)
    return {'source': float(u), 'state': z.tolist(), 'residual': float(res),
            'uniform_max_real': uni, 'differing_max_real': diff, **extra}


def continue_branch(variant, ref):
    model, _ = B.M.make_model(B.parameters(), 'shared', B.N)
    cell, lig = B.make_cell(variant, ref), model.ligand
    sign = det_sign(cell, lig, ref)
    k0 = int(np.floor(B.REFERENCE_SOURCE/B.DU+1e-9))
    grid = np.arange(0, int(round(B.U_MAX/B.DU))+1)*B.DU
    grids = {-1: grid[:k0+1][::-1], 1: grid[k0+1:]}
    grids[-1] = grids[-1][grids[-1] < B.REFERENCE_SOURCE-1e-15]
    res0 = float(np.max(np.abs(B.uniform_rhs(cell, lig, ref, B.REFERENCE_SOURCE))))
    points, folds = [point(cell, lig, ref, B.REFERENCE_SOURCE, res0, reference=True)], []
    for direction, targets in grids.items():
        z, u = ref.copy(), B.REFERENCE_SOURCE
        for target in targets:
            zt, ut, res, ok = track(cell, lig, z, u, float(target), sign)
            if not ok:
                if abs(ut-u) > 1e-15:
                    points.append(point(cell, lig, zt, ut, res, substep=True, fold_side=direction))
                folds.append({'direction': direction, 'last_source': float(ut), 'next_grid_source': float(target),
                              'note': 'no branch continuation within the substep tolerance: fold or branch end'})
                break
            z, u = zt, ut
            points.append(point(cell, lig, z, u, res))
    points.sort(key=lambda p: p['source'])
    return points, folds, cell, lig, sign


def refine_boundary(cell, lig, a, b, sign):
    """Bisect the window condition between adjacent branch points a < b; returns (edge, flagged)."""
    lo, hi, flagged = a, b, False
    while hi['source']-lo['source'] > B.U_TOL:
        mid = .5*(lo['source']+hi['source'])
        z, _, res, ok = track(cell, lig, np.array(lo['state']), lo['source'], mid, sign)
        if not ok:
            hi, flagged = {**hi, 'source': mid}, True
            continue
        p = point(cell, lig, z, mid, res)
        if B.in_window(p) == B.in_window(lo):
            lo = p
        else:
            hi = p
    return .5*(lo['source']+hi['source']), flagged


def windows(points, folds, cell, lig, sign):
    out, flag = [], [B.in_window(p) for p in points]
    fold_dirs = {f['direction'] for f in folds}
    i = 0
    while i < len(points):
        if not flag[i]:
            i += 1
            continue
        j = i
        while j+1 < len(points) and flag[j+1]:
            j += 1
        if i > 0:
            left, lf = refine_boundary(cell, lig, points[i-1], points[i], sign)
        else:
            left, lf = points[i]['source'], False
        if j+1 < len(points):
            right, rf = refine_boundary(cell, lig, points[j], points[j+1], sign)
        else:
            right, rf = points[j]['source'], False
        out.append({'lower': left, 'upper': right, 'grid_points': j-i+1,
                    'lower_at_fold': i == 0 and -1 in fold_dirs, 'upper_at_fold': j+1 == len(points) and 1 in fold_dirs,
                    'open_at_scan_edge': (i == 0 and -1 not in fold_dirs) or (j+1 == len(points) and 1 not in fold_dirs),
                    'edge_bisection_flagged': bool(lf or rf),
                    'max_differing_rate': max(points[k]['differing_max_real'] for k in range(i, j+1))})
        i = j+1
    return out


def part_a(ref, names):
    rows = {}
    for v in names:
        pts, folds, cell, lig, sign = continue_branch(v, ref)
        S = np.array([p['state'] for p in pts])
        jump = float(np.max(np.abs(np.diff(S, axis=0)))) if len(pts) > 1 else 0.
        rows[v] = {'points': pts, 'folds': folds, 'windows': windows(pts, folds, cell, lig, sign),
                   'max_residual': max(p['residual'] for p in pts), 'det_sign': sign,
                   'max_adjacent_state_change': jump}
    return rows


def confirmation_start(variant, ref, row):
    """Branch-tracked uniform state at the first window's midpoint, or None."""
    if not row['windows']:
        return None
    w = row['windows'][0]
    u = .5*(w['lower']+w['upper'])
    model, _ = B.M.make_model(B.parameters(), 'shared', B.N)
    cell, lig = B.make_cell(variant, ref), model.ligand
    below = [p for p in row['points'] if p['source'] <= u]
    near = max(below, key=lambda p: p['source'])
    z, _, _, ok = track(cell, lig, np.array(near['state']), near['source'], u, row['det_sign'])
    return (u, z) if ok else (u, None)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2, choices=(1, 2))
    ap.add_argument('--smoke', action='store_true', help='code-path check only: shortened clocks, not a study run')
    args = ap.parse_args()
    part_a_names = list(B.VARIANTS)
    if args.smoke:
        # Code-path check only: Part A for the published law only, Part B with 10-unit clocks for two laws.
        B.RELAX, B.FOLLOW, B.SEED_END, B.DURATIONS = 10., 10., 20., (5,)
        B.SHAM_END = B.RELAX+max(B.DURATIONS)+B.FOLLOW
        B.VARIANTS = {k: B.VARIANTS[k] for k in ('published', 'constant')}
        part_a_names = ['published']
    elif not PROTOCOL.exists():
        raise SystemExit('register docs/receptor_split_plasticity_corrected_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    ref, ref_res, seed_state = B.reference_state()
    write_json(out/'registration.json', {
        'protocol': json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None, 'smoke': args.smoke,
        'reference': {'state': ref.tolist(), 'residual': ref_res, 'window_hold_seed_state': seed_state.tolist()},
        'runtime': {'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
                    'platform': platform.platform(), 'nice': os.nice(0),
                    'threads': {k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')}}})
    a = part_a(ref, part_a_names)
    write_json(out/'part_a.json', a)
    seed_tasks, failures = [], []
    for v, r in a.items():
        start = confirmation_start(v, ref, r)
        if start is None:
            continue
        u, z = start
        if z is None:
            failures.append({'kind': 'seed_start', 'task': [v, str(u)], 'error': 'midpoint not reachable on branch'})
            continue
        for prof in B.PROFILES:
            for m in B.METHODS:
                seed_tasks.append((v, u, z.tolist(), prof, m))
    results, seeds = [], []
    tasks = B.part_b_tasks()
    with ProcessPoolExecutor(args.workers, initializer=B._init, initargs=(str(out), ref.tolist())) as ex:
        pend = {ex.submit(B.run_b, t): ('B', t) for t in tasks}
        pend.update({ex.submit(B.run_seed, t): ('seed', t[:2]+t[3:]) for t in seed_tasks})
        for f in as_completed(pend):
            kind, t = pend[f]
            try:
                row = f.result()
                (results if kind == 'B' else seeds).append(row)
                write_json(out/'cases'/('-'.join(map(str, row['task']))+'.json'), row)
            except Exception as exc:
                failures.append({'kind': kind, 'task': list(map(str, t)), 'error': repr(exc)})
            write_json(out/'progress.json', {'finished': len(results)+len(seeds), 'failed': len(failures),
                                             'total': len(tasks)+len(seed_tasks), 'failures': failures})
    results.sort(key=lambda r: list(map(str, r['task'])))
    write_json(out/'cases.json', results)
    write_json(out/'seeds.json', seeds)
    report = B.assess_b(results, out) if len(results) == len(tasks) else {'gates': {'all_paths': False}}
    report['part_a_gates'] = {
        'continuation_residual': max(r['max_residual'] for r in a.values()) <= 1e-10,
        'branch_continuity': max(r['max_adjacent_state_change'] for r in a.values()) <= DZ_MAX}
    report['failures'] = failures
    report['qualified'] = bool(all(report['gates'].values()) and all(report['part_a_gates'].values()) and not failures)
    write_json(out/'result.json', report)
    print('B', len(results), 'seeds', len(seeds), 'failed', len(failures), 'qualified', report['qualified'])


if __name__ == '__main__':
    main()
