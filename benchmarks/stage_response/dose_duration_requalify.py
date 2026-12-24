"""Requalification of the dose-duration map at tighter integrator tolerances (dose-duration-requalify-v1).

Reruns Part D of dose-duration-clamp-v1 (free pool; grid, bisection, critical-dose, near-critical and
fold-continuation rules unchanged) with rtol 1e-12, atol 1e-14 (were 1e-10, 1e-12). Gates unchanged
except that exact replication is replaced by a tolerance-consistency check against exposure-threshold-v1.
Not a blind test: every outcome of dose-duration-clamp-v1 is known.

Refuses to run until docs/dose_duration_requalify_protocol.json exists.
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
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import ligand_rescaled_self_activation as L
from benchmarks.stage_response import dose_duration_clamp as D
from embryo.reporting import write_json

PROTOCOL = B.ROOT/'docs/dose_duration_requalify_protocol.json'
PRIOR = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/dose-duration-clamp-v1')
KW = dict(rtol=1e-12, atol=1e-14, max_step=1.)
CONSISTENCY_TOL = 1e-6
R2_FACTOR = .1


def install():
    D.install()
    B.KW = dict(KW)  # read at call time by the integrators; inherited by forked workers


# ---------------------------------------------------------------- checks against earlier runs
def tolerance_consistency(out, ref, idx):
    """The 48 exposure-threshold-v1 replication paths: identical times and boxes, <= 1e-6 normalised state."""
    scale = S.arm_scale(D.ARM, ref)
    worst, n, boxes = 0., 0, 0
    for t in D.replication_tasks():
        name = D.v1_name(t)
        with np.load(out/'cases'/f'{D.key(t)}.npz') as a, np.load(D.V1/'cases'/name) as b:
            if a['times'].shape != b['times'].shape or not np.array_equal(a['times'], b['times']):
                return {'compared': n, 'max_normalized_difference': None, 'box_disagreements': None,
                        'note': f'clock mismatch {D.key(t)}'}
            worst = max(worst, float(np.max(np.abs(a['state'][:, :4*B.N+1]-b['state'][:, :4*B.N+1])/scale)))
        old = json.loads((D.V1/'cases'/name.replace('.npz', '.json')).read_text())['readouts']
        for k, v in idx[t]['readouts'].items():
            if isinstance(v, dict) and 'box' in v and k in old:
                boxes += int(np.count_nonzero(np.not_equal(v['box'], old[k]['box'])))
        n += 1
    return {'compared': n, 'max_normalized_difference': worst, 'box_disagreements': boxes}


def tolerance_effect(out, ref, idx):
    """Max normalised difference between this run's BDF grid paths and dose-duration-clamp-v1's (estimates v1 error)."""
    scale = S.arm_scale(D.ARM, ref)
    worst, n, at = 0., 0, None
    for t in D.d_grid_tasks():
        if t[5] != 'BDF' or t not in idx or not (PRIOR/'cases'/f'{D.key(t)}.npz').exists():
            continue
        with np.load(out/'cases'/f'{D.key(t)}.npz') as a, np.load(PRIOR/'cases'/f'{D.key(t)}.npz') as b:
            if not np.array_equal(a['times'], b['times']):
                continue
            e = float(np.max(np.abs(a['state'][:, :4*B.N+1]-b['state'][:, :4*B.N+1])/scale))
        n += 1
        if e > worst:
            worst, at = e, D.key(t)
    return {'compared': n, 'max_normalized_difference': worst, 'worst_task': at}


def top_pairs(out, ref, idx, k=5):
    scale = S.arm_scale(D.ARM, ref)
    rows = []
    for t in idx:
        o = t[:-1]+('Radau',)
        if t[-1] != 'BDF' or o not in idx:
            continue
        with np.load(out/'cases'/f'{D.key(t)}.npz') as a, np.load(out/'cases'/f'{D.key(o)}.npz') as b:
            dif = np.abs(a['state'][:, :4*B.N+1]-b['state'][:, :4*B.N+1])/scale
            i, j = np.unravel_index(int(np.argmax(dif)), dif.shape)
            rows.append({'task': D.key(t), 'max': float(dif[i, j]), 'time': float(a['times'][i]),
                         'cell': int(j//4) if j < 4*B.N else None, 'component': int(j % 4) if j < 4*B.N else 'pool'})
    return sorted(rows, key=lambda r: -r['max'])[:k]


def intersects(a, b):
    ia, ib = D.interval(a), D.interval(b)
    return ia is not None and ib is not None and max(ia[0], ib[0]) <= min(ia[1], ib[1])


def reproduction(dm, prior):
    """R1: every grid-s refined bracket and the s_crit bracket intersect dose-duration-clamp-v1's."""
    out, ok = {}, True
    for p in D.STARTS:
        rows = {}
        for s in D.S_GRID:
            a, b = dm[p]['rows'].get(str(s), {}).get('refined_bracket'), prior[p]['rows'].get(str(s), {}).get('refined_bracket')
            rows[str(s)] = {'this': a, 'prior': b, 'intersect': intersects(a, b)}
        sc = intersects(dm[p]['s_crit'], prior[p]['s_crit'])
        out[p] = {'rows': rows, 's_crit': {'this': dm[p]['s_crit'], 'prior': prior[p]['s_crit'], 'intersect': sc}}
        ok = ok and sc and all(v['intersect'] for v in rows.values())
    out['holds'] = bool(ok)
    return out


def interpret_d(dm, cont, aon):
    """D1-D5 and all-or-none exactly as registered for dose-duration-clamp-v1 Part D."""
    mid = lambda b: .5*(b['lo']+b['hi'])
    gmid = lambda b: float(np.sqrt(b['lo']*b['hi']))
    E8, E5 = D.EIGHT_EIGHT, D.FIVE_ELEVEN
    out = {'D1_critical_dose_inside_grid': all(dm[p]['s_crit']['hi'] is not None and dm[p]['s_crit']['hi'] <= .95
                                               and dm[p]['hi_persistent'] for p in D.STARTS)}
    mono = {}
    for p in D.STARTS:
        iv = [D.interval(dm[p]['rows'][str(s)]['refined_bracket']) for s in D.S_GRID if str(s) in dm[p]['rows']]
        mono[p] = all(not (iv[j][1] < iv[i][0]) for i in range(len(iv)) for j in range(i+1, len(iv)))
    out['D2_monotone_by_start'], out['D2_monotone'] = mono, all(mono.values())
    both = [s for s in D.S_GRID if str(s) in dm[E8]['rows'] and str(s) in dm[E5]['rows']
            and D.closed(dm[E8]['rows'][str(s)]['refined_bracket']) and D.closed(dm[E5]['rows'][str(s)]['refined_bracket'])]
    out['D3_closed_s'] = both
    out['D3_eight_eight_below_at_every_s'] = bool(both) and all(
        dm[E8]['rows'][str(s)]['refined_bracket']['hi'] <= dm[E5]['rows'][str(s)]['refined_bracket']['lo'] for s in both)
    a, b = dm[E8]['s_crit'], dm[E5]['s_crit']
    out['s_crit_eight_eight_above'] = bool(D.closed(a) and D.closed(b) and a['lo'] >= b['hi'])
    d4, d5 = {}, {}
    for p in D.STARTS:
        sc, sf = dm[p]['s_crit'], cont.get(p, {}).get('s_f')
        if not D.closed(sc):
            d4[p] = {'class': 'no_s_crit'}
        else:
            m = mid(sc)
            cls = ('separatrix_limited' if sf is None else 'ghost_limited' if abs(m-sf) <= .005 else
                   'separatrix_limited' if m > sf+.005 else 'contradiction')
            d4[p] = {'class': cls, 's_crit_mid': m, 's_crit_width': sc['hi']-sc['lo'], 's_f': sf}
        pts = []
        for s in dm[p]['near_critical_s']:
            r = dm[p]['rows'].get(str(s))
            if r and D.closed(r['refined_bracket']) and D.closed(sc) and mid(sc)-s > 0:
                pts.append((mid(sc)-s, gmid(r['refined_bracket'])))
        slope = float(np.polyfit(np.log([x for x, _ in pts]), np.log([y for _, y in pts]), 1)[0]) if len(pts) >= 3 else None
        d5[p] = {'points': pts, 'slope': slope, 'in_range': slope is not None and -.65 <= slope <= -.35}
    out['D4'], out['D4_ghost_limited_both'] = d4, all(d4[p]['class'] == 'ghost_limited' for p in D.STARTS)
    out['D5'], out['D5_slope_in_range_both'] = d5, all(d5[p]['in_range'] for p in D.STARTS)
    out['all_or_none_every_path'] = aon
    return out


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2, choices=(1, 2))
    ap.add_argument('--smoke', action='store_true', help='code-path check only: short clocks, small grids')
    args = ap.parse_args()
    install()
    if args.smoke:
        D.RELAX, D.FOLLOW, D.SHAM_END = 10., 10., 20.
        D.S_GRID, D.D_GRID, D.D_HOLD, D.DELTAS = (0., .5, .9), (.5, 5, 50), 50, (.01,)
    elif not PROTOCOL.exists():
        raise SystemExit('register docs/dose_duration_requalify_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    ref, _, _ = B.reference_state()
    write_json(out/'registration.json', {
        'protocol': json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None, 'smoke': args.smoke,
        'integrator_tolerances': B.KW,
        'arm': {'name': D.ARM, 'Kag2': L.arm_parameters(D.ARM)['Kag2'], 'vsn2': L.arm_parameters(D.ARM)['vsn2'],
                'Kaf_scale': L.kaf_scale(D.ARM)},
        'clocks': {'relax': D.RELAX, 'follow': D.FOLLOW, 'sham_end': D.SHAM_END},
        'grids': {'s': list(D.S_GRID), 'd': list(D.D_GRID), 'hold': D.D_HOLD, 'deltas': list(D.DELTAS)},
        'runtime': {'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
                    'platform': platform.platform(), 'nice': os.nice(0),
                    'threads': {k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')}}})
    idx, failures, searches, near = {}, [], [], {}

    def run_batch(ex, tasks):
        tasks = [t for t in dict.fromkeys(tasks) if t not in idx]
        pend = {ex.submit(D.run_task, t): t for t in tasks}
        for f in as_completed(pend):
            t = pend[f]
            try:
                row = f.result()
                idx[tuple(row['task'])] = row
                write_json(out/'cases'/f"{D.key(row['task'])}.json", row)
            except Exception as exc:
                failures.append({'task': list(map(str, t)), 'error': repr(exc)})
        write_json(out/'progress.json', {'finished': len(idx), 'failed': len(failures), 'failures': failures})

    def run_searches(ex, group, masks):
        for _ in range(D.STEPS):
            todo = [(sr, sr.mid()) for sr in group if not sr.done()]
            if not todo:
                return
            run_batch(ex, [sr.task(x) for sr, x in todo])
            for sr, x in todo:
                row = idx.get(sr.task(x))
                if row is None:
                    sr.steps.append({'x': x, 'p': None, 'failed': True})
                    sr.steps += [{'x': None, 'p': None, 'abandoned': True}]*(D.STEPS-len(sr.steps))
                    continue
                sr.update(x, D.frac(row, masks)[1])

    grid = D.d_grid_tasks()
    with ProcessPoolExecutor(args.workers, initializer=B._init, initargs=(str(out), ref.tolist())) as ex:
        run_batch(ex, grid)
        if not failures:
            masks = D.masks_from(idx)
            phase_a = []
            for p in D.STARTS:
                if not masks[('free', p)].any():
                    continue
                for s in D.S_GRID:
                    b = D.E.bracket({d: D.frac(idx[('free', p, 'inhibit', s, d, 'BDF')], masks)[1] for d in D.D_GRID})
                    if D.closed(b):
                        phase_a.append(D.Search(('D', p, s), lambda x, m, p=p, s=s: ('free', p, 'inhibit', s, x, m),
                                                b['lo'], b['hi'], 'geom'))
                sc = D.s_crit({s: D.frac(idx[('free', p, 'inhibit', s, D.D_HOLD, 'BDF')], masks)[1] for s in D.S_GRID})
                if D.closed(sc):
                    phase_a.append(D.Search(('S', p), lambda x, m, p=p: ('free', p, 'inhibit', x, D.D_HOLD, m),
                                            sc['lo'], sc['hi'], 's'))
            run_searches(ex, phase_a, masks)
            searches += phase_a
            for sr in phase_a:
                if sr.rule == 's':
                    near[sr.name[1]] = [round(sr.lo-dl, 12) for dl in D.DELTAS if sr.lo-dl >= 0]
            run_batch(ex, [('free', p, 'inhibit', s, d, 'BDF') for p, ss in near.items() for s in ss for d in D.D_GRID])
            phase_c = []
            for p, ss in near.items():
                for s in ss:
                    ser = {d: D.frac(idx[t], masks)[1] for d in D.D_GRID if (t := ('free', p, 'inhibit', s, d, 'BDF')) in idx}
                    b = D.E.bracket(ser) if len(ser) == len(D.D_GRID) else None
                    if D.closed(b):
                        phase_c.append(D.Search(('D', p, s), lambda x, m, p=p, s=s: ('free', p, 'inhibit', s, x, m),
                                                b['lo'], b['hi'], 'geom'))
            run_searches(ex, phase_c, masks)
            searches += phase_c
            run_batch(ex, [sr.task(x, 'Radau') for sr in searches for x in (sr.lo, sr.hi)
                           if not (sr.rule == 's' and x >= 1.)])

    rows = sorted(idx.values(), key=lambda r: list(map(str, r['task'])))
    write_json(out/'cases.json', rows)
    report = {'failures': failures, 'searches': [sr.record() for sr in searches], 'integrator_tolerances': B.KW}
    complete = not failures and all(t in idx for t in grid)
    gates = {'complete': complete}
    if idx:
        sm = D.solver_metrics(idx, out, ref, lambda t: True)
        report['solver'] = sm
        report['max_budget'] = max(r['budget_relative_max'] for r in idx.values())
        report['max_slack'] = max(r['physical_box_slack'] for r in idx.values())
        report['top_pairs'] = top_pairs(out, ref, idx)
        gates.update({'solver_path_error': sm['max_normalized_solver_path_error'] <= 1e-6,
                      'endpoint_label_agreement': sm['solver_label_disagreements'] == 0,
                      'ligand_budget': report['max_budget'] <= 1e-9, 'physical_box': report['max_slack'] <= 1e-9,
                      'challenge_end_sampled': all(r['readouts'].get('challenge_end_time_sampled', True) for r in idx.values())})
    if complete:
        masks = D.masks_from(idx)
        cont = {p: D.continuation(ref, out, p) for p in D.STARTS}
        report['continuation'] = cont
        gates['continuation'] = all('error' not in c and c['max_residual'] <= 1e-10 for c in cont.values())
        dm = D.d_metrics(idx, masks, near)
        report['part_D'] = dm
        report['unresolved_end_cells'] = D.unresolved(idx, masks)
        report['interpretation'] = interpret_d(dm, cont, D.all_or_none(idx, masks))
        if args.smoke:
            report['tolerance_consistency'] = {'note': 'skipped in smoke (clocks differ)'}
            gates['tolerance_consistency'] = gates['consistency'] = True
        else:
            tc = tolerance_consistency(out, ref, idx)
            report['tolerance_consistency'] = tc
            gates['tolerance_consistency'] = bool(tc['max_normalized_difference'] is not None and tc['compared'] == 48
                                                  and tc['max_normalized_difference'] <= CONSISTENCY_TOL
                                                  and tc['box_disagreements'] == 0)
            report['consistency'] = D.consistency(dm)
            gates['consistency'] = all(v['overlap'] for v in report['consistency'].values())
            prior = json.loads((PRIOR/'result.json').read_text())
            report['tolerance_effect'] = tolerance_effect(out, ref, idx)
            report['continuation_vs_prior'] = {p: {'this': cont[p].get('s_f'), 'prior': prior['continuation'][p].get('s_f')}
                                               for p in D.STARTS}
            r1 = reproduction(dm, prior['part_D'])
            v1max = prior['solver_D']['max_normalized_solver_path_error']
            report['interpretation']['R1_prior_reproduced'] = r1
            report['interpretation']['R2_integration_error'] = {
                'this_max': sm['max_normalized_solver_path_error'], 'prior_max': v1max,
                'holds': bool(sm['max_normalized_solver_path_error'] <= min(1e-6, R2_FACTOR*v1max))}
    report['gates'] = gates
    report['qualified'] = bool(all(gates.values()) and not failures)
    write_json(out/'result.json', report)
    if args.smoke:  # gate values only: refinement counts or outcomes must not be seen before registration
        print('failed', len(failures), 'gates', gates)
    else:
        print('paths', len(idx), 'failed', len(failures), 'qualified', report['qualified'])


if __name__ == '__main__':
    main()
