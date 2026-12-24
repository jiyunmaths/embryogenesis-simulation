"""Self-activation strength and the direction of plasticity (self-activation-plasticity-v1).

Nine arms vary GATA6 self-activation through its threshold (Kag2 = 0.55/g) and NANOG
self-activation through its maximum rate (vsn2 = 1.0*n), g in {0.7, 0.8, 1.0}, n in {1, 2, 3}.
g = n = 1 is the published De Mot circuit. Part A maps uniform shared-pool equilibria per arm
(multi-start Newton; descriptive, not a complete enumeration). Part B reuses the
receptor-split-plasticity Part B functions unchanged: same starting states, boxes, schedule,
doses, durations and integrators, with the arm's cell law swapped in.

Uncalibrated model units. No cell type or box enters the right-hand side. Refuses to run
until docs/self_activation_plasticity_protocol.json exists.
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
from embryo.receptor_variants import ReceptorVariantCircuit
from embryo.reporting import write_json

PROTOCOL = B.ROOT/'docs/self_activation_plasticity_protocol.json'
REPLICATION = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'
                   'receptor-split-plasticity-v1-corrected')
G_LEVELS, N_LEVELS = (.7, .8, 1.), (1., 2., 3.)
ARMS = {f'g{g:g}_n{n:g}': (g, n) for g in G_LEVELS for n in N_LEVELS}
PUBLISHED = 'g1_n1'
PART_A_STARTS, PART_A_SEED = 2000, 20261121
CONDITIONS = {'zero_source': (1., 0.), 'inhibited': (0., 0.), 'excess': (1., .008)}
ERASE_TOL = 1e-3


def arm_parameters(arm):
    g, n = ARMS[arm]
    p = dict(B.parameters()['parameters'])
    p['Kag2'] = .55/g
    p['vsn2'] = 1.0*n
    return p


def make_cell(arm, ref, erk_scale=1.):
    """Published receptor law (both feedbacks on) at the arm's parameters; the reference is unused."""
    return ReceptorVariantCircuit(arm_parameters(arm), 1., (ref[0], ref[1]), True, True, erk_scale=erk_scale)


def install():
    """Route the base module's Part B through the arms (inherited by forked workers)."""
    B.make_cell = make_cell
    B.VARIANTS = {a: None for a in ARMS}


# ---------------------------------------------------------------- Part A
def projected_newton(cell, lig, z, u, ub, tol=1e-13, iterations=80):
    z = np.clip(np.array(z, dtype=float), 0, ub)
    for _ in range(iterations):
        f = B.uniform_rhs(cell, lig, z, u)
        if np.max(np.abs(f)) < tol:
            break
        try:
            step = np.linalg.solve(B.uniform_jacobian(cell, lig, z), f)
        except np.linalg.LinAlgError:
            return None, np.inf
        z = np.clip(z-step, 0, ub)
        if not np.isfinite(z).all():
            return None, np.inf
    res = float(np.max(np.abs(B.uniform_rhs(cell, lig, z, u))))
    return (z, res) if res <= 1e-10 else (None, np.inf)


def uniform_map(arm, ref, condition, starts=PART_A_STARTS):
    erk, u = CONDITIONS[condition]
    model, _ = B.M.make_model(B.parameters(), 'shared', B.N)
    cell, lig = make_cell(arm, ref, erk), model.ligand
    fmax = (lig['basal']+lig['vsf']+u)/lig['kdf']
    ub = np.r_[cell.upper_bounds, fmax]
    rng = np.random.default_rng([PART_A_SEED, list(ARMS).index(arm), list(CONDITIONS).index(condition)])
    found = []
    with np.errstate(all='ignore'):
        for _ in range(starts):
            z, res = projected_newton(cell, lig, rng.uniform(0, 1, 5)*ub, u, ub)
            if z is not None and not any(np.max(np.abs(z-f[0])) < 1e-6 for f in found):
                found.append((z, res))
    out = []
    for z, res in sorted(found, key=lambda t: t[0][1]):
        uni, diff = B.eig_pair(cell, lig, z)
        out.append({'state': z.tolist(), 'residual': res, 'uniform_max_real': uni, 'differing_max_real': diff,
                    'box': int(B.boxes([z[0]], [z[1]])[0])})
    return out


def part_a(ref, arms):
    return {a: {c: uniform_map(a, ref, c) for c in CONDITIONS} for a in arms}


# ---------------------------------------------------------------- assessment
def arm_scale(arm, ref):
    lig = B.M.make_model(B.parameters(), 'shared', B.N)[0].ligand
    return np.r_[np.tile(make_cell(arm, ref).upper_bounds, B.N), (lig['basal']+lig['vsf']+.016)/lig['kdf']]


def erased(summary):
    return bool(np.ptp(summary['G']) <= ERASE_TOL and np.ptp(summary['N']) <= ERASE_TOL)


def assess(results, out, ref):
    idx = {tuple(r['task']): r for r in results}
    path_err, label_dis = 0., 0
    for t in idx:
        if t[-1] != 'BDF' or t[:-1]+('Radau',) not in idx:
            continue
        o = t[:-1]+('Radau',)
        scale = arm_scale(t[0], ref)
        a = np.load(out/'cases'/('-'.join(map(str, t))+'.npz'))['state'][:, :4*B.N+1]
        b = np.load(out/'cases'/('-'.join(map(str, o))+'.npz'))['state'][:, :4*B.N+1]
        path_err = max(path_err, float(np.max(np.abs(a-b)/scale)))
        for k, v in idx[t]['readouts'].items():
            if isinstance(v, dict):
                label_dis += int(np.count_nonzero(np.not_equal(v['box'], idx[o]['readouts'][k]['box'])))
    frac = lambda c: (c[0]/c[1]) if c[1] else None
    metrics = {}
    for arm in B.VARIANTS:
        rel = {'G_high_kept': 0, 'G_high_start': 0, 'N_high_kept': 0, 'N_high_start': 0}
        masks = {}
        for p in B.PROFILES:
            s = idx[(arm, p, 'sham', 0, 'BDF')]['readouts']
            b0, br = np.array(s['start']['box']), np.array(s['relaxed']['box'])
            rel['G_high_start'] += int(np.sum(b0 == 1)); rel['N_high_start'] += int(np.sum(b0 == -1))
            rel['G_high_kept'] += int(np.sum((b0 == 1) & (br == 1))); rel['N_high_kept'] += int(np.sum((b0 == -1) & (br == -1)))
            masks[p] = (b0, (b0 == 1) & (br == 1), (b0 == -1) & (br == -1))
        m = {k: {} for k in ('c_GN', 'c_NG', 'c_NG_double', 'p_GN', 'p_NG', 'p_NG_double', 'R_GN', 'A')}
        erasure, recovery, both_boxes = {}, {}, {}
        for d in B.DURATIONS:
            cnt = {k: [0, 0] for k in ('cGN', 'cNG', 'cNG2', 'pGN', 'pNG', 'pNG2')}
            for p in B.PROFILES:
                b0, g_ok, n_ok = masks[p]
                for ch in B.CHALLENGES:
                    r = idx[(arm, p, ch, d, 'BDF')]['readouts']
                    ce, e = np.array(r['challenge_end']['box']), np.array(r['end']['box'])
                    key = f'{ch}-{d}'
                    erasure.setdefault(key, []).append(erased(r['end']))
                    recovery.setdefault(key, []).append(bool(np.array_equal(e, b0)))
                    both_boxes.setdefault(key, []).append(bool(np.any(e == 1) and np.any(e == -1)))
                    if ch == 'inhibit':
                        cnt['cGN'][0] += int(np.sum(g_ok & (ce == -1))); cnt['cGN'][1] += int(g_ok.sum())
                        cnt['pGN'][0] += int(np.sum(g_ok & (e == -1))); cnt['pGN'][1] += int(g_ok.sum())
                    else:
                        c, pp = ('cNG', 'pNG') if ch == 'excess' else ('cNG2', 'pNG2')
                        cnt[c][0] += int(np.sum(n_ok & (ce == 1))); cnt[c][1] += int(n_ok.sum())
                        cnt[pp][0] += int(np.sum(n_ok & (e == 1))); cnt[pp][1] += int(n_ok.sum())
            k = str(d)
            m['c_GN'][k], m['c_NG'][k], m['c_NG_double'][k] = frac(cnt['cGN']), frac(cnt['cNG']), frac(cnt['cNG2'])
            m['p_GN'][k], m['p_NG'][k], m['p_NG_double'][k] = frac(cnt['pGN']), frac(cnt['pNG']), frac(cnt['pNG2'])
            m['R_GN'][k] = (m['p_GN'][k]/m['c_GN'][k]) if m['c_GN'][k] else None
            m['A'][k] = (m['p_GN'][k]-m['p_NG'][k]) if m['p_GN'][k] is not None and m['p_NG'][k] is not None else None
        lng = f'inhibit-{max(B.DURATIONS)}'  # d = 100 in the study; shorter only in --smoke
        metrics[arm] = {'relaxation': rel, **m,
                        'erasure': {k: sum(v)/len(v) for k, v in erasure.items()},
                        'recovery': {k: sum(v)/len(v) for k, v in recovery.items()},
                        'both_boxes_at_end': {k: sum(v)/len(v) for k, v in both_boxes.items()},
                        'inhibit_longest_paths': [{'erased': erasure[lng][i], 'both_boxes': both_boxes[lng][i],
                                                   'recovered': recovery[lng][i]} for i in range(len(B.PROFILES))]}
    budget = max(r['budget_relative_max'] for r in results)
    slack = max(r['physical_box_slack'] for r in results)
    gates = {'all_paths': len(results) == len(B.part_b_tasks()), 'solver_path_error': path_err <= 1e-6,
             'endpoint_label_agreement': label_dis == 0, 'ligand_budget': budget <= 1e-9, 'physical_box': slack <= 1e-9}
    return {'gates': gates, 'max_normalized_solver_path_error': path_err, 'solver_label_disagreements': label_dis,
            'max_relative_ligand_budget_error': budget, 'max_physical_box_slack': slack, 'metrics': metrics}


def replication(out, ref, results):
    """Published arm vs receptor-split corrected published paths, max normalised state difference."""
    scale = arm_scale(PUBLISHED, ref)
    worst, compared = 0., 0
    for r in results:
        if r['task'][0] != PUBLISHED:
            continue
        old = REPLICATION/'cases'/('-'.join(map(str, ['published']+r['task'][1:]))+'.npz')
        a = np.load(out/'cases'/('-'.join(map(str, r['task']))+'.npz'))
        b = np.load(old)
        if a['times'].shape != b['times'].shape:
            return {'compared': compared, 'max_normalized_difference': None, 'note': f'clock mismatch for {old.name}'}
        worst = max(worst, float(np.max(np.abs(a['state'][:, :4*B.N+1]-b['state'][:, :4*B.N+1])/scale)))
        compared += 1
    return {'compared': compared, 'max_normalized_difference': worst}


def interpret(metrics):
    def maintains(x, q):
        r = x['relaxation']
        return bool(r['G_high_start'] and r['N_high_start'] and r['G_high_kept'] >= q*r['G_high_start']
                    and r['N_high_kept'] >= q*r['N_high_start'])
    rows = {}
    for arm, x in metrics.items():
        g, n = ARMS[arm]
        ds = [str(d) for d in B.DURATIONS]
        rows[arm] = {
            'maintains_90': maintains(x, .9),
            'maintenance_failure_below_half': not maintains(x, .5),
            'interp1_literature_direction': maintains(x, .9) and any(
                x['A'][d] is not None and x['A'][d] > 0 and x['R_GN'][d] is not None and x['R_GN'][d] >= .5 for d in ds),
            'interp2_persistence_without_asymmetry': maintains(x, .9) and any(
                x['R_GN'][d] is not None and x['R_GN'][d] >= .5 for d in ds) and all(
                x['p_NG'][d] is None or x['p_GN'][d] is None or x['p_NG'][d] >= x['p_GN'][d] for d in ds),
            'interp3_regulative_recovery': g < 1 and any(p['both_boxes'] and not p['erased'] and not p['recovered']
                                                        for p in x['inhibit_longest_paths']),
        }
    rows['interp4_no_arm_literature_direction'] = not any(r['interp1_literature_direction'] for r in rows.values())
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2, choices=(1, 2))
    ap.add_argument('--smoke', action='store_true', help='code-path check only: two arms, 10-unit clocks, not a study run')
    args = ap.parse_args()
    install()
    arms = list(ARMS)
    if args.smoke:
        B.RELAX, B.FOLLOW, B.DURATIONS = 10., 10., (5,)
        B.SHAM_END = B.RELAX+max(B.DURATIONS)+B.FOLLOW
        arms = [PUBLISHED, 'g0.7_n3']
        B.VARIANTS = {a: None for a in arms}
    elif not PROTOCOL.exists():
        raise SystemExit('register docs/self_activation_plasticity_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    ref, ref_res, _ = B.reference_state()
    write_json(out/'registration.json', {
        'protocol': json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None, 'smoke': args.smoke,
        'arms': {a: {'g': ARMS[a][0], 'n': ARMS[a][1], 'Kag2': arm_parameters(a)['Kag2'], 'vsn2': arm_parameters(a)['vsn2']}
                 for a in arms},
        'reference_unused_with_both_feedbacks': ref.tolist(),
        'runtime': {'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
                    'platform': platform.platform(), 'nice': os.nice(0),
                    'threads': {k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')}}})
    a = part_a(ref, arms)
    write_json(out/'part_a.json', a)
    results, failures = [], []
    tasks = B.part_b_tasks()
    with ProcessPoolExecutor(args.workers, initializer=B._init, initargs=(str(out), ref.tolist())) as ex:
        pend = {ex.submit(B.run_b, t): t for t in tasks}
        for f in as_completed(pend):
            t = pend[f]
            try:
                row = f.result()
                results.append(row)
                write_json(out/'cases'/('-'.join(map(str, row['task']))+'.json'), row)
            except Exception as exc:
                failures.append({'task': list(map(str, t)), 'error': repr(exc)})
            write_json(out/'progress.json', {'finished': len(results), 'failed': len(failures),
                                             'total': len(tasks), 'failures': failures})
    results.sort(key=lambda r: list(map(str, r['task'])))
    write_json(out/'cases.json', results)
    report = assess(results, out, ref) if len(results) == len(tasks) else {'gates': {'all_paths': False}}
    rep = replication(out, ref, results) if not args.smoke else {'compared': 0, 'max_normalized_difference': None,
                                                                 'note': 'skipped in smoke (clocks differ)'}
    report['replication'] = rep
    report['gates']['published_replication'] = (rep['max_normalized_difference'] is not None and rep['compared'] == 80
                                                and rep['max_normalized_difference'] <= 1e-8) if not args.smoke else True
    pa_res = max([e['residual'] for arm in a.values() for c in arm.values() for e in c] or [0.])
    report['part_a_gates'] = {'equilibrium_residual': pa_res <= 1e-10}
    if 'metrics' in report:
        report['interpretation'] = interpret(report['metrics'])
    report['failures'] = failures
    report['qualified'] = bool(all(report['gates'].values()) and all(report['part_a_gates'].values()) and not failures)
    write_json(out/'result.json', report)
    print('B', len(results), 'failed', len(failures), 'qualified', report['qualified'])


if __name__ == '__main__':
    main()
