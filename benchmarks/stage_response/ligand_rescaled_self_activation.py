"""Ligand-rescaled strong NANOG self-activation (ligand-rescaled-self-activation-v1).

Control for self-activation-plasticity-v1. Three arms use NANOG self-activation vsn2 x 3 with the
ligand reading NANOG relative to its range, Kaf' = Kaf * Nmax(arm)/Nmax(published), for
g in {0.7, 0.8, 1.0}; a fourth arm (g1_n3, unscaled) replicates the v1 arm. Part B reuses
receptor_split_plasticity.run_b unchanged with the arm's cell law and ligand law swapped in, and
self_activation_plasticity.assess/interpret for readouts. Arms qualify separately.

Uncalibrated model units. Refuses to run until
docs/ligand_rescaled_self_activation_protocol.json exists.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import scipy

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from embryo.reporting import write_json

PROTOCOL = B.ROOT/'docs/ligand_rescaled_self_activation_protocol.json'
V1 = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/self-activation-plasticity-v1')
PUBLISHED_POOL = S.REPLICATION  # receptor-split corrected: published sham paths give the reference pool
ARMS = {'g0.7_n3_L': (.7, 3., True), 'g0.8_n3_L': (.8, 3., True), 'g1_n3_L': (1., 3., True), 'g1_n3': (1., 3., False)}
RESCALED = [a for a, v in ARMS.items() if v[2]]
REPLICATE = 'g1_n3'
POOL_RATIO_MAX = 2.


def arm_parameters(arm):
    g, n, _ = ARMS[arm]
    p = dict(B.parameters()['parameters'])
    p['Kag2'] = .55/g
    p['vsn2'] = 1.0*n
    return p


def make_cell(arm, ref, erk_scale=1.):
    return B.ReceptorVariantCircuit(arm_parameters(arm), 1., (ref[0], ref[1]), True, True, erk_scale=erk_scale)


def nmax(p):
    return (p['vsn1']+p['vsn2'])/p['kdn']


def kaf_scale(arm):
    return nmax(arm_parameters(arm))/nmax(B.parameters()['parameters']) if ARMS[arm][2] else 1.


def arm_ligand(arm, base):
    lig = dict(base)  # never mutate the model's reference dict
    lig['Kaf'] = base['Kaf']*kaf_scale(arm)
    return lig


def shared_model(variant, ref, erk_scale=1.):
    model, _ = B.M.make_model(B.parameters(), 'shared', B.N)
    model.ligand = arm_ligand(variant, model.ligand)
    model.cell = make_cell(variant, ref, erk_scale)
    return model


def install():
    """Route base Part B and the v1 readout helpers through these arms (inherited by forked workers)."""
    B.make_cell = make_cell
    B.shared_model = shared_model
    B.VARIANTS = {a: None for a in ARMS}
    S.make_cell = make_cell
    S.ARMS = {a: v[:2] for a, v in ARMS.items()}


# ---------------------------------------------------------------- Part A
def uniform_map(arm, ref, condition, starts=S.PART_A_STARTS):
    erk, u = S.CONDITIONS[condition]
    lig = arm_ligand(arm, B.M.make_model(B.parameters(), 'shared', B.N)[0].ligand)
    cell = make_cell(arm, ref, erk)
    ub = np.r_[cell.upper_bounds, (lig['basal']+lig['vsf']+u)/lig['kdf']]
    rng = np.random.default_rng([S.PART_A_SEED, list(ARMS).index(arm), list(S.CONDITIONS).index(condition)])
    found = []
    with np.errstate(all='ignore'):
        for _ in range(starts):
            z, res = S.projected_newton(cell, lig, rng.uniform(0, 1, 5)*ub, u, ub)
            if z is not None and not any(np.max(np.abs(z-f[0])) < 1e-6 for f in found):
                found.append((z, res))
    out = []
    for z, res in sorted(found, key=lambda t: t[0][1]):
        uni, diff = B.eig_pair(cell, lig, z)
        out.append({'state': z.tolist(), 'residual': res, 'uniform_max_real': uni, 'differing_max_real': diff,
                    'box': int(B.boxes([z[0]], [z[1]])[0])})
    return out


def part_a(ref, arms):
    return {a: {'Kaf': arm_ligand(a, B.M.make_model(B.parameters(), 'shared', B.N)[0].ligand)['Kaf'],
                **{c: uniform_map(a, ref, c) for c in S.CONDITIONS}} for a in arms}


# ---------------------------------------------------------------- assessment
def arm_gates(results, out, ref):
    idx = {tuple(r['task']): r for r in results}
    g = defaultdict(lambda: {'paths': 0, 'path_error': 0., 'labels': 0, 'budget': 0., 'slack': 0., 'first_divergence': None})
    for t, r in idx.items():
        a = g[t[0]]
        a['paths'] += 1
        a['budget'] = max(a['budget'], r['budget_relative_max'])
        a['slack'] = max(a['slack'], r['physical_box_slack'])
        if t[-1] != 'BDF' or t[:-1]+('Radau',) not in idx:
            continue
        o = t[:-1]+('Radau',)
        x = np.load(out/'cases'/('-'.join(map(str, t))+'.npz'))
        y = np.load(out/'cases'/('-'.join(map(str, o))+'.npz'))
        d = np.max(np.abs(x['state'][:, :4*B.N+1]-y['state'][:, :4*B.N+1])/S.arm_scale(t[0], ref), axis=1)
        if d.max() > a['path_error']:
            a['path_error'] = float(d.max())
        if np.any(d > 1e-6):
            first = [list(t[1:4]), float(x['times'][int(np.argmax(d > 1e-6))])]
            if a['first_divergence'] is None or first[1] < a['first_divergence'][1]:
                a['first_divergence'] = first
        for k, v in r['readouts'].items():
            if isinstance(v, dict):
                a['labels'] += int(np.count_nonzero(np.not_equal(v['box'], idx[o]['readouts'][k]['box'])))
    expected = len(B.part_b_tasks())//len(B.VARIANTS)  # 80 in the study
    out_g = {}
    for arm, a in g.items():
        a['qualified'] = bool(a['paths'] == expected and a['path_error'] <= 1e-6 and a['labels'] == 0
                              and a['budget'] <= 1e-9 and a['slack'] <= 1e-9)
        out_g[arm] = a
    return out_g


def replication(out, ref, results):
    scale = S.arm_scale(REPLICATE, ref)
    worst, compared = 0., 0
    for r in results:
        if r['task'][0] != REPLICATE:
            continue
        name = '-'.join(map(str, r['task']))+'.npz'
        a, b = np.load(out/'cases'/name), np.load(V1/'cases'/name)
        if a['times'].shape != b['times'].shape:
            return {'compared': compared, 'max_normalized_difference': None, 'note': f'clock mismatch {name}'}
        worst = max(worst, float(np.max(np.abs(a['state'][:, :4*B.N+1]-b['state'][:, :4*B.N+1])/scale)))
        compared += 1
    return {'compared': compared, 'max_normalized_difference': worst}


def pools(results):
    """Mean pool at relaxation end (BDF sham, four starts) per arm, and the published reference."""
    pub = [r['readouts']['relaxed']['F'] for r in json.loads((PUBLISHED_POOL/'cases.json').read_text())
           if r['task'][0] == 'published' and r['task'][2] == 'sham' and r['task'][4] == 'BDF']
    rows = {'published_reference': float(np.mean(pub))}
    for arm in ARMS:
        f = [r['readouts']['relaxed']['F'] for r in results
             if r['task'][0] == arm and r['task'][2] == 'sham' and r['task'][4] == 'BDF']
        rows[arm] = float(np.mean(f)) if f else None
    return rows


def interpret(metrics, gates, pool):
    flags = S.interpret(metrics)
    ds = [str(d) for d in B.DURATIONS]
    rescaled = [a for a in metrics if ARMS[a][2]]  # all three in the study; fewer only in --smoke
    q = [a for a in rescaled if gates.get(a, {}).get('qualified')]
    ratio = {a: (pool[a]/pool['published_reference']) if pool.get(a) is not None else None for a in rescaled}
    i1 = [a for a in q if flags[a]['interp1_literature_direction'] and ratio[a] is not None and ratio[a] <= POOL_RATIO_MAX]
    return {
        'qualified_rescaled_arms': q,
        'pool_ratio_to_published': ratio,
        'per_arm_flags': {a: flags[a] for a in metrics},
        'interp1_self_activation_not_ligand': i1,
        'interp2_maintenance_needed_ligand': bool(q) and len(q) == len(rescaled) and all(
            flags[a]['maintenance_failure_below_half'] for a in q),
        'interp3_direction_needed_ligand': [a for a in q if flags[a]['maintains_90'] and not any(
            metrics[a]['A'][d] is not None and metrics[a]['A'][d] > 0 and metrics[a]['R_GN'][d] is not None
            and metrics[a]['R_GN'][d] >= .5 for d in ds)],
        'interp4_p_GN_5_in_interp1_arms': {a: metrics[a]['p_GN'].get('5') for a in i1},
    }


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
        arms = ['g1_n3_L', REPLICATE]
        B.VARIANTS = {a: None for a in arms}
    elif not PROTOCOL.exists():
        raise SystemExit('register docs/ligand_rescaled_self_activation_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    ref, _, _ = B.reference_state()
    write_json(out/'registration.json', {
        'protocol': json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None, 'smoke': args.smoke,
        'arms': {a: {'g': ARMS[a][0], 'n': ARMS[a][1], 'rescaled': ARMS[a][2], 'Kag2': arm_parameters(a)['Kag2'],
                     'vsn2': arm_parameters(a)['vsn2'], 'Kaf_scale': kaf_scale(a)} for a in arms},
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
    report = {'failures': failures}
    complete = len(results) == len(tasks)
    if complete:
        report.update(S.assess(results, out, ref))
        report['legacy_study_wide_gates_for_reference'] = report.pop('gates')
    gates = arm_gates(results, out, ref) if complete else {}
    report['arm_gates'] = gates
    rep = replication(out, ref, results) if not args.smoke else {'compared': 0, 'max_normalized_difference': None,
                                                                 'note': 'skipped in smoke (clocks differ)'}
    report['replication'] = rep
    pa_res = max([e['residual'] for arm in a.values() for c, v in arm.items() if c != 'Kaf' for e in v] or [0.])
    pool = pools(results) if complete else {}
    report['pool_at_relaxation_end'] = pool
    if complete:
        report['interpretation'] = interpret(report['metrics'], gates, pool)
    report['study_gates'] = {
        'all_paths': complete, 'no_failures': not failures,
        'replication': True if args.smoke else (rep['max_normalized_difference'] is not None and rep['compared'] == 80
                                                and rep['max_normalized_difference'] <= 1e-8),
        'every_rescaled_arm_qualified': all(gates.get(x, {}).get('qualified') for x in arms if ARMS[x][2]),
        'part_a_residual': pa_res <= 1e-10}
    report['qualified'] = bool(all(report['study_gates'].values()))
    write_json(out/'result.json', report)
    print('B', len(results), 'failed', len(failures), 'qualified', report['qualified'])


if __name__ == '__main__':
    main()
