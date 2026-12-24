"""Prespecified withdrawal/perturbation follow-up to the window-hold assay.

All observations are in model units. No cell type or threshold enters the RHS.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import solve_ivp

from embryo import identity_mode_ramp as M
from embryo.reporting import write_json

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT / 'docs/identity_window_withdrawal_protocol.json'
PARENT = ROOT / 'docs/fresh_identity_protocol.json'
PRIOR = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-window-hold-v1/cases')
PARENT_AUDIT = ROOT/'archive/study-reviews/2026-11-20-identity-window-hold/recount.json'
PINNED = [PROTOCOL, PARENT, Path(__file__).resolve(), ROOT/'embryo/identity_mode_ramp.py',
          ROOT/'embryo/network_formation.py', ROOT/'embryo/spatial_ligand.py',
          ROOT/'embryo/tristable.py', ROOT/'embryo/reporting.py', ROOT/'embryo/__init__.py',
          ROOT/'embryo/model.py', ROOT/'embryo/signaling.py', ROOT/'embryo/transport.py',
          ROOT/'embryo/polarity.py', ROOT/'tests/test_identity_window_withdrawal.py', PARENT_AUDIT,
          ROOT/'benchmarks/stage_response/run_identity_window_withdrawal.sh']
N = 16
SOURCE = .00516
END = 1200.
RAMP = 100.
TIMES = np.arange(0., END + 1, 5.)
PROFILES = ('alternating_plus', 'alternating_minus', 'long_plus', 'long_minus')
METHODS = ('BDF', 'Radau')
CONDITIONS = ('hold', 'abrupt', 'ramp')
PERTURBATIONS = ('sham', 'Gup_Ndown', 'Gdown_Nup')


def source(t, condition):
    if condition == 'hold':
        return SOURCE
    if condition == 'abrupt':
        return 0.
    if condition == 'ramp':
        return SOURCE * max(0., 1. - float(t)/RAMP)
    raise ValueError('invalid condition')


def source_integral(t, condition):
    t = np.asarray(t, dtype=float)
    if condition == 'hold':
        return SOURCE * t
    if condition == 'abrupt':
        return np.zeros_like(t)
    if condition == 'ramp':
        u = np.minimum(t, RAMP)
        return SOURCE * (u - u*u/(2.*RAMP))
    raise ValueError('invalid condition')


def boxes(G, Nn):
    G, Nn = np.asarray(G), np.asarray(Nn)
    return np.where((G >= 1.8) & (Nn <= .2), 1,
                    np.where((G >= 1.4) & (Nn >= .6), 2, 0))


def original_types(G, Nn):
    difference = np.asarray(G) - np.asarray(Nn)
    return np.where(difference > .5, 1, np.where(difference < -.5, -1, 0))


def apply_perturbation(y, name):
    y = np.asarray(y, dtype=float).copy()
    cells = y[:4*N].reshape(N, 4)
    if name == 'Gup_Ndown':
        cells[:, 0] *= 1.01
        cells[:, 1] *= .99
    elif name == 'Gdown_Nup':
        cells[:, 0] *= .99
        cells[:, 1] *= 1.01
    elif name != 'sham':
        raise ValueError('invalid perturbation')
    # Reset only integrated production/loss counters, never the physical pool.
    y[-2:] = 0.
    return y


def parent_path(profile, method):
    return PRIOR / f'shared-0.00516-{profile}-{method}.npz'


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def audit_parent():
    audit = json.loads(PARENT_AUDIT.read_text())
    rows = audit['cases']
    if not audit['all_pins_match'] or len(rows) != 72 or len({tuple(r['task']) for r in rows}) != 72:
        raise ValueError('independent parent audit incomplete or pins differ')
    if not all(r['success_recorded'] and r['finite'] and r['summary_counts_match'] and
               r['budget_max_normalized'] <= 1e-9 and r['cell_min'] >= -1e-9 and
               r['cell_box_excess'] <= 1e-9 and r['ligand_min'] >= -1e-9 for r in rows):
        raise ValueError('independent parent audit failed a recorded numerical check')
    for path, info in audit['hashes'].items():
        if info['expected'] != info['actual'] or digest(ROOT/path) != info['actual']:
            raise ValueError(f'parent audit pin no longer matches {path}')
    indexed = {tuple(r['task']): r for r in rows}
    for profile in PROFILES:
        for method in METHODS:
            row = indexed.get(('shared', .00516, profile, method))
            if row is None or digest(parent_path(profile, method)) != row['sha256']:
                raise ValueError(f'parent data changed since independent audit: {profile}, {method}')


def bounds(model, initial_signal):
    p = model.ligand
    nmax = model.cell.upper_bounds[1]
    prodmax = p['basal'] + p['vsf'] * nmax**p['z'] / (p['Kaf']**p['z'] + nmax**p['z'])
    signal_max = max(float(initial_signal), (prodmax + SOURCE)/p['kdf'])
    return np.r_[np.tile(model.cell.upper_bounds, N), signal_max]


def initial(path, perturbation):
    with np.load(path, allow_pickle=False) as data:
        if data['times'][-1] != 3000.:
            raise ValueError(f'incomplete parent {path}')
        y = np.asarray(data['state'][-1], dtype=float)
    if y.shape != (4*N + 3,) or not np.isfinite(y).all():
        raise ValueError(f'invalid parent state {path}')
    return apply_perturbation(y, perturbation)


def mean_window(Y, t):
    if t == 0:
        return Y[0]
    i = int(t/5)
    return (Y[i-2] + 2*Y[i-1] + Y[i])/4.


def _init(out):
    global OUT
    OUT = Path(out)


def run(task):
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    profile, condition, perturbation, method = task
    model, _ = M.make_model(json.loads(PARENT.read_text()), 'shared', N)
    parent_state = initial(parent_path(profile, method), 'sham')
    parent_box = boxes(parent_state[:4*N:4], parent_state[1:4*N:4]).tolist()
    y0 = apply_perturbation(parent_state, perturbation)
    scale = bounds(model, y0[4*N])
    def rhs(t, y):
        out = model.augmented_rhs(t, y)
        out[4*N] += source(t, condition)
        return out
    started = time.monotonic()
    # Split at the source kink: solver error control must not span it unseen.
    chunks, ys = [], y0
    for lo, hi in ((0., RAMP), (RAMP, END)):
        ts = TIMES[(TIMES >= lo) & (TIMES <= hi)]
        sol = solve_ivp(rhs, (lo, hi), ys, t_eval=ts, method=method,
                        jac=model.augmented_jacobian, rtol=1e-10, atol=1e-12, max_step=1.)
        if not sol.success or sol.t.size != ts.size:
            raise RuntimeError(f'{task} integration failed: {sol.message}')
        chunks.append(sol.y.T if lo == 0 else sol.y[:, 1:].T)
        ys = sol.y[:, -1]
    Y = np.concatenate(chunks)
    phys = Y[:, :4*N+1]
    slack = max(0., float(np.max(-phys/scale)), float(np.max(phys/scale-1.)))
    balance = N*(Y[:, 4*N]-y0[4*N]) - (Y[:, -2]-Y[:, -1]) - N*source_integral(TIMES, condition)
    budget = float(np.max(np.abs(balance)) / max(1., N*abs(y0[4*N])))
    w = {str(t): mean_window(Y, t) for t in (0, 600, 1200)}
    summary = {}
    for t, window in w.items():
        G, Nn = window[:4*N:4], window[1:4*N:4]
        summary[t] = {'G': G.tolist(), 'N': Nn.tolist(), 'F': float(window[4*N]),
                      'box': boxes(G, Nn).tolist(), 'old_rule': original_types(G, Nn).tolist(),
                      'normalized_G_range': float(np.ptp(G)/model.cell.upper_bounds[0]),
                      'normalized_N_range': float(np.ptp(Nn)/model.cell.upper_bounds[1])}
        original = np.asarray(parent_box)
        current = boxes(G, Nn)
        summary[t]['retained_original_G_high'] = int(np.sum((original == 1) & (current == 1)))
        summary[t]['retained_original_coexpressing'] = int(np.sum((original == 2) & (current == 2)))
        summary[t]['original_G_high_count'] = int(np.sum(original == 1))
        summary[t]['original_coexpressing_count'] = int(np.sum(original == 2))
    key = '-'.join(task)
    path = OUT/'cases'/f'{key}.npz'
    np.savez_compressed(path, times=TIMES, state=Y)
    return {'task': list(task), 'initial_box': parent_box, 'readouts': summary,
            'budget_relative_max': budget, 'physical_box_slack': slack,
            'seconds': time.monotonic()-started, 'saved_array_sha256': digest(path)}


def assess(results, out):
    indexed = {tuple(x['task']): x for x in results}
    parent = json.loads(PARENT.read_text())
    model, _ = M.make_model(parent, 'shared', N)
    # The same conservative source-adjusted scale applies to all paired paths.
    scales = bounds(model, parent['common_signal'])
    path_error = 0.
    label_disagreements = 0
    mismatch = []
    responses, paired_hold_comparisons = [], []
    for p in PROFILES:
        for c in CONDITIONS:
            for pert in PERTURBATIONS:
                first = indexed[(p, c, pert, 'BDF')]
                other = indexed[(p, c, pert, 'Radau')]
                with np.load(out/'cases'/f'{p}-{c}-{pert}-BDF.npz') as f:
                    x = f['state'][:, :4*N+1]
                with np.load(out/'cases'/f'{p}-{c}-{pert}-Radau.npz') as f:
                    y = f['state'][:, :4*N+1]
                err = float(np.max(abs(x-y)/scales))
                path_error = max(path_error, err)
                for t in ('600', '1200'):
                    unequal = np.not_equal(first['readouts'][t]['box'], other['readouts'][t]['box'])
                    label_disagreements += int(np.count_nonzero(unequal))
                mismatch.append({'profile': p, 'condition': c, 'perturbation': pert, 'path_error': err})
            for method in METHODS:
                held = indexed[(p, 'hold', 'sham', method)]
                for pert in PERTURBATIONS:
                    case = indexed[(p, c, pert, method)]
                    for t in ('600', '1200'):
                        obs, control = case['readouts'][t], held['readouts'][t]
                        state = np.c_[obs['G'], obs['N']] / model.cell.upper_bounds[:2]
                        reference = np.c_[control['G'], control['N']] / model.cell.upper_bounds[:2]
                        paired_hold_comparisons.append({
                            'profile': p, 'condition': c, 'perturbation': pert, 'solver': method, 'time': int(t),
                            'original_G_high_count': obs['original_G_high_count'],
                            'original_coexpressing_count': obs['original_coexpressing_count'],
                            'retained_G_high': obs['retained_original_G_high'],
                            'retained_coexpressing': obs['retained_original_coexpressing'],
                            'held_sham_retained_G_high': control['retained_original_G_high'],
                            'held_sham_retained_coexpressing': control['retained_original_coexpressing'],
                            'normalized_GN_rms_difference_to_held_sham': float(np.sqrt(np.mean((state-reference)**2))),
                            'ligand_difference_to_held_sham': obs['F'] - control['F']})
                baseline = indexed[(p, c, 'sham', method)]['readouts']['1200']
                base = np.c_[baseline['G'], baseline['N']] / model.cell.upper_bounds[:2]
                base -= np.mean(base, axis=0)
                for pert in PERTURBATIONS[1:]:
                    other = indexed[(p, c, pert, method)]['readouts']['1200']
                    q = np.c_[other['G'], other['N']] / model.cell.upper_bounds[:2]
                    q -= np.mean(q, axis=0)
                    responses.append({'profile': p, 'condition': c, 'solver': method, 'perturbation': pert,
                                      'centered_GN_rms_vs_sham': float(np.sqrt(np.mean((q-base)**2)))})
    budget = max(r['budget_relative_max'] for r in results)
    slack = max(r['physical_box_slack'] for r in results)
    gates = {'all_72': len(results) == 72, 'solver_path_error': path_error <= 1e-6,
             'ligand_budget': budget <= 1e-9, 'physical_box': slack <= 1e-9,
             'endpoint_label_agreement': label_disagreements == 0}
    return {'gates': gates, 'qualified': all(gates.values()), 'max_normalized_solver_path_error': path_error,
            'max_relative_ligand_budget_error': budget, 'max_physical_box_slack': slack,
            'solver_label_disagreements': label_disagreements, 'solver_pair_differences': mismatch,
            'perturbation_responses': responses, 'paired_hold_comparisons': paired_hold_comparisons}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2, choices=(1, 2))
    args = ap.parse_args()
    audit_parent()
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    paths = PINNED + [parent_path(p, m) for p in PROFILES for m in METHODS]
    pre = {str(path): digest(path) for path in paths}
    write_json(out/'registration.json', {'protocol': json.loads(PROTOCOL.read_text()), 'sha256': pre,
                                        'workers': args.workers, 'parent_case_path': str(PRIOR),
                                        'runtime': {'python': sys.version, 'numpy': np.__version__,
                                                    'scipy': scipy.__version__, 'platform': platform.platform(),
                                                    'thread_environment': {k: os.environ.get(k) for k in
                                                        ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS',
                                                         'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS')}}})
    tasks = [(p, c, q, m) for p in PROFILES for c in CONDITIONS for q in PERTURBATIONS for m in METHODS]
    results, failures = [], []
    with ProcessPoolExecutor(args.workers, initializer=_init, initargs=(str(out),)) as executor:
        pending = {executor.submit(run, task): task for task in tasks}
        for f in as_completed(pending):
            try:
                row = f.result()
                results.append(row)
                write_json(out/'cases'/('-'.join(row['task'])+'.json'), row)
            except Exception as exc:
                failures.append({'task': pending[f], 'error': repr(exc)})
            write_json(out/'progress.json', {'finished': len(results), 'failed': len(failures),
                                             'failures': failures, 'total': len(tasks)})
    results.sort(key=lambda x: x['task'])
    write_json(out/'cases.json', results)
    post = {str(path): digest(path) for path in paths}
    write_json(out/'provenance.json', {'before': pre, 'after': post, 'unchanged': pre == post})
    report = assess(results, out) if len(results) == 72 else {'qualified': False, 'gates': {'all_72': False}}
    report['failures'] = failures
    report['gates']['provenance_unchanged'] = pre == post
    report['qualified'] = bool(report['qualified'] and pre == post)
    write_json(out/'result.json', report)
    print('completed', len(results), 'failed', len(failures), 'qualified', report['qualified'])


if __name__ == '__main__':
    main()
