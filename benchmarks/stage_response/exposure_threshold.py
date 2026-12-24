"""Minimum inhibition exposure under strong NANOG self-activation (exposure-threshold-v1).

One arm, g1_n3_L from ligand-rescaled-self-activation-v1 (Kag2 = 0.55, vsn2 = 3, Kaf = 10.388).
Complete ERK inhibition for d in {0.25, 0.5, 1, 1.5, 2, 3, 4, 5}; partial inhibition (ERK activation
x s, s in {0.5, 0.25}) for d in {5, 20, 100}; per-start bisection of the complete-inhibition
threshold to width <= 0.01. Same starting states, boxes, relaxation (600) and follow-up (600) as the
earlier studies.

The base runner samples segments at arange(t0, t1 + 1e-9, 5), which never reaches t1 for a segment
shorter than 5 units, so the next segment would restart from the state at t0. Here every segment's
end is sampled; for segments whose length is a multiple of 5 the sample list is unchanged.

Uncalibrated model units. Refuses to run until docs/exposure_threshold_protocol.json exists.
"""
from __future__ import annotations

import argparse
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

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import self_activation_plasticity as S
from benchmarks.stage_response import ligand_rescaled_self_activation as L
from embryo.reporting import write_json

PROTOCOL = B.ROOT/'docs/exposure_threshold_protocol.json'
REPLICATION = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'
                   'ligand-rescaled-self-activation-v1')
ARM = 'g1_n3_L'
COMPLETE = (.25, .5, 1, 1.5, 2, 3, 4, 5)
PARTIAL = {'inhibit_s0.5': .5, 'inhibit_s0.25': .25}
PARTIAL_DURATIONS = (5, 20, 100)
ERK = {'inhibit': 0., **PARTIAL}
RELAX, FOLLOW, SHAM_END = 600., 600., 1300.  # sham length matches the earlier studies for replication
BISECT_WIDTH, BISECT_STEPS = .01, 8
EIGHT_EIGHT = ('alternating_plus', 'alternating_minus')
FIVE_ELEVEN = ('long_plus', 'long_minus')


def integrate(model, y0, t0, t1, method, source=0.):
    """As B.integrate, but the segment end is always a sample."""
    ts = np.r_[np.arange(t0, t1-1e-9, B.STEP), t1]
    def rhs(t, y):
        out = model.augmented_rhs(t, y)
        out[4*B.N] += source
        return out
    sol = solve_ivp(rhs, (t0, t1), y0, t_eval=ts, method=method, jac=model.augmented_jacobian, **B.KW)
    if not sol.success or sol.t.size != ts.size:
        raise RuntimeError(f'integration failed: {sol.message}')
    return sol.t, sol.y.T


def install():
    L.install()
    B.integrate = integrate
    B.VARIANTS = {ARM: None}


def grid_tasks():
    tasks = []
    for p in B.PROFILES:
        for m in B.METHODS:
            tasks.append((ARM, p, 'sham', 0, m))
            tasks += [(ARM, p, 'inhibit', d, m) for d in COMPLETE]
            tasks += [(ARM, p, c, d, m) for c in PARTIAL for d in PARTIAL_DURATIONS]
    return tasks


def run_task(task):
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    arm, profile, challenge, d, method = task
    ref = np.asarray(B.REF)
    started = time.monotonic()
    y0 = B.parent_state(profile, method)
    base = B.shared_model(arm, ref)
    segs = [(0., RELAX, base)]
    if challenge == 'sham':
        segs.append((RELAX, SHAM_END, base))
    else:
        mid = RELAX+d
        segs += [(RELAX, mid, B.shared_model(arm, ref, ERK[challenge])), (mid, mid+FOLLOW, base)]
    times, states, ys = [], [], y0
    for k, (a, b, model) in enumerate(segs):
        t, Y = integrate(model, ys, a, b, method)
        times.append(t if k == 0 else t[1:])
        states.append(Y if k == 0 else Y[1:])
        ys = Y[-1]
    T, Y = np.concatenate(times), np.concatenate(states)
    scale = B.bounds(base, y0[4*B.N], 0.)
    phys = Y[:, :4*B.N+1]
    slack = max(0., float(np.max(-phys/scale)), float(np.max(phys/scale-1.)))
    balance = B.N*(Y[:, 4*B.N]-y0[4*B.N])-(Y[:, -2]-Y[:, -1])
    budget = float(np.max(np.abs(balance))/max(1., B.N*abs(y0[4*B.N])))
    at = lambda t: Y[int(np.argmin(np.abs(T-t)))]
    read = {'start': B.cell_summary(y0), 'relaxed': B.cell_summary(at(RELAX))}
    if challenge != 'sham':
        read['challenge_end'] = B.cell_summary(at(RELAX+d))
        read['end'] = B.cell_summary(at(RELAX+d+FOLLOW))
        tail = Y[T >= RELAX+d+FOLLOW-100-1e-9]
        last = B.boxes(tail[-1][:4*B.N:4], tail[-1][1:4*B.N:4])
        read['tail_box_constant'] = bool(all(np.array_equal(B.boxes(r[:4*B.N:4], r[1:4*B.N:4]), last) for r in tail))
        read['challenge_end_time_sampled'] = bool(np.min(np.abs(T-(RELAX+d))) < 1e-9)
    key = '-'.join(map(str, task))
    path = Path(B.OUT)/'cases'/f'{key}.npz'
    np.savez_compressed(path, times=T, state=Y)
    return {'task': list(task), 'readouts': read, 'budget_relative_max': budget, 'physical_box_slack': slack,
            'seconds': time.monotonic()-started, 'saved_array_sha256': B.digest(path)}


# ---------------------------------------------------------------- assessment helpers
def g_masks(idx):
    out = {}
    for p in B.PROFILES:
        s = idx[(ARM, p, 'sham', 0, 'BDF')]['readouts']
        out[p] = (np.array(s['start']['box']) == 1) & (np.array(s['relaxed']['box']) == 1)
    return out


def start_fractions(row, mask):
    """(c, p): fractions of start-and-relaxed G-high cells in the N-high box at challenge end / follow-up end."""
    if not mask.any():
        return None, None
    ce, e = np.array(row['readouts']['challenge_end']['box']), np.array(row['readouts']['end']['box'])
    return float(np.mean(ce[mask] == -1)), float(np.mean(e[mask] == -1))


def bracket(p_by_d):
    """lo = largest d with p = 0 below the smallest d with p = 1 (hi); None where absent."""
    ds = sorted(p_by_d)
    ones = [d for d in ds if p_by_d[d] == 1]
    hi = ones[0] if ones else None
    zeros = [d for d in ds if p_by_d[d] == 0 and (hi is None or d < hi)]
    lo = zeros[-1] if zeros else None
    monotone = all(p_by_d[a] <= p_by_d[b] for a, b in zip(ds, ds[1:]))
    return {'lo': lo, 'hi': hi, 'monotone': monotone}


def complete_p(idx, masks, profile, method='BDF'):
    return {t[3]: start_fractions(r, masks[profile])[1] for t, r in idx.items()
            if t[1] == profile and t[2] == 'inhibit' and t[4] == method}


def assess(results, out, ref):
    idx = {tuple(r['task']): r for r in results}
    scale = S.arm_scale(ARM, ref)
    path_err, labels, pairs = 0., 0, 0
    for t, r in idx.items():
        o = t[:-1]+('Radau',)
        if t[-1] != 'BDF' or o not in idx:
            continue
        pairs += 1
        a = np.load(out/'cases'/('-'.join(map(str, t))+'.npz'))['state'][:, :4*B.N+1]
        b = np.load(out/'cases'/('-'.join(map(str, o))+'.npz'))['state'][:, :4*B.N+1]
        path_err = max(path_err, float(np.max(np.abs(a-b)/scale)))
        for k, v in r['readouts'].items():
            if isinstance(v, dict):
                labels += int(np.count_nonzero(np.not_equal(v['box'], idx[o]['readouts'][k]['box'])))
    masks = g_masks(idx)
    per_start = {}
    for t, r in idx.items():
        if t[2] == 'sham' or t[4] != 'BDF':
            continue
        c, p = start_fractions(r, masks[t[1]])
        per_start.setdefault(f'{t[2]}-{t[3]}', {})[t[1]] = {'c': c, 'p': p, 'tail_box_constant': r['readouts']['tail_box_constant']}
    pooled = {}
    for key, rows in per_start.items():
        ch, d = key.rsplit('-', 1)
        n = sum(int(masks[p].sum()) for p in rows)
        pooled[key] = {'c': sum(rows[p]['c']*masks[p].sum() for p in rows)/n if n else None,
                       'p': sum(rows[p]['p']*masks[p].sum() for p in rows)/n if n else None}
    brackets = {p: bracket(complete_p(idx, masks, p)) for p in B.PROFILES}
    grid_brackets = {p: bracket({d: v for d, v in complete_p(idx, masks, p).items() if d in COMPLETE}) for p in B.PROFILES}
    gates = {'solver_path_error': path_err <= 1e-6, 'endpoint_label_agreement': labels == 0,
             'ligand_budget': max(r['budget_relative_max'] for r in results) <= 1e-9,
             'physical_box': max(r['physical_box_slack'] for r in results) <= 1e-9,
             'challenge_end_sampled': all(r['readouts'].get('challenge_end_time_sampled', True) for r in results)}
    return {'gates': gates, 'max_normalized_solver_path_error': path_err, 'solver_label_disagreements': labels,
            'solver_pairs': pairs, 'max_relative_ligand_budget_error': max(r['budget_relative_max'] for r in results),
            'max_physical_box_slack': max(r['physical_box_slack'] for r in results),
            'G_high_denominators': {p: int(m.sum()) for p, m in masks.items()},
            'per_start': per_start, 'pooled': pooled, 'grid_brackets': grid_brackets, 'refined_brackets': brackets}


def interpret(rep):
    gb, rb, ps = rep['grid_brackets'], rep['refined_brackets'], rep['per_start']
    def interval(p):
        b = rb[p]
        return (b['lo'], b['hi']) if b['lo'] is not None and b['hi'] is not None else None
    a = [interval(p) for p in EIGHT_EIGHT if interval(p)]
    l = [interval(p) for p in FIVE_ELEVEN if interval(p)]
    nonoverlap = bool(a and l and (max(h for _, h in a) <= min(lo for lo, _ in l) or max(h for _, h in l) <= min(lo for lo, _ in a)))
    rows = [v for k, d in ps.items() for v in d.values()]
    partial = {}
    for c in PARTIAL:
        pp = {str(d): rep['pooled'][f'{c}-{d}']['p'] for d in PARTIAL_DURATIONS}
        partial[c] = {'p_GN_by_d': pp, 'never_converts': all(v == 0 for v in pp.values()),
                      'converts_all_by_100': pp['100'] == 1}
    return {
        'interp1_finite_minimum_exposure': any(gb[p]['lo'] is not None and gb[p]['hi'] is not None for p in B.PROFILES),
        'interp2_no_threshold_within_grid': all(ps[f'inhibit-{min(COMPLETE)}'][p]['p'] == 1 for p in B.PROFILES),
        'interp3_composition_dependent_threshold': nonoverlap,
        'interp4_partial_inhibition': partial,
        'interp5_reversion': sorted({k for k, d in ps.items() for p, v in d.items() if v['c'] == 1 and v['p'] == 0}),
        'all_or_none_every_start_every_d': all(v['c'] in (0., 1.) and v['p'] in (0., 1.) for v in rows),
        'refined_threshold_intervals': {p: interval(p) for p in B.PROFILES},
    }


def replication(out, ref, results):
    scale = S.arm_scale(ARM, ref)
    worst, compared = 0., 0
    for r in results:
        t = r['task']
        if not (t[2] == 'sham' or (t[2] == 'inhibit' and t[3] == 5)):
            continue
        name = '-'.join(map(str, t))+'.npz'
        a, b = np.load(out/'cases'/name), np.load(REPLICATION/'cases'/name)
        if a['times'].shape != b['times'].shape or not np.array_equal(a['times'], b['times']):
            return {'compared': compared, 'max_normalized_difference': None, 'note': f'clock mismatch {name}'}
        worst = max(worst, float(np.max(np.abs(a['state'][:, :4*B.N+1]-b['state'][:, :4*B.N+1])/scale)))
        compared += 1
    return {'compared': compared, 'max_normalized_difference': worst}


# ---------------------------------------------------------------- main
def main():
    global RELAX, FOLLOW, SHAM_END, COMPLETE, PARTIAL_DURATIONS
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2, choices=(1, 2))
    ap.add_argument('--smoke', action='store_true', help='code-path check only: short clocks, not a study run')
    args = ap.parse_args()
    install()
    if args.smoke:
        RELAX, FOLLOW, COMPLETE, PARTIAL_DURATIONS = 10., 10., (.5, 5), (5, 20, 100)
        SHAM_END = RELAX+max(COMPLETE)+FOLLOW
    elif not PROTOCOL.exists():
        raise SystemExit('register docs/exposure_threshold_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    ref, _, _ = B.reference_state()
    write_json(out/'registration.json', {
        'protocol': json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None, 'smoke': args.smoke,
        'arm': {'name': ARM, 'Kag2': L.arm_parameters(ARM)['Kag2'], 'vsn2': L.arm_parameters(ARM)['vsn2'],
                'Kaf_scale': L.kaf_scale(ARM)},
        'clocks': {'relax': RELAX, 'follow': FOLLOW, 'sham_end': SHAM_END, 'complete': list(COMPLETE),
                   'partial': PARTIAL, 'partial_durations': list(PARTIAL_DURATIONS)},
        'runtime': {'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
                    'platform': platform.platform(), 'nice': os.nice(0),
                    'threads': {k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')}}})
    results, failures, refinement = [], [], {}

    def run_batch(ex, tasks):
        pend = {ex.submit(run_task, t): t for t in tasks}
        got = []
        for f in as_completed(pend):
            t = pend[f]
            try:
                row = f.result()
                got.append(row)
                write_json(out/'cases'/('-'.join(map(str, row['task']))+'.json'), row)
            except Exception as exc:
                failures.append({'task': list(map(str, t)), 'error': repr(exc)})
        results.extend(got)
        write_json(out/'progress.json', {'finished': len(results), 'failed': len(failures), 'failures': failures})
        return got

    with ProcessPoolExecutor(args.workers, initializer=B._init, initargs=(str(out), ref.tolist())) as ex:
        run_batch(ex, grid_tasks())
        if not failures:
            idx = {tuple(r['task']): r for r in results}
            masks = g_masks(idx)
            active = {}
            for p in B.PROFILES:
                b = bracket(complete_p(idx, masks, p))
                refinement[p] = {'grid_bracket': b, 'steps': []}
                if b['lo'] is not None and b['hi'] is not None:
                    active[p] = [b['lo'], b['hi']]
            for step in range(BISECT_STEPS):
                todo = {p: .5*(lo+hi) for p, (lo, hi) in active.items() if hi-lo > BISECT_WIDTH}
                if not todo:
                    break
                got = run_batch(ex, [(ARM, p, 'inhibit', d, 'BDF') for p, d in todo.items()])
                for row in got:
                    p, d = row['task'][1], row['task'][3]
                    _, frac = start_fractions(row, masks[p])
                    refinement[p]['steps'].append({'d': d, 'p': frac})
                    active[p][1 if frac == 1 else 0] = d
            done = {(t[1], t[3]) for t in (tuple(r['task']) for r in results) if t[4] == 'Radau'}
            ends = [(ARM, p, 'inhibit', d, 'Radau') for p, (lo, hi) in active.items() for d in (lo, hi) if (p, d) not in done]
            run_batch(ex, ends)
            for p, (lo, hi) in active.items():
                refinement[p]['final'] = [lo, hi]
    results.sort(key=lambda r: list(map(str, r['task'])))
    write_json(out/'cases.json', results)
    report = {'failures': failures, 'refinement': refinement}
    complete = not failures and all(tuple(t) in {tuple(r['task']) for r in results} for t in grid_tasks())
    if complete:
        report.update(assess(results, out, ref))
        report['interpretation'] = interpret(report)
    rep = replication(out, ref, results) if not args.smoke else {'compared': 0, 'max_normalized_difference': None,
                                                                 'note': 'skipped in smoke (clocks differ)'}
    report['replication'] = rep
    report.setdefault('gates', {})
    report['gates']['all_grid_paths'] = complete
    report['gates']['replication'] = True if args.smoke else (
        rep['max_normalized_difference'] is not None and rep['compared'] == 16 and rep['max_normalized_difference'] <= 1e-8)
    report['qualified'] = bool(all(report['gates'].values()) and not failures)
    write_json(out/'result.json', report)
    print('paths', len(results), 'failed', len(failures), 'qualified', report['qualified'])


if __name__ == '__main__':
    main()
