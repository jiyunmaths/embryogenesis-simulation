"""Corrected per-cell fold rule and noisy minimum exposure (heterogeneity-noise-corrected-v1).

Follow-up to heterogeneity-noise-plasticity-v1. That study's runner (module H) is reused unchanged and
reconfigured in place: fresh seed, the s grid gains 0.55/0.6/0.65, Part H keeps sustained holds only, and Part N
uses a fine per-start complete-inhibition d grid plus a noise-free Euler branch on the same grid.

New here:
- the race predictor of which below-fold cells the pool rescues, computed from single-cell quantities only;
- the monotone sign-pattern gate;
- the corrected H1 rules, evaluated at the relaxed (pre-challenge) pool level;
- d50 with population-bootstrap intervals, classified against the dose-duration-requalify-v1 bracket.

Uncalibrated model units. Refuses to run until docs/heterogeneity_noise_corrected_protocol.json exists.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import solve_ivp

from benchmarks.stage_response import receptor_split_plasticity as B
from benchmarks.stage_response import ligand_rescaled_self_activation as L
from benchmarks.stage_response import dose_duration_clamp as D
from benchmarks.stage_response import heterogeneity_noise_plasticity as H
from embryo.noise_formation import hill
from embryo.reporting import write_json

PROTOCOL = B.ROOT/'docs/heterogeneity_noise_corrected_protocol.json'
SEED = 20261122
HOLDS = (.5, .55, .6, .65, .7, .8, .85, .9, .95)
TAIL_D = (2., 5.)
D_FINE = {D.EIGHT_EIGHT: tuple(round(.30+.05*i, 2) for i in range(19)),
          D.FIVE_ELEVEN: tuple(round(.55+.05*i, 2) for i in range(19))}
# dose-duration-requalify-v1 refined s = 0 brackets (verified against its result.json at run time)
BRACKET = {D.EIGHT_EIGHT: (0.5693943173783458, 0.5755946149764913),
           D.FIVE_ELEVEN: (0.8876882462632606, 0.8973545375015536)}
FREE_STEP = {D.EIGHT_EIGHT: (.55, .60), D.FIVE_ELEVEN: (.85, .90)}  # grid points that contain the bracket
RACE_MARGIN = 1.01         # lone-cell exit times are computed for u0 <= 1.01 * U_F_KNOWN (u_f is gated to 1e-5)
LONE_KW = dict(rtol=1e-12, atol=1e-14)
MONO_STATES, MONO_TOL, E_TOL = 10000, 1e-10, 1e-12
CI_UNDEFINED_LIMIT = 25    # of 1000 resamples
# off-diagonal sign table, rows = affected variable (G, N, R, E), columns = acting variable
SIGNS = np.array([[0, -1, 0, 1],
                  [-1, 0, 0, -1],
                  [1, -1, 0, 0],
                  [0, 0, 1, 0]])
OFF = ~np.eye(4, dtype=bool)


def configure():
    """Point module H at this study's seed, grids and branch list (idempotent; also run in each worker)."""
    H.install()
    H.SEED = SEED
    H.HOLDS = HOLDS
    H.COMPLETE = ()
    H.n_branches = n_branches


def n_branches(profile):
    return [('sham', 1., 0.)]+[('inhibit', 0., float(d)) for d in D_FINE[profile]+TAIL_D]


def n_jobs():
    return [('N', p, w) for p in H.STARTS for w in H.OMEGAS]


def free_jobs():
    return [('N', p, 0.) for p in H.STARTS]  # omega label 0 = noise term off (omega -> infinity)


def worker_init(out, ref):
    B._init(out, ref)
    configure()


# ---------------------------------------------------------------- monotone sign pattern
def sign_violations(J):
    """Off-diagonal entries of a 4x4 cell Jacobian that contradict SIGNS."""
    J = np.asarray(J)
    bad = ((SIGNS > 0) & (J < -MONO_TOL)) | ((SIGNS < 0) & (J > MONO_TOL)) | ((SIGNS == 0) & (np.abs(J) > MONO_TOL))
    return int(np.count_nonzero(bad & OFF))


def random_sign_check(ref, n=MONO_STATES, seed=SEED):
    rng = np.random.default_rng(seed)
    viol, e_bad, worst_e_other = 0, 0, 0.
    for _ in range(n):
        e = rng.uniform(0, 1)
        x = rng.uniform(0, 1, 4)*np.r_[3, 5, 5, 1]
        F = rng.uniform(.01, .3)
        c = L.make_cell(H.ARM, ref, e)
        viol += int(sign_violations(c.jacobian(x, F)) > 0)
        h = 1e-6
        de = (L.make_cell(H.ARM, ref, e+h).rhs(x, F)-L.make_cell(H.ARM, ref, max(e-h, 0.)).rhs(x, F))
        worst_e_other = max(worst_e_other, float(np.max(np.abs(de[:3]))))
        e_bad += int(de[3] < -E_TOL or np.max(np.abs(de[:3])) > E_TOL)
    return {'states': n, 'states_with_sign_violation': viol, 'states_with_e_violation': e_bad,
            'max_abs_d_rhs_d_e_on_G_N_R': worst_e_other}


def path_sign_check(task, g, T, Y, ref):
    """Sign pattern at every saved state of one path, each cell with its own ERK scale at that time."""
    _, _, _, _, ch, s, d, _ = task
    k = 4*B.N
    plain = [L.make_cell(H.ARM, ref, float(gi)) for gi in g]
    held = [L.make_cell(H.ARM, ref, float(gi)*s) for gi in g] if ch != 'sham' else plain
    viol = 0
    for t, y in zip(T, Y):
        cells = held if (ch != 'sham' and H.RELAX < t <= H.RELAX+d) else plain
        F = y[k]
        for i, c in enumerate(cells):
            viol += int(sign_violations(c.jacobian(y[4*i:4*i+4], F)) > 0)
    return {'states': int(len(T)*B.N), 'violations': viol}


# ---------------------------------------------------------------- race predictor
def lone_exit_time(cell, x0, F, horizon):
    """First time a lone cell at fixed F leaves the G-high box (G >= 1.8 and N <= 0.2); inf if it does not."""
    ev_g = lambda t, x: x[0]-1.8
    ev_n = lambda t, x: .2-x[1]
    for ev in (ev_g, ev_n):
        ev.terminal, ev.direction = True, -1
    sol = solve_ivp(lambda t, x: cell.rhs(x, F), (0., horizon), np.asarray(x0, float), method='BDF',
                    jac=lambda t, x: cell.jacobian(x, F), events=(ev_g, ev_n), **LONE_KW)
    if sol.status < 0:
        raise RuntimeError(f'lone-cell integration failed: {sol.message}')
    hits = [float(e[0]) for e in sol.t_events if len(e)]
    return min(hits) if hits else float('inf')


def production(lig, N):
    return lig['basal']+lig['vsf']*hill(np.asarray(N, float), lig['Kaf'], lig['z'])


def race_inputs(task, read, ref, hold):
    """Per-path inputs to the race predictor, from the relaxed state only (no coupled outcome)."""
    _, cv, _, _, _, s, _, _ = task
    _, lig = H.arm_noise_parameters(ref)
    g = np.array(read['gains'])
    rel = read['relaxed']
    F0 = rel['F']
    u0 = g*s*F0/(F0+H.kd())
    den = (np.array(read['start']['box']) == 1) & (np.array(rel['box']) == 1)
    nhigh = np.array(read['start']['box']) == -1
    if not nhigh.any():
        raise RuntimeError('no start-N-high cells for q_Nhigh')
    q = production(lig, rel['N'])
    T = [None]*B.N
    computed = []
    for i in np.flatnonzero(den & (u0 <= RACE_MARGIN*H.U_F_KNOWN)):
        x0 = [rel['G'][i], rel['N'][i], rel['R'][i], rel['E'][i]]
        Ti = lone_exit_time(L.make_cell(H.ARM, ref, float(g[i])*s), x0, F0, hold)
        T[i] = None if np.isinf(Ti) else Ti
        computed.append(int(i))
    return {'u0': u0.tolist(), 'T_exit': T, 'computed': computed, 'q_relaxed': q.tolist(),
            'q_Nhigh': float(q[nhigh].mean()), 'F_relaxed': F0, 'kdf': lig['kdf'], 'hold': hold}


def race_predict(race, g, s, u_f, zone):
    """Predicted G-high at challenge end for each zone cell (dict cell -> bool).

    Cells are taken in order of lone exit time. A cell is rescued if, at its exit time, the pool driven by the
    earlier predicted converts (production switched to q_Nhigh at their exit times) has lifted its u above u_f;
    a rescued cell keeps its relaxed production. Cells that do not exit within the hold stay G-high."""
    kd, kdf, hold = H.kd(), race['kdf'], race['hold']
    q = np.array(race['q_relaxed'], float)
    qN = race['q_Nhigh']
    T = race['T_exit']
    order = sorted((T[i], i) for i in zone if T[i] is not None and T[i] <= hold)
    pred = {i: True for i in zone}
    t_now, F = 0., race['F_relaxed']
    for Ti, i in order:
        Q = q.mean()
        F = Q/kdf+(F-Q/kdf)*np.exp(-kdf*(Ti-t_now))
        t_now = Ti
        if g[i]*s*F/(F+kd) > u_f:
            pred[i] = True
        else:
            pred[i] = False
            q[i] = qN
    return pred


def run_c_h(task):
    row = H.run_h(task)
    _, cv, _, _, ch, s, d, method = task
    if ch == 'inhibit' and method == 'BDF' and cv > 0:
        ref = np.asarray(B.REF)
        read = row['readouts']
        row['race'] = race_inputs(task, read, ref, float(d))
        with np.load(Path(B.OUT)/'cases'/f'{H.key(task)}.npz') as f:
            T, Y = f['times'], f['state']
        w = (T >= H.RELAX-1e-9) & (T <= H.RELAX+d+1e-9)
        row['challenge_min_F_ratio'] = float(Y[w, 4*B.N].min()/read['relaxed']['F'])
        row['sign_check'] = path_sign_check(task, np.array(read['gains']), T, Y, ref)
    return row


def run_c_n(job):
    if job[2] == 0.:
        return H.run_n(job, populations=1, inv_omega_override=0.)
    return H.run_n(job)


# ---------------------------------------------------------------- assessment: Part H
def scored(read, s, mask, u_f):
    u0 = s*np.array(read['u_relaxed'])
    keep = mask & (np.abs(np.log(u0/u_f)) >= H.AMBIGUOUS)
    return u0, keep


def c_assess(idx, masks, u_f):
    rows = [(t, r) for t, r in idx.items()
            if t[0] == 'H' and t[1] > 0 and t[4] == 'inhibit' and t[6] == H.HOLD_D and t[7] == 'BDF']
    false_conv, rescued_below, n_sc, right = 0, 0, 0, 0
    rescued_cells, misses = [], []
    conf = {'rescued_predicted_rescued': 0, 'rescued_predicted_converted': 0,
            'converted_predicted_rescued': 0, 'converted_predicted_converted': 0}
    order_paths, order_ok, min_ratio = 0, 0, float('inf')
    by_group = {}
    for t, r in rows:
        _, cv, _, p, _, s, _, _ = t
        read = r['readouts']
        g = np.array(read['gains'])
        u0, keep = scored(read, s, masks[t[1:4]]['denominator'], u_f)
        ce = np.array(read['challenge_end']['box'])
        u_ce = np.array(read['u_challenge_end'])
        min_ratio = min(min_ratio, r['challenge_min_F_ratio'])
        above, zone = keep & (u0 > u_f), keep & (u0 <= u_f)
        false_conv += int(np.count_nonzero(above & (ce != 1)))
        resc = zone & (ce == 1)
        rescued_below += int(np.count_nonzero(resc & ~(u_ce > u_f)))
        n_sc += int(keep.sum())
        right += int(np.count_nonzero(keep & ((u0 > u_f) == (ce == 1))))
        zi = np.flatnonzero(zone).tolist()
        pred = race_predict(r['race'], g, s, u_f, zi) if zi else {}
        for i in zi:
            a = 'rescued' if ce[i] == 1 else 'converted'
            b = 'rescued' if pred[i] else 'converted'
            conf[f'{a}_predicted_{b}'] += 1
        k = int(resc.sum())
        grp = by_group.setdefault(f'cv{cv}-{p}-s{s}', {'zone': 0, 'rescued': 0})
        grp['zone'] += len(zi)
        grp['rescued'] += k
        if 0 < k < len(zi):
            order_paths += 1
            top = set(np.array(zi)[np.argsort(g[zi], kind='stable')[::-1][:k]].tolist())
            order_ok += int(top == set(np.flatnonzero(resc).tolist()))
        if k:
            rescued_cells.append({'task': H.key(t), 'zone': len(zi), 'rescued': k})
    rr = conf['rescued_predicted_rescued']+conf['rescued_predicted_converted']
    cc = conf['converted_predicted_rescued']+conf['converted_predicted_converted']
    rec_r = conf['rescued_predicted_rescued']/rr if rr else None
    rec_c = conf['converted_predicted_converted']/cc if cc else None
    bal = (rec_r+rec_c)/2 if rr and cc else None
    return {
        'H1c': {'false_conversions': false_conv, 'rescued_with_challenge_end_u_not_above': rescued_below,
                'min_challenge_F_over_relaxed': min_ratio, 'holds': false_conv == 0 and rescued_below == 0},
        'H1a': {'cells': n_sc, 'correct': right, 'accuracy': right/n_sc if n_sc else None,
                'holds': bool(n_sc and right/n_sc >= .98)},
        'H1r': {'confusion': conf, 'recall_rescued': rec_r, 'recall_converted': rec_c, 'balanced_accuracy': bal,
                'holds': bool(bal is not None and bal >= .80)},
        'forced_rescue_order': {'partial_paths': order_paths, 'highest_gain_rescued': order_ok},
        'rescue_by_group': by_group, 'paths_with_rescue': rescued_cells[:40],
    }


def race_sanity(idx, u_f):
    """Lone cells computed above u_f (within the margin) must never leave the box."""
    n, left = 0, 0
    for t, r in idx.items():
        race = r.get('race')
        if not race:
            continue
        for i in race['computed']:
            if race['u0'][i] > u_f*np.exp(H.AMBIGUOUS):
                n += 1
                left += int(race['T_exit'][i] is not None)
    return {'above_fold_lone_cells': n, 'left_box': left}


# ---------------------------------------------------------------- assessment: Part N
def first_crossing(ds, ps, level=.5):
    return H.interp_d(list(ds), list(ps), level)


def d50_bootstrap(out, row, ds):
    arr = H.n_rows(out, row)
    br = [tuple(b) for b in row['branches']]
    j = [br.index(('inhibit', 0., float(d))) for d in ds]
    den, conv, _ = H.n_fractions(arr, 'fine')
    num = conv.sum(-1)[j]                                    # (grid, P)
    dsum = den.sum(-1)                                       # (P,)
    P = dsum.shape[0]
    point = first_crossing(ds, (num.sum(1)/dsum.sum()).tolist()) if dsum.sum() else None
    boot = np.random.default_rng(H.BOOTSTRAP_SEED).integers(0, P, (H.BOOTSTRAP, P))
    curves = num[:, boot].sum(-1)/np.maximum(dsum[boot].sum(-1), 1)   # (grid, R)
    vals = [first_crossing(ds, curves[:, b].tolist()) for b in range(H.BOOTSTRAP)]
    ok = np.array([v for v in vals if v is not None])
    undefined = H.BOOTSTRAP-len(ok)
    ci = [float(np.quantile(ok, .025)), float(np.quantile(ok, .975))] if undefined <= CI_UNDEFINED_LIMIT else None
    return {'d50': point, 'ci95': ci, 'undefined_resamples': undefined,
            'p_by_d': dict(zip(map(str, ds), (num.sum(1)/max(dsum.sum(), 1)).tolist()))}


def classify(ci, bracket):
    if ci is None:
        return 'indistinguishable'
    if ci[1] < bracket[0]:
        return 'shorter'
    if ci[0] > bracket[1]:
        return 'longer'
    return 'indistinguishable'


def n_c_interpret(d50s, free):
    cls = {p: {f'{w:g}': classify(d50s[p][f'{w:g}']['ci95'], BRACKET[p]) for w in H.OMEGAS} for p in H.STARTS}
    mono = {}
    for p in H.STARTS:
        v = [d50s[p][f'{w:g}']['d50'] for w in H.OMEGAS]
        mono[p] = bool(all(x is not None for x in v) and
                       (all(a <= b for a, b in zip(v, v[1:])) or all(a >= b for a, b in zip(v, v[1:]))))
    return {'classification': cls,
            'N5c_holds': all(cls[p]['300'] == 'shorter' for p in H.STARTS),
            'N5L_holds': cls[D.FIVE_ELEVEN]['300'] == 'longer',
            'N5m_monotone': mono, 'N5m_holds': all(mono.values()),
            'noise_free_d50_same_grid': {p: free[p]['d50'] for p in H.STARTS}}


def free_step(free_row_p, profile):
    """The noise-free curve must step 0 -> 1 exactly between FREE_STEP points (and be 0 before, 1 after)."""
    ps = [free_row_p[str(d)] for d in D_FINE[profile]]
    lo, hi = FREE_STEP[profile]
    want = [0. if d <= lo else 1. for d in D_FINE[profile]]
    return bool(np.allclose(ps, want, atol=0)), ps


def widths(p_by_d, ds):
    ps = [p_by_d[str(d)] for d in ds]
    a, b = H.interp_d(list(ds), ps, .1), H.interp_d(list(ds), ps, .9)
    return None if a is None or b is None else b-a


def requalify_bracket_check():
    r = json.loads((H.REQUALIFY/'result.json').read_text())
    got = {p: r['part_D'][p]['rows']['0.0']['refined_bracket'] for p in H.STARTS}
    return {p: [got[p]['lo'], got[p]['hi']] for p in H.STARTS}, all(
        got[p]['lo'] == BRACKET[p][0] and got[p]['hi'] == BRACKET[p][1] for p in H.STARTS)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2, choices=(1, 2))
    ap.add_argument('--smoke', action='store_true', help='code-path check only: short clocks, small grids')
    args = ap.parse_args()
    configure()
    if args.smoke:
        global HOLDS, D_FINE, TAIL_D, MONO_STATES
        H.RELAX, H.FOLLOW, H.SHAM_END = 10., 10., 20.
        H.CVS, H.DRAWS, H.RADAU_DRAWS, H.HOLD_D = (.10,), 2, 1, 20
        HOLDS = H.HOLDS = (.6, .85)
        H.POPULATIONS, H.HORIZON = 4, 20.
        D_FINE = {D.EIGHT_EIGHT: (.5, .6, .7), D.FIVE_ELEVEN: (.8, .9, 1.)}
        TAIL_D, MONO_STATES = (2.,), 200
    elif not PROTOCOL.exists():
        raise SystemExit('register docs/heterogeneity_noise_corrected_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    ref, _, _ = B.reference_state()
    write_json(out/'registration.json', {
        'protocol': json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None, 'smoke': args.smoke,
        'integrator_tolerances': B.KW, 'lone_cell_tolerances': LONE_KW, 'seed': SEED,
        'clocks': {'relax': H.RELAX, 'follow': H.FOLLOW, 'sham_end': H.SHAM_END, 'hold_d': H.HOLD_D},
        'part_H': {'cvs': list(H.CVS), 'draws': H.DRAWS, 'radau_draws': H.RADAU_DRAWS, 'holds': list(HOLDS)},
        'part_N': {'omegas': list(H.OMEGAS), 'populations': H.POPULATIONS, 'dt': H.DT, 'window': H.WINDOW,
                   'd_fine': D_FINE, 'tail_d': list(TAIL_D), 'horizon': H.HORIZON, 'bracket': BRACKET},
        'runtime': {'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
                    'platform': platform.platform(), 'nice': os.nice(0),
                    'threads': {k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')}}})
    h_all = H.h_tasks()+H.zero_tasks()
    n_all = n_jobs()+free_jobs()
    idx, nrows, frows, failures = {}, [], [], []
    started = time.monotonic()
    with ProcessPoolExecutor(args.workers, initializer=worker_init, initargs=(str(out), ref.tolist())) as ex:
        pend = {ex.submit(run_c_n, j): j for j in n_all}
        pend.update({ex.submit(run_c_h, t): t for t in h_all})
        for f in as_completed(pend):
            t = pend[f]
            try:
                row = f.result()
                if t[0] == 'N':
                    (frows if t[2] == 0. else nrows).append(row)
                else:
                    idx[tuple(row['task'])] = row
                write_json(out/'cases'/f"{H.key(row['task'])}.json", row)
            except Exception as exc:
                failures.append({'task': list(map(str, t)), 'part': t[0], 'error': repr(exc)})
            write_json(out/'progress.json', {'H': len(idx), 'N': len(nrows), 'free': len(frows),
                                             'failed': len(failures), 'failures': failures})
    write_json(out/'cases.json', sorted(idx.values(), key=lambda r: list(map(str, r['task']))))
    write_json(out/'n_jobs.json', sorted(nrows+frows, key=lambda r: list(map(str, r['task']))))
    bad = {f['part'] for f in failures}
    report = {'failures': failures, 'wall_seconds': time.monotonic()-started}
    # Part H gates
    gh = {'complete': 'H' not in bad and all(t in idx for t in h_all)}
    fold = H.single_cell_fold(ref)
    report['single_cell_fold'] = {k: fold.get(k) for k in ('u0', 'u_f', 'fold', 'max_residual', 'points', 'error')}
    gh['continuation'] = bool('error' not in fold and fold['u_f'] is not None and fold['max_residual'] <= 1e-10
                              and abs(fold['u_f']-H.U_F_KNOWN) <= H.U_F_TOL)
    mono = random_sign_check(ref)
    paths = [r['sign_check'] for r in idx.values() if 'sign_check' in r]
    mono['path_states'] = sum(c['states'] for c in paths)
    mono['path_violations'] = sum(c['violations'] for c in paths)
    report['monotone_sign_check'] = mono
    gh['monotone_sign_pattern'] = bool(mono['states_with_sign_violation'] == 0 and mono['states_with_e_violation'] == 0
                                       and mono['path_violations'] == 0 and len(paths) > 0)
    if idx:
        sm = D.solver_metrics(idx, out, ref, lambda t: True)
        report['solver_H'] = sm
        report['max_budget_H'] = max(r['budget_relative_max'] for r in idx.values())
        report['max_slack_H'] = max(r['physical_box_slack'] for r in idx.values())
        gh.update({'solver_path_error': sm['max_normalized_solver_path_error'] <= 1e-6,
                   'endpoint_label_agreement': sm['solver_label_disagreements'] == 0,
                   'ligand_budget': report['max_budget_H'] <= 1e-9, 'physical_box': report['max_slack_H'] <= 1e-9,
                   'challenge_end_sampled': all(r['readouts'].get('challenge_end_time_sampled', True) for r in idx.values())})
    if gh['complete']:
        if args.smoke:
            report['zero_heterogeneity'] = {'note': 'skipped in smoke (clocks differ)'}
            gh['zero_heterogeneity'] = True
        else:
            z = H.h_zero_check(out, ref)
            report['zero_heterogeneity'] = z
            gh['zero_heterogeneity'] = bool(z['max_normalized_difference'] is not None and z['compared'] == 4
                                            and z['max_normalized_difference'] <= 1e-8)
        if gh['continuation']:
            sane = race_sanity(idx, fold['u_f'])
            report['race_sanity'] = sane
            gh['race_lone_cells_above_fold_stay'] = sane['left_box'] == 0
            masks = H.h_masks(idx)
            report['part_H'] = c_assess(idx, masks, fold['u_f'])
            v1 = H.h_assess(idx, masks, fold['u_f'])
            report['part_H_descriptive'] = {'H2r': v1['H2'], 'H2r_holds': v1['H2_holds'],
                                            'v1_challenge_end_rule': {k: v for k, v in v1['H1'].items() if k != 'examples_wrong'},
                                            'pooled_p_holds': v1['pooled_p_holds'], 'denominators': v1['denominators'],
                                            'H5_relaxation_loss': v1['H5']}
    # Part N gates
    gn = {'complete': 'N' not in bad and len(nrows) == len(n_jobs()) and len(frows) == len(free_jobs())}
    det = {p: H.deterministic_check(ref, p) for p in H.STARTS} if not args.smoke else {}
    report['deterministic_check'] = det
    gn['deterministic_limit'] = True if args.smoke else all(v <= 1e-3 for v in det.values())
    if args.smoke:
        report['requalify_bracket'], gn['reference_bracket'] = None, True
    else:
        report['requalify_bracket'], gn['reference_bracket'] = requalify_bracket_check()
    if nrows:
        clips = sum(r['clips'][k] for r in nrows for k in r['clips'])
        updates = sum(r['updates'][k] for r in nrows for k in r['updates'])
        large = sum(r['large_clips'][k] for r in nrows+frows for k in r['large_clips'])
        comp = np.sum([r['component_clips'][k] for r in nrows for k in r['component_clips']], axis=0).tolist()
        report['clipping'] = {'clips': clips, 'updates': updates, 'fraction': clips/updates,
                              'by_component_G_N_R_E': comp, 'large_clips': large, 'floor': H.CLIP_FLOOR}
        gn['clipping_near_zero_only'] = large == 0
    if gn['complete']:
        res, conv = H.n_assess(out, nrows)
        report['part_N_branches'] = res
        report['n_convergence'] = conv
        gn['step_convergence'] = bool(conv['max_fine_coarse_p_gap'] <= .05 and conv['end_label_agreement'] >= .99)
        ds = {p: list(D_FINE[p])+list(TAIL_D) for p in H.STARTS}
        d50s = {p: {} for p in H.STARTS}
        for row in nrows:
            _, p, w = row['task']
            d50s[p][f'{w:g}'] = d50_bootstrap(out, row, ds[p])
        free = {row['task'][1]: d50_bootstrap(out, row, ds[row['task'][1]]) for row in frows}
        steps = {p: free_step(free[p]['p_by_d'], p) for p in H.STARTS}
        report['noise_free_curve'] = {p: {'step_ok': steps[p][0], 'p_on_fine_grid': steps[p][1], 'd50': free[p]['d50']}
                                      for p in H.STARTS}
        gn['noise_free_step_in_bracket_interval'] = True if args.smoke else all(v[0] for v in steps.values())
        report['part_N'] = {p: {w: {**v, 'width_10_90': widths(v['p_by_d'], ds[p]),
                                    'sham_p': res[f'{p}-{w}']['branches']['sham-1.0-0.0']['p']}
                                for w, v in d50s[p].items()} for p in H.STARTS}
        report['interpretation_N'] = n_c_interpret(d50s, free)
    report['gates'] = {'H': gh, 'N': gn}
    report['qualified_H'] = bool(all(gh.values()) and 'H' not in bad)
    report['qualified_N'] = bool(all(gn.values()) and 'N' not in bad)
    report['qualified'] = report['qualified_H'] and report['qualified_N']
    write_json(out/'result.json', report)
    if args.smoke:  # gate values only
        print('failed', len(failures), 'gates', report['gates'],
              'seconds_N', [round(r['seconds']) for r in nrows+frows], 'wall', round(report['wall_seconds']))
    else:
        print('H paths', len(idx), 'N jobs', len(nrows), 'free', len(frows), 'failed', len(failures),
              'qualified_H', report['qualified_H'], 'qualified_N', report['qualified_N'])


if __name__ == '__main__':
    main()
