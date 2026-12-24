"""Receptor wiring and the direction of plasticity (receptor-split-plasticity-v1).

Part A continues the uniform equilibrium of the 16-cell shared pool over the
external source for four receptor-law variants and locates any window that is
stable to uniform and unstable to cell-differing perturbations; variants with a
window get a seeded dynamic confirmation. Part B starts from the
identity-window-withdrawal-v1 abrupt-sham endpoints, swaps in each receptor law,
relaxes, then applies complete ERK inhibition or excess ligand for a fixed
duration and follows up.

All quantities are in uncalibrated model units. No cell type or box enters the
right-hand side. Refuses to run until docs/receptor_split_plasticity_protocol.json
exists.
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
from embryo.receptor_variants import ReceptorVariantCircuit
from embryo.reporting import write_json

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT/'docs/receptor_split_plasticity_protocol.json'
PARENT = ROOT/'docs/fresh_identity_protocol.json'
PRIOR = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/identity-window-withdrawal-v1')
N = 16
REFERENCE_SOURCE = .00516
VARIANTS = {'published': (True, True), 'fgfr1_constant': (True, False),
            'fgfr2_constant': (False, True), 'constant': (False, False)}
PROFILES = ('alternating_plus', 'alternating_minus', 'long_plus', 'long_minus')
METHODS = ('BDF', 'Radau')
CHALLENGES = ('inhibit', 'excess', 'excess_double')
DURATIONS = (5, 20, 100)
EXCESS = {'excess': .008, 'excess_double': .016}
RELAX, FOLLOW = 600., 600.
SHAM_END = RELAX+max(DURATIONS)+FOLLOW
STEP = 5.
U_MAX, DU, U_TOL = .012, 2.5e-5, 1e-7
SEED_EPS, SEED_END = 1e-4, 2500.
KW = dict(rtol=1e-10, atol=1e-12, max_step=1.)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def parameters():
    return json.loads(PARENT.read_text())


def boxes(G, Nn):
    G, Nn = np.asarray(G), np.asarray(Nn)
    return np.where((G >= 1.8) & (Nn <= .2), 1, np.where((Nn >= 1.6) & (G <= .2), -1, 0))


# ---------------------------------------------------------------- uniform branch
def uniform_rhs(cell, ligand, z, u):
    x, F = z[:4], z[4]
    prod = ligand['basal']+ligand['vsf']*x[1]**ligand['z']/(ligand['Kaf']**ligand['z']+x[1]**ligand['z'])
    return np.r_[cell.rhs(x, F), prod+u-ligand['kdf']*F]


def uniform_jacobian(cell, ligand, z):
    x, F = z[:4], z[4]
    J = np.zeros((5, 5))
    J[:4, :4] = cell.jacobian(x, F)
    J[:4, 4] = cell.signal_derivative(x, F)
    q, K = ligand['z'], ligand['Kaf']
    J[4, 1] = ligand['vsf']*q*K**q*x[1]**(q-1)/(K**q+x[1]**q)**2
    J[4, 4] = -ligand['kdf']
    return J


def newton(cell, ligand, z, u, tol=1e-13, iterations=50):
    z = np.array(z, dtype=float)
    for _ in range(iterations):
        f = uniform_rhs(cell, ligand, z, u)
        if np.max(np.abs(f)) < tol:
            return z, float(np.max(np.abs(f)))
        z = z-np.linalg.solve(uniform_jacobian(cell, ligand, z), f)
        if not np.isfinite(z).all() or np.any(z < -1e-12):
            return None, np.inf
    f = uniform_rhs(cell, ligand, z, u)
    return (z, float(np.max(np.abs(f)))) if np.max(np.abs(f)) < 1e-10 else (None, np.inf)


def reference_state():
    """Exact published-law uniform equilibrium at the reference source, from the window-hold seed record."""
    cfg = parameters()
    rec = next(r for r in json.loads((PRIOR.parent/'identity-window-hold-v1/cases.json').read_text())
               if r['task'][0] == 'shared' and abs(r['task'][1]-REFERENCE_SOURCE) < 1e-12 and r['task'][3] == 'BDF'
               and r['task'][2] == 'uniform')
    z0 = np.r_[rec['uniform_state_at_seed'], rec['ligand_at_seed']]
    from embryo.tristable import TristableCircuit
    cell = TristableCircuit(cfg['parameters'], 1.)
    model, _ = M.make_model(cfg, 'shared', N)
    z, res = newton(cell, model.ligand, z0, REFERENCE_SOURCE)
    if z is None:
        raise RuntimeError('reference equilibrium not found')
    return z, res, z0


def make_cell(variant, ref, erk_scale=1.):
    g, n = VARIANTS[variant]
    return ReceptorVariantCircuit(parameters()['parameters'], 1., (ref[0], ref[1]), g, n, erk_scale=erk_scale)


def eig_pair(cell, ligand, z):
    uni = float(np.max(np.linalg.eigvals(uniform_jacobian(cell, ligand, z)).real))
    diff = float(np.max(np.linalg.eigvals(cell.jacobian(z[:4], z[4])).real))
    return uni, diff


def continue_branch(variant, ref):
    cfg = parameters()
    model, _ = M.make_model(cfg, 'shared', N)
    cell, lig = make_cell(variant, ref), model.ligand
    points, folds = [], []
    grids = {-1: np.arange(REFERENCE_SOURCE-DU, -1e-15, -DU), 1: np.arange(REFERENCE_SOURCE+DU, U_MAX+1e-15, DU)}
    for direction, grid in grids.items():
        z, u = ref.copy(), REFERENCE_SOURCE
        for target in np.clip(grid, 0., U_MAX):
            # Natural continuation; on failure, approach the grid point in halving substeps.
            zn, res = newton(cell, lig, z, target)
            h = target-u
            while zn is None and abs(h) > U_TOL:
                h /= 2
                zs, _ = newton(cell, lig, z, u+h)
                if zs is not None:
                    z, u, h = zs, u+h, target-(u+h)
                    zn, res = newton(cell, lig, z, target)
            if zn is None:
                folds.append({'direction': direction, 'last_source': float(u),
                              'note': 'continuation failed: fold or branch end within the substep tolerance'})
                break
            z, u = zn, float(target)
            uni, diff = eig_pair(cell, lig, z)
            points.append({'source': u, 'state': z.tolist(), 'residual': res,
                           'uniform_max_real': uni, 'differing_max_real': diff})
    z0 = ref.copy()
    uni, diff = eig_pair(cell, lig, z0)
    points.append({'source': REFERENCE_SOURCE, 'state': z0.tolist(),
                   'residual': float(np.max(np.abs(uniform_rhs(cell, lig, z0, REFERENCE_SOURCE)))),
                   'uniform_max_real': uni, 'differing_max_real': diff})
    points.sort(key=lambda p: p['source'])
    uniq = []
    for p in points:
        if not uniq or abs(p['source']-uniq[-1]['source']) > 1e-14:
            uniq.append(p)
    return uniq, folds, cell, lig


def in_window(p):
    return p['uniform_max_real'] < 0 and p['differing_max_real'] > 0


def refine_boundary(cell, lig, a, b):
    """Bisect the window condition (uniform-stable and differing-unstable) between grid points a and b."""
    lo, hi = a, b
    while hi['source']-lo['source'] > U_TOL:
        mid = .5*(lo['source']+hi['source'])
        z, res = newton(cell, lig, np.array(lo['state']), mid)
        if z is None:
            return None
        uni, diff = eig_pair(cell, lig, z)
        p = {'source': mid, 'state': z.tolist(), 'uniform_max_real': uni, 'differing_max_real': diff}
        if in_window(p) == in_window(lo):
            lo = p
        else:
            hi = p
    return .5*(lo['source']+hi['source'])


def windows(points, cell, lig):
    out = []
    flag = [in_window(p) for p in points]
    i = 0
    while i < len(points):
        if flag[i]:
            j = i
            while j+1 < len(points) and flag[j+1]:
                j += 1
            left = refine_boundary(cell, lig, points[i-1], points[i]) if i > 0 else points[i]['source']
            right = refine_boundary(cell, lig, points[j], points[j+1]) if j+1 < len(points) else points[j]['source']
            out.append({'lower': left, 'upper': right, 'grid_points': j-i+1,
                        'open_at_scan_edge': i == 0 or j+1 == len(points),
                        'max_differing_rate': max(points[k]['differing_max_real'] for k in range(i, j+1))})
            i = j+1
        else:
            i += 1
    return out


def part_a(ref, names):
    rows = {}
    for v in names:
        pts, folds, cell, lig = continue_branch(v, ref)
        rows[v] = {'points': pts, 'folds': folds, 'windows': windows(pts, cell, lig),
                   'max_residual': max(p['residual'] for p in pts)}
    return rows


# ---------------------------------------------------------------- dynamics
def shared_model(variant, ref, erk_scale=1.):
    model, _ = M.make_model(parameters(), 'shared', N)
    model.cell = make_cell(variant, ref, erk_scale)
    return model


def integrate(model, y0, t0, t1, method, source=0.):
    ts = np.arange(t0, t1+1e-9, STEP)
    def rhs(t, y):
        out = model.augmented_rhs(t, y)
        out[4*N] += source
        return out
    sol = solve_ivp(rhs, (t0, t1), y0, t_eval=ts, method=method, jac=model.augmented_jacobian, **KW)
    if not sol.success or sol.t.size != ts.size:
        raise RuntimeError(f'integration failed: {sol.message}')
    return sol.t, sol.y.T


def bounds(model, f0, source_max):
    p = model.ligand
    nmax = model.cell.upper_bounds[1]
    prodmax = p['basal']+p['vsf']*nmax**p['z']/(p['Kaf']**p['z']+nmax**p['z'])
    return np.r_[np.tile(model.cell.upper_bounds, N), max(float(f0), (prodmax+source_max)/p['kdf'])]


def parent_state(profile, method):
    path = PRIOR/'cases'/f'{profile}-abrupt-sham-{method}.npz'
    with np.load(path, allow_pickle=False) as d:
        if d['times'][-1] != 1200.:
            raise ValueError(f'incomplete parent {path}')
        y = np.asarray(d['state'][-1], dtype=float).copy()
    if y.shape != (4*N+3,) or not np.isfinite(y).all():
        raise ValueError(f'invalid parent state {path}')
    y[-2:] = 0.
    return y


def part_b_tasks():
    tasks = []
    for v in VARIANTS:
        for p in PROFILES:
            for m in METHODS:
                tasks.append((v, p, 'sham', 0, m))
                for c in CHALLENGES:
                    for d in DURATIONS:
                        tasks.append((v, p, c, d, m))
    return tasks


def cell_summary(y):
    G, Nn = y[:4*N:4], y[1:4*N:4]
    return {'G': G.tolist(), 'N': Nn.tolist(), 'R': y[2:4*N:4].tolist(), 'E': y[3:4*N:4].tolist(),
            'F': float(y[4*N]), 'box': boxes(G, Nn).tolist()}


def run_b(task):
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    variant, profile, challenge, d, method = task
    ref = np.asarray(REF)
    started = time.monotonic()
    y0 = parent_state(profile, method)
    base = shared_model(variant, ref)
    segs = [(0., RELAX, base, 0.)]
    if challenge == 'sham':
        segs.append((RELAX, SHAM_END, base, 0.))
    else:
        mid = RELAX+d
        hot = shared_model(variant, ref, 0.) if challenge == 'inhibit' else base
        segs.append((RELAX, mid, hot, EXCESS.get(challenge, 0.)))
        segs.append((mid, mid+FOLLOW, base, 0.))
    times, states, ys, injected = [], [], y0, []
    for k, (a, b, model, src) in enumerate(segs):
        t, Y = integrate(model, ys, a, b, method, src)
        times.append(t if k == 0 else t[1:])
        states.append(Y if k == 0 else Y[1:])
        injected.append((a, b, src))
        ys = Y[-1]
    T, Y = np.concatenate(times), np.concatenate(states)
    smax = max([s for _, _, s in injected]+[0.])
    scale = bounds(base, y0[4*N], smax)
    phys = Y[:, :4*N+1]
    slack = max(0., float(np.max(-phys/scale)), float(np.max(phys/scale-1.)))
    src_int = np.array([sum(s*max(0., min(t, b)-a) for a, b, s in injected) for t in T])
    balance = N*(Y[:, 4*N]-y0[4*N])-(Y[:, -2]-Y[:, -1])-N*src_int
    budget = float(np.max(np.abs(balance))/max(1., N*abs(y0[4*N])))
    at = lambda t: Y[int(np.argmin(np.abs(T-t)))]
    read = {'start': cell_summary(y0), 'relaxed': cell_summary(at(RELAX))}
    if challenge == 'sham':
        for dd in DURATIONS:
            read[f'end_after_{dd}'] = cell_summary(at(RELAX+dd+FOLLOW))
            read[f'challenge_end_{dd}'] = cell_summary(at(RELAX+dd))
    else:
        read['challenge_end'] = cell_summary(at(RELAX+d))
        read['end'] = cell_summary(at(RELAX+d+FOLLOW))
        # persistence: box over the last 100 units of follow-up
        tail = Y[(T >= RELAX+d+FOLLOW-100-1e-9)]
        read['tail_box_constant'] = bool(all(np.array_equal(boxes(r[:4*N:4], r[1:4*N:4]),
                                                            boxes(tail[-1][:4*N:4], tail[-1][1:4*N:4])) for r in tail))
    key = '-'.join(map(str, task))
    path = OUT/'cases'/f'{key}.npz'
    np.savez_compressed(path, times=T, state=Y)
    return {'task': list(task), 'readouts': read, 'budget_relative_max': budget, 'physical_box_slack': slack,
            'seconds': time.monotonic()-started, 'saved_array_sha256': digest(path)}


def run_seed(task):
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    variant, u, state, profile, method = task
    ref = np.asarray(REF)
    model = shared_model(variant, ref)
    z = np.asarray(state)
    y0 = np.r_[np.tile(z[:4], N), z[4], 0., 0.]
    cells = y0[:4*N].reshape(N, 4)
    cells[:, 2] *= 1+SEED_EPS*M.profile(profile, N)
    y0[:4*N] = cells.ravel()
    t, Y = integrate(model, y0, 0., SEED_END, method, u)
    G, Nn = Y[:, 0:4*N:4], Y[:, 1:4*N:4]
    contrast = np.maximum(np.ptp(G, axis=1), np.ptp(Nn, axis=1))
    mask = (t >= 50) & (t <= 600) & (contrast > 1e-14) & (contrast < 1e-2)
    rate = float(np.polyfit(t[mask], np.log(contrast[mask]), 1)[0]) if mask.sum() >= 5 else None
    end = Y[-1]
    finals = np.round(np.c_[end[:4*N:4], end[1:4*N:4]], 3)
    key = f'seed-{variant}-{profile}-{method}'
    np.savez_compressed(OUT/'cases'/f'{key}.npz', times=t, state=Y)
    return {'task': [variant, u, profile, method], 'fitted_rate': rate, 'final': cell_summary(end),
            'distinct_end_states': int(len({tuple(r) for r in finals})), 'final_contrast': float(contrast[-1])}


def _init(out, ref):
    global OUT, REF
    OUT, REF = Path(out), list(ref)


# ---------------------------------------------------------------- assessment
def assess_b(results, out):
    idx = {tuple(r['task']): r for r in results}
    model, _ = M.make_model(parameters(), 'shared', N)
    scale = np.r_[np.tile(model.cell.upper_bounds, N), (model.ligand['basal']+model.ligand['vsf']+.016)/model.ligand['kdf']]
    path_err, label_dis = 0., 0
    for t in idx:
        if t[-1] != 'BDF':
            continue
        o = t[:-1]+('Radau',)
        if o not in idx:
            continue
        a = np.load(out/'cases'/('-'.join(map(str, t))+'.npz'))['state'][:, :4*N+1]
        b = np.load(out/'cases'/('-'.join(map(str, o))+'.npz'))['state'][:, :4*N+1]
        path_err = max(path_err, float(np.max(np.abs(a-b)/scale)))
        for k, v in idx[t]['readouts'].items():
            if isinstance(v, dict):
                label_dis += int(np.count_nonzero(np.not_equal(v['box'], idx[o]['readouts'][k]['box'])))
    metrics = {}
    for v in VARIANTS:
        rel = {'G_high_kept': 0, 'G_high_start': 0, 'N_high_kept': 0, 'N_high_start': 0}
        pgn, png, png2 = {}, {}, {}
        for p in PROFILES:
            s = idx[(v, p, 'sham', 0, 'BDF')]['readouts']
            b0, br = np.array(s['start']['box']), np.array(s['relaxed']['box'])
            rel['G_high_start'] += int(np.sum(b0 == 1)); rel['N_high_start'] += int(np.sum(b0 == -1))
            rel['G_high_kept'] += int(np.sum((b0 == 1) & (br == 1))); rel['N_high_kept'] += int(np.sum((b0 == -1) & (br == -1)))
        for d in DURATIONS:
            counts = {'GN': [0, 0], 'NG': [0, 0], 'NG2': [0, 0]}
            for p in PROFILES:
                s = idx[(v, p, 'sham', 0, 'BDF')]['readouts']
                b0, br = np.array(s['start']['box']), np.array(s['relaxed']['box'])
                g_ok, n_ok = (b0 == 1) & (br == 1), (b0 == -1) & (br == -1)
                e = np.array(idx[(v, p, 'inhibit', d, 'BDF')]['readouts']['end']['box'])
                counts['GN'][0] += int(np.sum(g_ok & (e == -1))); counts['GN'][1] += int(np.sum(g_ok))
                for key, ch in (('NG', 'excess'), ('NG2', 'excess_double')):
                    e = np.array(idx[(v, p, ch, d, 'BDF')]['readouts']['end']['box'])
                    counts[key][0] += int(np.sum(n_ok & (e == 1))); counts[key][1] += int(np.sum(n_ok))
            frac = lambda c: (c[0]/c[1]) if c[1] else None
            pgn[d], png[d], png2[d] = frac(counts['GN']), frac(counts['NG']), frac(counts['NG2'])
        A = {d: (pgn[d]-png[d]) if pgn[d] is not None and png[d] is not None else None for d in DURATIONS}
        sk = lambda m: {str(k): x for k, x in m.items()}
        metrics[v] = {'relaxation': rel, 'p_GN': sk(pgn), 'p_NG': sk(png), 'p_NG_double': sk(png2), 'A': sk(A)}
    budget = max(r['budget_relative_max'] for r in results)
    slack = max(r['physical_box_slack'] for r in results)
    gates = {'all_paths': len(results) == len(part_b_tasks()), 'solver_path_error': path_err <= 1e-6,
             'endpoint_label_agreement': label_dis == 0, 'ligand_budget': budget <= 1e-9, 'physical_box': slack <= 1e-9}
    return {'gates': gates, 'max_normalized_solver_path_error': path_err, 'solver_label_disagreements': label_dis,
            'max_relative_ligand_budget_error': budget, 'max_physical_box_slack': slack, 'metrics': metrics}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2, choices=(1, 2))
    ap.add_argument('--smoke', action='store_true', help='code-path check only: shortened clocks, not a study run')
    args = ap.parse_args()
    global RELAX, FOLLOW, SHAM_END, SEED_END, U_MAX, DURATIONS, VARIANTS
    part_a_names = list(VARIANTS)
    if args.smoke:
        # Code-path check only. Part A covers only the published law (window already
        # known from window-hold-v1); Part B uses 10-unit clocks for two laws.
        RELAX, FOLLOW, SEED_END, U_MAX, DURATIONS = 10., 10., 20., REFERENCE_SOURCE+2e-4, (5,)
        SHAM_END = RELAX+max(DURATIONS)+FOLLOW
        VARIANTS = {k: VARIANTS[k] for k in ('published', 'constant')}
        part_a_names = ['published']
    elif not PROTOCOL.exists():
        raise SystemExit('register docs/receptor_split_plasticity_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    ref, ref_res, seed_state = reference_state()
    write_json(out/'registration.json', {
        'protocol': json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None, 'smoke': args.smoke,
        'reference': {'state': ref.tolist(), 'residual': ref_res, 'window_hold_seed_state': seed_state.tolist()},
        'runtime': {'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
                    'platform': platform.platform(), 'nice': os.nice(0),
                    'threads': {k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')}}})
    a = part_a(ref, part_a_names)
    write_json(out/'part_a.json', {v: {k: r[k] for k in ('folds', 'windows', 'max_residual')} | {'points': r['points']}
                                   for v, r in a.items()})
    seed_tasks = []
    for v, r in a.items():
        for w in r['windows']:
            u = .5*(w['lower']+w['upper'])
            cell = make_cell(v, ref)
            model, _ = M.make_model(parameters(), 'shared', N)
            near = min(r['points'], key=lambda p: abs(p['source']-u))
            z, _ = newton(cell, model.ligand, np.array(near['state']), u)
            for prof in ('alternating_plus', 'alternating_minus', 'long_plus', 'long_minus'):
                for m in METHODS:
                    seed_tasks.append((v, u, z.tolist(), prof, m))
            break  # first window per variant
    results, seeds, failures = [], [], []
    tasks = part_b_tasks()
    with ProcessPoolExecutor(args.workers, initializer=_init, initargs=(str(out), ref.tolist())) as ex:
        pend = {ex.submit(run_b, t): ('B', t) for t in tasks}
        pend.update({ex.submit(run_seed, t): ('seed', t[:2]+t[3:]) for t in seed_tasks})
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
    report = assess_b(results, out) if len(results) == len(tasks) else {'gates': {'all_paths': False}}
    report['part_a_gates'] = {'continuation_residual': max(r['max_residual'] for r in a.values()) <= 1e-10}
    report['failures'] = failures
    report['qualified'] = bool(all(report['gates'].values()) and all(report['part_a_gates'].values()) and not failures)
    write_json(out/'result.json', report)
    print('B', len(results), 'seeds', len(seeds), 'failed', len(failures), 'qualified', report['qualified'])


if __name__ == '__main__':
    main()
