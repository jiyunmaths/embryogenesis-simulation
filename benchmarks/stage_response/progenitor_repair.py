"""Population repair with coexpressing progenitors (progenitor-repair-v1).

Starts from the 72 qualified progenitor-formation-v1 shared-pool endpoints (published De Mot circuit, fresh-identity
parameters, Kaf 5; Omega 100; all three initial spreads; fine step; t = 200), removes or adds cells of one band class,
and follows the deterministic shared-pool equations. Arms: identical (cells as saved) and heterogeneous (lognormal
ERK gain, CV 0.10, relaxed 600 units before the operation). Part O reports rank correlations of the shams.

Uncalibrated model units. No band enters the right-hand side. Refuses to run until
docs/progenitor_repair_protocol.json exists.
"""
from __future__ import annotations

import argparse
import json
import platform
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import scipy

from benchmarks.stage_response import identity_gaps_battery as X
from embryo.receptor_variants import ReceptorVariantCircuit
from embryo.reporting import write_json

ROOT = Path(__file__).resolve().parents[2]
PROTOCOL = ROOT/'docs/progenitor_repair_protocol.json'
PARENT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-formation-v1')
PARENT_PROTOCOL = ROOT/'docs/progenitor_formation_protocol.json'
SEED = 20261124
N0 = 16
OMEGA_INDEX, SHARED_INDEX, FINE = 2, 0, 0  # Omega 100, shared pool, fine level
SPREADS = 3
POPS_PER_SPREAD = 24
ARMS = ('identical', 'hetero')
GAIN_CV = .10
HET_RELAX = 600.
FOLLOW = 600.
OPS = [('sham', 0)]+[(op, k) for op in ('remove_G', 'remove_N', 'remove_C', 'add_N', 'add_G') for k in (2, 4)]
RADAU_POP_IDS = (0, 1)  # at each spread
MEAS_CV, MEAS_REPS = .10, 256
OUT = None


def parent_cfg():
    return json.loads(PARENT_PROTOCOL.read_text())


def params():
    return parent_cfg()['parameters']


def ligand():
    return dict(parent_cfg()['ligand_parameters'])


def bounds():
    p = params()
    return (p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']


def bands(G, N):
    Bg, Bn = bounds()
    g, n = np.asarray(G)/Bg, np.asarray(N)/Bn
    return np.where((n >= .8) & (g <= .1), 'N', np.where((g >= .8) & (n <= .1), 'G',
                    np.where((g >= .25) & (n >= .25), 'C', 'O')))


def make_cell(gain=1.):
    return ReceptorVariantCircuit(params(), 1., (1., 1.), True, True, erk_scale=float(gain))


def endpoint(spread, pop):
    """Fine-level shared-pool Omega-100 state at t = 200 for one preparation."""
    batch, j = divmod(pop, 6)
    with np.load(PARENT/f'batch-{batch}.npz') as f:
        if f['times'][-1] != 200. or list(f['ids']) != list(range(6*batch, 6*batch+6)):
            raise ValueError('unexpected parent batch layout')
        x = np.array(f['state'][FINE, -1, spread, OMEGA_INDEX, SHARED_INDEX, j], dtype=float)
        F = np.array(f['ligand'][FINE, -1, spread, OMEGA_INDEX, SHARED_INDEX, j], dtype=float)
    if np.ptp(F) != 0. or x.shape != (N0, 4):
        raise ValueError('shared pool not uniform or bad shape')
    return x, float(F[0])


def gains(spread, pop):
    return X.lognormal(np.random.default_rng([SEED, spread, pop]), GAIN_CV, N0)


def tasks():
    out = []
    for arm in ARMS:
        for s in range(SPREADS):
            for pop in range(POPS_PER_SPREAD):
                for op, k in OPS:
                    for m in (('BDF', 'Radau') if pop in RADAU_POP_IDS else ('BDF',)):
                        out.append(('R', arm, s, pop, op, k, m))
    return out


def perturb(cells, Xs, op, k):
    cls = bands(Xs[:, 0], Xs[:, 1])
    keep = np.arange(len(cells))
    if op == 'sham':
        return cells, Xs, keep, cls
    target = op[-1]
    members = np.flatnonzero(cls == target)
    if op.startswith('remove'):
        if members.size < k:
            return None
        keep = np.setdiff1d(keep, members[:k])
        return [cells[i] for i in keep], Xs[keep], keep, cls
    if members.size == 0:
        return None
    return (cells+[make_cell() for _ in range(k)], np.vstack([Xs, np.tile(Xs[members].mean(0), (k, 1))]), keep, cls)


def band_history(T, Y, n):
    hist = [tuple(bands(y[:4*n:4], y[1:4*n:4])) for y in Y]
    last = T[0]
    for i in range(1, len(hist)):
        if hist[i] != hist[i-1]:
            last = T[i]
    return hist, float(last)


def run_task(task):
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    started = time.monotonic()
    _, arm, spread, pop, op, k, method = task
    lig = ligand()
    x0, F0 = endpoint(spread, pop)
    g = gains(spread, pop) if arm == 'hetero' else np.ones(N0)
    cells = [make_cell(gi) for gi in g]
    y0 = np.r_[x0.ravel(), F0, 0., 0.]
    checks = []
    t_op = 0.
    if arm == 'hetero':
        base = X.Pool(cells, lig)
        T0, Y0 = X.integrate(base, y0, 0., HET_RELAX, method)
        checks.append(X.path_checks(base, T0, Y0, y0))
        y_op, t_op = Y0[-1], HET_RELAX
    else:
        y_op = y0
    Xs, F = y_op[:4*N0].reshape(N0, 4), y_op[4*N0]
    pert = perturb(cells, Xs, op, k)
    if pert is None:
        return {'task': list(task), 'skipped': True, 'op_bands': bands(Xs[:, 0], Xs[:, 1]).tolist(),
                'seconds': time.monotonic()-started, **(checks[0] if checks else
                                                         {'physical_slack': 0., 'budget_relative': 0., 'end_rate': 0.})}
    new_cells, Xn, keep, op_bands = pert
    model = X.Pool(new_cells, lig)
    y1 = np.r_[Xn.ravel(), F, 0., 0.]
    T1, Y1 = X.integrate(model, y1, t_op, t_op+FOLLOW, method, extra=(t_op+FOLLOW-100.,))
    checks.append(X.path_checks(model, T1, Y1, y1))
    n = model.n
    hist, last_change = band_history(T1, Y1, n)
    end_b = np.asarray(hist[-1])
    before_b = np.asarray(hist[int(np.argmin(np.abs(T1-(t_op+FOLLOW-100.))))])
    after_b = bands(Xn[:, 0], Xn[:, 1])
    fN = lambda b: (float(np.sum(b == 'N')/np.sum((b == 'N') | (b == 'G'))) if np.sum((b == 'N') | (b == 'G')) else None)
    end = Y1[-1]
    path = Path(OUT)/'cases'/f"{'-'.join(map(str, task))}.npz"
    np.savez_compressed(path, t=T1, y=Y1, y_op=y_op, gains=g)
    return {'task': list(task), 'gains': g.tolist(), 'kept': keep.tolist(), 'op_bands': op_bands.tolist(),
            'after_bands': after_b.tolist(), 'end_bands': end_b.tolist(), 'f_N_after': fN(after_b), 'f_N_end': fN(end_b),
            'end_G': end[:4*n:4].tolist(), 'end_N': end[1:4*n:4].tolist(), 'F_op': float(F), 'F_end': float(end[4*n]),
            'F_min': float(Y1[:, 4*n].min()), 'F_max': float(Y1[:, 4*n].max()), 'last_band_change': last_change,
            'bands_constant_last_100': bool(np.array_equal(end_b, before_b)),
            'physical_slack': max(c['physical_slack'] for c in checks),
            'budget_relative': max(c['budget_relative'] for c in checks),
            'end_rate': checks[-1]['end_rate'], 'seconds': time.monotonic()-started, 'sha': X.B.digest(path)}


def worker_init(out):
    global OUT
    OUT = out


# ---------------------------------------------------------------- assessment
def key(r):
    t = r['task']
    return (t[1], t[2], t[3], t[6])


def fates(r, sham):
    """Kept original cells: sham end band versus end band after the operation."""
    s = np.asarray(sham['end_bands'])[np.asarray(r['kept'])]
    e = np.asarray(r['end_bands'])[:len(r['kept'])]
    out = {f'{a}_to_{b}': int(np.sum((s == a) & (e == b))) for a in 'NGCO' for b in 'NGCO' if a != b}
    out.update({f'sham_{a}': int(np.sum(s == a)) for a in 'NGCO'})
    out['C_end_bands'] = sorted(set(e[s == 'C'].tolist()))
    out['committed_changed'] = int(np.sum(((s == 'N') | (s == 'G')) & (s != e)))
    return out


def solver_pairs(rows):
    by = {}
    for r in rows:
        t = r['task']
        by.setdefault(tuple(t[:-1]), {})[t[-1]] = r
    worst, disagree, pairs = 0., 0, 0
    for kk, d in by.items():
        if not {'BDF', 'Radau'} <= set(d):
            continue
        rb, rr = d['BDF'], d['Radau']
        if rb.get('skipped') or rr.get('skipped'):
            disagree += int(bool(rb.get('skipped')) != bool(rr.get('skipped')))
            continue
        pairs += 1
        fb = np.load(Path(OUT)/'cases'/f"{'-'.join(map(str, list(kk)+['BDF']))}.npz")
        fr = np.load(Path(OUT)/'cases'/f"{'-'.join(map(str, list(kk)+['Radau']))}.npz")
        if fb['t'].shape != fr['t'].shape or np.max(np.abs(fb['t']-fr['t'])) > 1e-9:
            worst = max(worst, 1.)
            continue
        n = (fb['y'].shape[1]-3)//4
        sc = np.r_[np.tile(make_cell(1.5).upper_bounds, n), 1.]
        worst = max(worst, float(np.max(np.abs(fb['y'][:, :4*n+1]-fr['y'][:, :4*n+1])/sc)),
                    float(np.max(np.abs(fb['y_op']-fr['y_op'])[:4*N0+1]/np.r_[np.tile(make_cell(1.5).upper_bounds, N0), 1.])))
        disagree += int(rb['end_bands'] != rr['end_bands'])
    return {'pairs': pairs, 'max_normalized_path_difference': worst, 'band_disagreements': disagree}


def frac_ok(xs, need):
    xs = list(xs)
    return (len(xs) > 0 and sum(xs) >= need*len(xs)), sum(xs), len(xs)


def assess(rows):
    live = [r for r in rows if not r.get('skipped') and r['task'][-1] == 'BDF']
    sham = {key(r): r for r in live if r['task'][4] == 'sham'}
    per = {}
    for r in live:
        if r['task'][4] == 'sham':
            continue
        per[tuple(r['task'][1:6])] = {**fates(r, sham[key(r)]), 'f_N_after': r['f_N_after'], 'f_N_end': r['f_N_end'],
                                      'f_N_sham': sham[key(r)]['f_N_end']}
    def sel(arm, op, k):
        return {kk[1:3]: v for kk, v in per.items() if kk[0] == arm and kk[3] == op and kk[4] == k}
    def directional(arm, op, k, to, away):
        vs = [v for v in sel(arm, op, k).values() if v['sham_C'] > 0]
        return [v[f'C_to_{to}'] >= 1 and v[f'C_to_{away}'] == 0 for v in vs]
    items, detail = {}, {}
    for name, (opa, ta, aa), (opb, tb, ab) in (('R1_two_directional_removal', ('remove_G', 'G', 'N'), ('remove_N', 'N', 'G')),
                                                ('R2_two_directional_addition', ('add_N', 'G', 'N'), ('add_G', 'N', 'G'))):
        a = frac_ok(directional('identical', opa, 2, ta, aa), .75)
        b = frac_ok(directional('identical', opb, 2, tb, ab), .75)
        items[name] = bool(a[0] and b[0])
        detail[name] = {f'{opa}2': a[1:], f'{opb}2': b[1:]}
    r3 = [v['committed_changed'] == 0 for kk, v in per.items() if kk[3] in ('remove_G', 'add_N', 'remove_C')]
    items['R3_committed_safe_when_pool_rises'] = bool(r3) and all(r3)
    detail['R3'] = {'populations': len(r3), 'with_change': len(r3)-sum(r3)}
    r4 = []
    for op in ('remove_G', 'remove_N', 'add_N', 'add_G'):
        for v in sel('identical', op, 2).values():
            if None in (v['f_N_after'], v['f_N_end'], v['f_N_sham']):
                continue
            r4.append(abs(v['f_N_end']-v['f_N_sham']) < abs(v['f_N_after']-v['f_N_sham']))
    ok, s, n = frac_ok(r4, .75)
    items['R4_restoration'] = bool(ok)
    detail['R4'] = {'restored': s, 'evaluable': n}
    r5 = [len(v['C_end_bands']) <= 1 for kk, v in per.items() if kk[0] == 'identical']
    items['R5_symmetry'] = bool(r5) and all(r5)
    detail['R5'] = {'populations': len(r5), 'split': len(r5)-sum(r5)}
    r6 = []
    for op in ('remove_G', 'remove_N'):
        for v in sel('hetero', op, 2).values():
            if v['sham_C'] < 2:
                continue
            switched = sum(v[f'C_to_{b}'] for b in 'NGO')
            r6.append(0 < switched < v['sham_C'])
    ok, s, n = frac_ok(r6, .5)
    items['R6_graded_with_heterogeneity'] = bool(ok)
    detail['R6'] = {'partial': s, 'evaluable': n}
    r7 = [v['G_to_N'] >= 1 for v in sel('identical', 'remove_N', 4).values() if v['sham_G'] > 0]
    ok, s, n = frac_ok(r7, .5)
    items['R7_overshoot_into_committed'] = bool(ok)
    detail['R7'] = {'with_G_to_N': s, 'evaluable': n}
    table = {}
    for arm in ARMS:
        for op, k in OPS[1:]:
            vs = list(sel(arm, op, k).values())
            if not vs:
                continue
            table[f'{arm}-{op}{k}'] = {
                'populations': len(vs),
                **{f'total_{a}_to_{b}': sum(v[f'{a}_to_{b}'] for v in vs) for a in 'NGC' for b in 'NGCO' if a != b},
                'sham_C_total': sum(v['sham_C'] for v in vs), 'committed_changed': sum(v['committed_changed'] for v in vs),
                'mean_f_N_after': X.mean([v['f_N_after'] for v in vs]), 'mean_f_N_end': X.mean([v['f_N_end'] for v in vs]),
                'mean_f_N_sham': X.mean([v['f_N_sham'] for v in vs])}
    skipped = [r['task'] for r in rows if r.get('skipped')]
    return items, detail, table, skipped


def part_o(rows):
    rng = np.random.default_rng([SEED, 99])
    out = []
    for r in rows:
        t = r['task']
        if r.get('skipped') or t[4] != 'sham' or t[1] != 'identical' or t[-1] != 'BDF':
            continue
        G, N, b = np.asarray(r['end_G']), np.asarray(r['end_N']), np.asarray(r['end_bands'])
        ng = (b == 'N') | (b == 'G')
        meas = [X.rho(G*X.lognormal(rng, MEAS_CV, G.size), N*X.lognormal(rng, MEAS_CV, N.size)) for _ in range(MEAS_REPS)]
        out.append({'spread': t[2], 'pop': t[3], 'counts': {a: int(np.sum(b == a)) for a in 'NGCO'},
                    'rho_exact': X.rho(G, N), 'bound_all_classes': X.cluster_bound(G, N, b),
                    'bound_N_G_only': X.cluster_bound(G[ng], N[ng], b[ng]) if ng.sum() >= 2 and len(set(b[ng])) == 2 else None,
                    'measurement_mean_rho': X.mean(meas)})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--smoke', action='store_true')
    args = ap.parse_args()
    if not PROTOCOL.exists() and not args.smoke:
        sys.exit('register docs/progenitor_repair_protocol.json before running')
    global OUT
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    OUT = str(out)
    started = time.time()
    ts = tasks()
    if args.smoke:
        ts = [t for t in ts if t[3] in RADAU_POP_IDS[:1]]
    rows, failures = [], []
    with ProcessPoolExecutor(args.workers, initializer=worker_init, initargs=(str(out),)) as ex:
        futs = {ex.submit(run_task, t): t for t in ts}
        for i, f in enumerate(as_completed(futs), 1):
            try:
                rows.append(f.result())
            except Exception as e:
                failures.append({'task': list(futs[f]), 'error': repr(e)})
            if i % 100 == 0:
                print(f'{i}/{len(ts)} done, {len(failures)} failed', flush=True)
    write_json(out/'rows.json', rows)
    finish(out, rows, failures, len(ts), args.smoke, args.workers, started)


def finish(out, rows, failures, n_tasks, smoke, workers, started):
    global OUT
    OUT = str(out)
    complete = len(rows) == n_tasks and not failures
    live = [r for r in rows if not r.get('skipped')]
    sp = solver_pairs(rows)
    shams = [r for r in live if r['task'][4] == 'sham']
    sham_keep = all(r['op_bands'] == r['end_bands'] for r in shams)
    gates = {'complete': complete,
             'solver_path': sp['max_normalized_path_difference'] <= 1e-6, 'solver_bands': sp['band_disagreements'] == 0,
             'budget': max([r['budget_relative'] for r in rows], default=1.) <= 1e-9,
             'slack': max([r['physical_slack'] for r in rows], default=1.) <= 1e-9,
             'end_rate': max([r['end_rate'] for r in live], default=1.) <= 1e-6,
             'bands_constant_last_100': all(r['bands_constant_last_100'] for r in live),
             'shams_keep_bands': sham_keep}
    result = {'version': 'progenitor-repair-v1', 'smoke': smoke,
              'protocol_sha256': X.B.digest(PROTOCOL) if PROTOCOL.exists() else None,
              'tasks': n_tasks, 'failures': failures, 'gates': gates, 'qualified': all(gates.values()),
              'solver': sp, 'max_budget': max([r['budget_relative'] for r in rows], default=None),
              'max_slack': max([r['physical_slack'] for r in rows], default=None),
              'max_end_rate': max([r['end_rate'] for r in live], default=None),
              'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
              'platform': platform.platform(), 'workers': workers}
    if complete:
        items, detail, table, skipped = assess(rows)
        result.update({'items': items, 'item_detail': detail, 'operations': table, 'skipped': skipped,
                       'part_O': part_o(rows)})
    result['wall_seconds'] = time.time()-started
    write_json(out/'result.json', result)
    print('qualified', result['qualified'], 'failures', len(failures))


if __name__ == '__main__':
    main()
