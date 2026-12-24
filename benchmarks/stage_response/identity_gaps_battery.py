"""Identity-gaps battery (identity-gaps-battery-v1).

Chemistry-only tests of two open gaps in the g1_n3_L arm (Kag2 0.55, vsn2 3, rescaled Kaf) on the 16-cell
shared pool, from the identity-window-withdrawal-v1 parents (8:8 alternating_plus, 5:11 long_plus):

* T1  marker ordering at steady state under per-cell variation: ERK gain, transcriptional capacity (vsg and
      vsn scaled together) and two-axis capacity (vsg and vsn scaled independently).
* T2  marker ordering during relaxation from independently perturbed cells.
* T3  population composition after removing or adding committed cells (Saiz-type ablation/addition).
* T4  marker ordering under intrinsic chemical-Langevin noise.
* T5  marker ordering under independent multiplicative measurement noise (post-processing).

Uncalibrated model units. No cell type or box enters the right-hand side. Refuses to run until
docs/identity_gaps_battery_protocol.json exists.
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
from scipy.stats import spearmanr

from benchmarks.stage_response import heterogeneity_noise_corrected as C
from embryo.noise_formation import hill
from embryo.reporting import write_json

H, B, L = C.H, C.B, C.L
PROTOCOL = B.ROOT/'docs/identity_gaps_battery_protocol.json'
SEED = 20261123
STARTS = ('alternating_plus', 'long_plus')
START_ID = {'alternating_plus': 0, 'long_plus': 1}
N0 = 16
RELAX, T3_END, T2_END = 600., 1800., 600.
KW = dict(rtol=1e-12, atol=1e-14, max_step=1.)
STEP = 5.
TIE, TIE_ALT = 1e-9, 1e-6

T1_SOURCES = ('gain', 'capacity', 'two_axis')
T1_LEVELS = (.05, .10, .20)
DRAWS, RADAU_DRAWS = 16, 4
T2_CV = .10
T2_TIMES = (0., .5, 1., 2., 5., 10., 20., 50., 100., 300., 600.)
T3_CVS = (0., .10, .20)
T3_RADAU_DRAWS = 2
T3_OPS = {'alternating_plus': [('sham', 0), ('remove_N', 1), ('remove_N', 2), ('remove_N', 3), ('remove_N', 4),
                               ('remove_G', 2), ('remove_G', 4), ('add_N', 4), ('add_N', 8), ('add_G', 4),
                               ('add_G', 8)],
          'long_plus': [('sham', 0), ('remove_N', 4), ('remove_N', 6), ('remove_N', 8), ('remove_G', 2),
                        ('remove_G', 4), ('add_N', 4), ('add_N', 8), ('add_G', 4), ('add_G', 12)]}
OMEGAS = (1000., 300., 100.)
POPULATIONS = 16
DT = .0025
NOISE_SNAPSHOTS = (300., 600.)
MEAS_CVS = (.05, .10, .20, .40)
MEAS_REPS = 256
U_F = 0.02771410496791937
# Registered constants (design stage, from existing qualified states; see the protocol).
F_FOLD_FRACTION = 0.4216
OBS_LITTER_BAND = (-0.728, -0.393)
OBS_EMBRYO_RANGE = (-0.830, -0.287)
LNA_PRED = {'alternating_plus': -0.783, 'long_plus': -0.657}


# ---------------------------------------------------------------- model
def arm_params():
    return L.arm_parameters(H.ARM)


def make_cell(ref, gain=1., a=1., b=1.):
    p = dict(arm_params())
    for k in ('vsg1', 'vsg2'):
        p[k] *= a
    for k in ('vsn1', 'vsn2'):
        p[k] *= b
    return B.ReceptorVariantCircuit(p, 1., (ref[0], ref[1]), True, True, erk_scale=float(gain))


class Pool:
    """n cells (own objects) on one shared pool; state [cells (4n), F, production integral, loss integral]."""
    def __init__(self, cells, lig):
        self.cells, self.l, self.n = list(cells), dict(lig), len(cells)
        self.nv = 4*self.n+1

    def q(self, Nv):
        return self.l['basal']+self.l['vsf']*hill(np.asarray(Nv), self.l['Kaf'], self.l['z'])

    def dq(self, Nv):
        z, K = self.l['z'], self.l['Kaf']
        return self.l['vsf']*z*K**z*Nv**(z-1)/(K**z+Nv**z)**2

    def rhs(self, t, y):
        X, F = y[:4*self.n].reshape(self.n, 4), y[4*self.n]
        q = self.q(X[:, 1])
        return np.r_[np.concatenate([c.rhs(x, F) for c, x in zip(self.cells, X)]),
                     q.mean()-self.l['kdf']*F, q.sum(), self.n*self.l['kdf']*F]

    def physical_rhs(self, y):
        return self.rhs(0., np.r_[y[:self.nv], 0., 0.])[:self.nv]

    def jac(self, t, y):
        n, k = self.n, 4*self.n
        J = np.zeros((self.nv+2, self.nv+2))
        F = y[k]
        for i, c in enumerate(self.cells):
            x = y[4*i:4*i+4]
            J[4*i:4*i+4, 4*i:4*i+4] = c.jacobian(x, F)
            J[4*i:4*i+4, k] = c.signal_derivative(x, F)
            s = self.dq(x[1])
            J[k, 4*i+1] = s/n
            J[k+1, 4*i+1] = s
        J[k, k] = -self.l['kdf']
        J[k+2, k] = n*self.l['kdf']
        return J

    def scale(self):
        return np.r_[np.concatenate([c.upper_bounds for c in self.cells]), (self.l['basal']+self.l['vsf'])/self.l['kdf']]


def lig_params(ref):
    return H.arm_noise_parameters(ref)[1]


def integrate(model, y0, t0, t1, method, extra=()):
    ts = np.unique(np.r_[np.arange(t0, t1-1e-9, STEP), t1, [t for t in extra if t0 < t < t1]])
    sol = solve_ivp(model.rhs, (t0, t1), y0, t_eval=ts, method=method, jac=model.jac, **KW)
    if not sol.success or sol.t.size != ts.size:
        raise RuntimeError(f'integration failed: {sol.message}')
    return sol.t, sol.y.T


def lognormal(rng, cv, size):
    if cv == 0:
        return np.ones(size)
    s = np.sqrt(np.log(1+cv**2))
    return np.exp(s*rng.standard_normal(size)-s**2/2)


def draw_factors(source, level, start, draw):
    rng = np.random.default_rng([SEED, 1, T1_SOURCES.index(source), int(round(level*1000)), START_ID[start], draw])
    if source == 'gain':
        return lognormal(rng, level, N0), np.ones(N0), np.ones(N0)
    if source == 'capacity':
        c = lognormal(rng, level, N0)
        return np.ones(N0), c, c.copy()
    return np.ones(N0), lognormal(rng, level, N0), lognormal(rng, level, N0)


def t3_gains(cv, start, draw):
    return lognormal(np.random.default_rng([SEED, 3, int(round(cv*1000)), START_ID[start], draw]), cv, N0)


# ---------------------------------------------------------------- readouts
def collapse(v, tol):
    v = np.asarray(v, dtype=float)
    order = np.argsort(v, kind='stable')
    g = np.empty(v.size, dtype=int)
    k = 0
    g[order[0]] = 0
    for a, b in zip(order[:-1], order[1:]):
        if v[b]-v[a] > tol*max(abs(v[a]), abs(v[b]), 1e-14):  # relative tie tolerance
            k += 1
        g[b] = k
    return g


def rho(G, N, tol=TIE):
    a, b = collapse(G, tol), collapse(N, tol)
    if np.ptp(a) == 0 or np.ptp(b) == 0:
        return None
    return float(spearmanr(a, b).statistic)


def cluster_bound(G, N, box):
    """Expected Spearman rho if cells are ordered between box clusters but randomly within each cluster."""
    G, N, box = map(np.asarray, (G, N, box))
    n = G.size
    labels = sorted(set(box.tolist()))
    sizes = {c: int((box == c).sum()) for c in labels}
    def mean_ranks(v):
        out, off = {}, 0
        for c in sorted(labels, key=lambda c: v[box == c].mean()):
            out[c] = off+(sizes[c]+1)/2
            off += sizes[c]
        return out
    rG, rN, rb = mean_ranks(G), mean_ranks(N), (n+1)/2
    cov = sum(sizes[c]*(rG[c]-rb)*(rN[c]-rb) for c in labels)/n
    return float(cov/((n*n-1)/12))


def split(y, n):
    return y[:4*n:4], y[1:4*n:4]


def summary(y, n):
    G, N = split(y, n)
    box = B.boxes(G, N)
    return {'G': G.tolist(), 'N': N.tolist(), 'F': float(y[4*n]), 'box': box.tolist(),
            'rho': rho(G, N), 'rho_alt_tie': rho(G, N, TIE_ALT), 'bound': cluster_bound(G, N, box)}


def path_checks(model, T, Y, y0):
    k = 4*model.n
    sc = np.maximum(model.scale(), y0[:k+1])  # the box [0, max(upper bound, start)] is forward invariant
    phys = Y[:, :k+1]
    slack = max(0., float(np.max(-phys/sc)), float(np.max(phys/sc-1.)))
    bal = model.n*(Y[:, k]-y0[k])-(Y[:, k+1]-Y[:, k+2])
    budget = float(np.max(np.abs(bal))/max(1., model.n*abs(y0[k])))
    rate = float(np.max(np.abs(model.physical_rhs(Y[-1]))/model.scale()))
    return {'physical_slack': slack, 'budget_relative': budget, 'end_rate': rate}


def save(task, T, Y):
    path = Path(B.OUT)/'cases'/f"{'-'.join(map(str, task))}.npz"
    np.savez_compressed(path, times=T, state=Y)
    return B.digest(path)


# ---------------------------------------------------------------- tasks
def t1_tasks():
    return [('T1', s, lv, p, d, m) for s in T1_SOURCES for lv in T1_LEVELS for p in STARTS for d in range(DRAWS)
            for m in (('BDF', 'Radau') if d < RADAU_DRAWS else ('BDF',))]


def t2_tasks():
    return [('T2', p, d, m) for p in STARTS for d in range(DRAWS) for m in (('BDF', 'Radau') if d < RADAU_DRAWS else ('BDF',))]


def t3_tasks():
    out = []
    for p in STARTS:
        for op, k in T3_OPS[p]:
            for cv in T3_CVS:
                for d in range(1 if cv == 0 else DRAWS):
                    for m in (('BDF', 'Radau') if (cv == 0 or d < T3_RADAU_DRAWS) else ('BDF',)):
                        out.append(('T3', p, cv, d, op, k, m))
    return out


def t4_tasks():
    return [('T4', p, w) for p in STARTS for w in OMEGAS]


def run_t1(task):
    _, source, level, start, draw, method = task
    ref = np.asarray(B.REF)
    g, a, b = draw_factors(source, level, start, draw)
    model = Pool([make_cell(ref, g[i], a[i], b[i]) for i in range(N0)], lig_params(ref))
    y0 = B.parent_state(start, method)
    T, Y = integrate(model, y0, 0., RELAX, method, extra=(300.,))
    at = lambda t: Y[int(np.argmin(np.abs(T-t)))]
    p0 = summary(y0, N0)
    return {'task': list(task), 'factors': {'gain': g.tolist(), 'a': a.tolist(), 'b': b.tolist()},
            'start_box': p0['box'], 't300': summary(at(300.), N0), 't600': summary(Y[-1], N0),
            **path_checks(model, T, Y, y0), 'sha': save(task, T, Y)}


def t2_start(start, draw, method):
    y0 = B.parent_state(start, method).copy()
    rng = np.random.default_rng([SEED, 2, START_ID[start], draw])
    X = y0[:4*N0].reshape(N0, 4)
    f = lognormal(rng, T2_CV, (N0, 4))
    X[:, :3] *= f[:, :3]
    X[:, 3] = np.clip(X[:, 3]*f[:, 3], 0., 1.)
    y0[:4*N0] = X.ravel()
    return y0


def run_t2(task):
    _, start, draw, method = task
    ref = np.asarray(B.REF)
    model = Pool([make_cell(ref) for _ in range(N0)], lig_params(ref))
    y0 = t2_start(start, draw, method)
    T, Y = integrate(model, y0, 0., T2_END, method, extra=T2_TIMES)
    at = lambda t: Y[int(np.argmin(np.abs(T-t)))]
    snaps = {str(t): summary(at(t), N0) for t in T2_TIMES}
    return {'task': list(task), 'snapshots': snaps, **path_checks(model, T, Y, y0), 'sha': save(task, T, Y)}


def perturb(cells, X, F, op, k, ref):
    """Remove the k lowest-index cells of a box class, or add k cells at that class's mean relaxed state."""
    G, N = X[:, 0], X[:, 1]
    box = B.boxes(G, N)
    cls = 1 if op.endswith('_G') else -1
    members = np.flatnonzero(box == cls)
    keep = np.arange(len(cells))
    added = 0
    if op.startswith('remove'):
        if members.size < k:
            return None
        keep = np.setdiff1d(keep, members[:k])
    elif op.startswith('add'):
        if members.size == 0:
            return None
        added = k
    new_cells = [cells[i] for i in keep]+[make_cell(ref) for _ in range(added)]
    Xn = np.vstack([X[keep]]+([np.tile(X[members].mean(0), (added, 1))] if added else []))
    return new_cells, Xn, keep, box


def run_t3(task):
    _, start, cv, draw, op, k, method = task
    ref = np.asarray(B.REF)
    lig = lig_params(ref)
    g = t3_gains(cv, start, draw)
    cells = [make_cell(ref, gi) for gi in g]
    base = Pool(cells, lig)
    y0 = B.parent_state(start, method)
    T1_, Y1 = integrate(base, y0, 0., RELAX, method)
    rel = Y1[-1]
    X, F = rel[:4*N0].reshape(N0, 4), rel[4*N0]
    if op == 'sham':
        new_cells, Xn, keep, box = cells, X, np.arange(N0), B.boxes(X[:, 0], X[:, 1])
    else:
        pert = perturb(cells, X, F, op, k, ref)
        if pert is None:  # class too small after relaxation: recorded, excluded from items
            return {'task': list(task), 'skipped': True, 'relaxed_box': B.boxes(X[:, 0], X[:, 1]).tolist(),
                    **{k_: v for k_, v in path_checks(base, T1_, Y1, y0).items()}}
        new_cells, Xn, keep, box = pert
    model = Pool(new_cells, lig)
    y1 = np.r_[Xn.ravel(), F, 0., 0.]
    T2_, Y2 = integrate(model, y1, RELAX, T3_END, method, extra=(T3_END-100.,))
    n = model.n
    end, before = Y2[-1], Y2[int(np.argmin(np.abs(T2_-(T3_END-100.))))]
    Ge, Ne = split(end, n)
    be = B.boxes(Ge, Ne)
    bb = B.boxes(*split(before, n))
    orig_end = be[:keep.size]
    orig_rel = box[keep]
    checks = path_checks(model, T2_, Y2, y1)
    c1 = path_checks(base, T1_, Y1, y0)
    out = {'task': list(task), 'gains': g.tolist(), 'kept': keep.tolist(), 'relaxed_box': box.tolist(),
           'relaxed_F': float(F), 'n_after': n,
           'f_N_after_perturbation': float(np.mean(B.boxes(Xn[:, 0], Xn[:, 1]) == -1)),
           'end_box': be.tolist(), 'end_F': float(end[4*n]), 'f_N_end': float(np.mean(be == -1)),
           'orig_G_to_N': int(np.sum((orig_rel == 1) & (orig_end == -1))),
           'orig_N_to_G': int(np.sum((orig_rel == -1) & (orig_end == 1))),
           'orig_changed': int(np.sum(orig_rel != orig_end)),
           'orig_G_kept': int(np.sum((orig_rel == 1) & (orig_end == 1))),
           'orig_G_before': int(np.sum(orig_rel == 1)),
           'boxes_constant_last_100': bool(np.array_equal(be, bb)), 'end_unboxed': int(np.sum(be == 0)),
           'relax_checks': c1, **checks}
    out['physical_slack'] = max(checks['physical_slack'], c1['physical_slack'])
    out['budget_relative'] = max(checks['budget_relative'], c1['budget_relative'])
    np.savez_compressed(Path(B.OUT)/'cases'/f"{'-'.join(map(str, task))}.npz", t_relax=T1_, y_relax=Y1, t=T2_, y=Y2)
    return out


def run_t4(task):
    _, start, omega = task
    ref = np.asarray(B.REF)
    p, lig = H.arm_noise_parameters(ref)
    y0 = B.parent_state(start, 'BDF')
    x0 = np.broadcast_to(y0[:4*N0].reshape(N0, 4), (1, POPULATIONS, N0, 4)).copy()
    F0 = np.full((1, POPULATIONS), y0[4*N0])
    fine, coarse = H.NoisyPool(x0, F0, 1/omega, p, lig), H.NoisyPool(x0, F0, 1/omega, p, lig)
    rng = np.random.default_rng([SEED, 4, START_ID[start], int(omega)])
    steps = int(round(max(NOISE_SNAPSHOTS)/(2*DT)))
    snap_at = {int(round(t/(2*DT))): t for t in NOISE_SNAPSHOTS}
    snaps = {}
    for i in range(1, steps+1):
        xi = rng.standard_normal((2, 1, POPULATIONS, N0, 4))
        fine.step(DT, xi[0], 1.)
        fine.step(DT, xi[1], 1.)
        coarse.step(2*DT, (xi[0]+xi[1])/np.sqrt(2), 1.)
        if i in snap_at:
            t = snap_at[i]
            snaps[str(t)] = {lv: [{'G': pool.x[0, j, :, 0].tolist(), 'N': pool.x[0, j, :, 1].tolist(),
                                   'box': B.boxes(pool.x[0, j, :, 0], pool.x[0, j, :, 1]).tolist(),
                                   'rho': rho(pool.x[0, j, :, 0], pool.x[0, j, :, 1]),
                                   'bound': cluster_bound(pool.x[0, j, :, 0], pool.x[0, j, :, 1],
                                                          B.boxes(pool.x[0, j, :, 0], pool.x[0, j, :, 1]))}
                                  for j in range(POPULATIONS)]
                          for lv, pool in (('fine', fine), ('coarse', coarse))}
    clip = {lv: {'clips': int(pl.clips), 'updates': int(pl.updates), 'large_clips': int(pl.large_clips),
                 'by_component_G_N_R_E': pl.component_clips.tolist()} for lv, pl in (('fine', fine), ('coarse', coarse))}
    return {'task': list(task), 'snapshots': snaps, 'clipping': clip}


RUNNERS = {'T1': run_t1, 'T2': run_t2, 'T3': run_t3, 'T4': run_t4}


def run_task(task):
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    started = time.monotonic()
    row = RUNNERS[task[0]](task)
    row['seconds'] = time.monotonic()-started
    return row


def worker_init(out, ref):
    B._init(out, ref)
    C.configure()


# ---------------------------------------------------------------- assessment helpers
def mean(xs):
    xs = [x for x in xs if x is not None]
    return float(np.mean(xs)) if xs else None


def in_band(x, band):
    return x is not None and band[0] <= x <= band[1]


def solver_pairs(rows, out):
    """Max normalised |BDF - Radau| over common samples and box disagreements at the readouts."""
    by = {}
    for r in rows:
        t = r['task']
        by.setdefault(tuple(t[:-1]), {})[t[-1]] = r
    worst, disagree, pairs, mismatch = 0., 0, 0, 0
    for key, d in by.items():
        if not {'BDF', 'Radau'} <= set(d):
            continue
        pairs += 1
        fb = np.load(Path(out)/'cases'/f"{'-'.join(map(str, list(key)+['BDF']))}.npz")
        fr = np.load(Path(out)/'cases'/f"{'-'.join(map(str, list(key)+['Radau']))}.npz")
        for tk, yk in (('times', 'state'), ('t_relax', 'y_relax'), ('t', 'y')):
            if tk not in fb.files:
                continue
            tb, yb, tr, yr = fb[tk], fb[yk], fr[tk], fr[yk]
            if tb.shape != tr.shape or np.max(np.abs(tb-tr)) > 1e-9:
                mismatch += 1
                continue
            n = (yb.shape[1]-3)//4
            sc = np.r_[np.tile(make_cell(np.asarray(B.REF), 1., 1.2, 1.2).upper_bounds, n),
                       1.]  # generous common scale: capacity up to 1.2x; F normalised by 1
            worst = max(worst, float(np.max(np.abs(yb[:, :4*n+1]-yr[:, :4*n+1])/sc)))
        rb, rr = d['BDF'], d['Radau']
        if rb.get('skipped') or rr.get('skipped'):
            disagree += int(bool(rb.get('skipped')) != bool(rr.get('skipped')))
            continue
        for k in ('t600', 'end_box'):
            if k in rb:
                a = rb[k]['box'] if isinstance(rb[k], dict) else rb[k]
                b = rr[k]['box'] if isinstance(rr[k], dict) else rr[k]
                disagree += int(a != b)
        if 'snapshots' in rb:
            disagree += sum(int(rb['snapshots'][t]['box'] != rr['snapshots'][t]['box']) for t in rb['snapshots'])
    return {'pairs': pairs, 'max_normalized_path_difference': worst, 'box_disagreements': disagree,
            'time_grid_mismatches': mismatch}


def assess_t1(rows):
    bdf = [r for r in rows if r['task'][-1] == 'BDF']
    res = {}
    for s in T1_SOURCES:
        for lv in T1_LEVELS:
            for p in STARTS:
                rs = [r for r in bdf if r['task'][1] == s and r['task'][2] == lv and r['task'][3] == p]
                rhos = [r['t600']['rho'] for r in rs]
                res[f'{s}-{lv}-{p}'] = {
                    'mean_rho': mean(rhos), 'min_rho': min(x for x in rhos if x is not None) if any(x is not None for x in rhos) else None,
                    'max_rho': max(x for x in rhos if x is not None) if any(x is not None for x in rhos) else None,
                    'undefined': sum(x is None for x in rhos), 'mean_bound': mean([r['t600']['bound'] for r in rs]),
                    'boxes_kept': sum(r['t600']['box'] == r['start_box'] for r in rs), 'populations': len(rs),
                    'unboxed_cells': sum(int(np.sum(np.asarray(r['t600']['box']) == 0)) for r in rs),
                    'max_tie_shift': max((abs(r['t600']['rho']-r['t600']['rho_alt_tie']) for r in rs
                                          if r['t600']['rho'] is not None and r['t600']['rho_alt_tie'] is not None), default=0.),
                    'rho_change_300_600': max((abs(r['t600']['rho']-r['t300']['rho']) for r in rs
                                              if r['t600']['rho'] is not None and r['t300']['rho'] is not None), default=0.)}
    gain_exact = all(r['t600']['rho'] == -1. and r['t600']['box'] == r['start_box'] for r in bdf if r['task'][1] == 'gain')
    cap = all(res[f'capacity-{lv}-{p}']['mean_rho'] is not None and res[f'capacity-{lv}-{p}']['mean_rho'] <= -.95
              for lv in T1_LEVELS for p in STARTS)
    two = all(res[f'two_axis-{lv}-{p}']['mean_rho'] is not None and res[f'two_axis-{lv}-{p}']['mean_rho'] <= -.95
              for lv in (.05, .10) for p in STARTS)
    return res, {'T1g_gain_exact_inverse': gain_exact, 'T1c_capacity_inverse': cap, 'T1x_two_axis_inverse': two}


def assess_t2(rows):
    bdf = [r for r in rows if r['task'][-1] == 'BDF']
    res = {}
    for p in STARTS:
        rs = [r for r in bdf if r['task'][1] == p]
        curve = {t: mean([r['snapshots'][str(t)]['rho'] for r in rs]) for t in T2_TIMES}
        bound0 = mean([r['snapshots']['0.0']['bound'] for r in rs])
        first = next((t for t in T2_TIMES if curve[t] is not None and curve[t] <= -.95), None)
        res[p] = {'mean_rho_by_t': {str(t): v for t, v in curve.items()}, 'mean_bound_t0': bound0,
                  'first_t_mean_rho_le_-0.95': first,
                  'max_tie_shift_t_le_10': max((abs(r['snapshots'][str(t)]['rho']-r['snapshots'][str(t)]['rho_alt_tie'])
                                               for r in rs for t in T2_TIMES if t <= 10
                                               and r['snapshots'][str(t)]['rho'] is not None
                                               and r['snapshots'][str(t)]['rho_alt_tie'] is not None), default=0.)}
    t2a = all(res[p]['mean_rho_by_t']['0.0'] is not None and abs(res[p]['mean_rho_by_t']['0.0']-res[p]['mean_bound_t0']) <= .05
              for p in STARTS)
    t2b = all(res[p]['first_t_mean_rho_le_-0.95'] is not None and res[p]['first_t_mean_rho_le_-0.95'] <= 10 for p in STARTS)
    return res, {'T2a_start_at_cluster_bound': t2a, 'T2b_inverse_within_10': t2b}


def f_after(start, op, k):
    nG, nN = (8, 8) if start == 'alternating_plus' else (5, 11)
    if op == 'remove_N':
        nN -= k
    elif op == 'remove_G':
        nG -= k
    elif op == 'add_N':
        nN += k
    elif op == 'add_G':
        nG += k
    return nN/(nG+nN)


def vs_sham(r, sham):
    """Kept original cells: end box after the perturbation versus the matched sham's end box (same draw)."""
    s = np.asarray(sham[(r['task'][1], r['task'][2], r['task'][3])]['end_box'])[np.asarray(r['kept'])]
    e = np.asarray(r['end_box'])[:len(r['kept'])]
    return {'G_to_N': int(np.sum((s == 1) & (e == -1))), 'N_to_G': int(np.sum((s == -1) & (e == 1))),
            'changed': int(np.sum(s != e)), 'G_sham': int(np.sum(s == 1))}


def assess_t3(rows):
    bdf = [r for r in rows if r['task'][-1] == 'BDF' and not r.get('skipped')]
    res = {'skipped': [r['task'] for r in rows if r.get('skipped')]}
    sham = {(r['task'][1], r['task'][2], r['task'][3]): r for r in bdf if r['task'][4] == 'sham'}
    for p in STARTS:
        for op, k in T3_OPS[p]:
            for cv in T3_CVS:
                rs = [r for r in bdf if r['task'][1] == p and r['task'][2] == cv and r['task'][4] == op and r['task'][5] == k]
                vs = [vs_sham(r, sham) for r in rs]
                res[f'{p}-{op}{k}-cv{cv}'] = {
                    'populations': len(rs), 'f_after': f_after(p, op, k),
                    'mean_f_N_end': mean([r['f_N_end'] for r in rs]),
                    'f_N_end': [r['f_N_end'] for r in rs],
                    'G_to_N': [v['G_to_N'] for v in vs], 'N_to_G': [v['N_to_G'] for v in vs],
                    'G_before': [v['G_sham'] for v in vs],
                    'changed_total': sum(v['changed'] for v in vs),
                    'partial': sum(0 < v['G_to_N'] < v['G_sham'] for v in vs),
                    'end_unboxed': sum(r['end_unboxed'] for r in rs),
                    'raw_relaxed_to_end_changed': sum(r['orig_changed'] for r in rs)}
    margin = .01
    t3a = True
    for p in STARTS:
        for op, k in T3_OPS[p]:
            if op != 'remove_N':
                continue
            fa, r = f_after(p, op, k), res[f'{p}-{op}{k}-cv0.0']
            if fa > F_FOLD_FRACTION+margin:
                t3a &= r['G_to_N'] == [0] and r['changed_total'] == 0
            elif fa < F_FOLD_FRACTION-margin:
                t3a &= r['G_to_N'] == r['G_before'] and r['N_to_G'] == [0]
    below = [(p, op, k) for p in STARTS for op, k in T3_OPS[p] if op == 'remove_N' and f_after(p, op, k) < F_FOLD_FRACTION-margin]
    het = [res[f'{p}-{op}{k}-cv{cv}'] for p, op, k in below for cv in (.10, .20)]
    pops = sum(h['populations'] for h in het)
    partial = sum(h['partial'] for h in het)
    setpoint = sum(.40 <= f <= .60 for h in het for f in h['f_N_end'])
    t3b = pops > 0 and partial >= .75*pops
    t3b2 = pops > 0 and setpoint >= .75*pops
    def none_changed(prefix):
        return all(v['changed_total'] == 0 for key, v in res.items() if prefix in key and key != 'skipped')
    t3c = none_changed('-remove_G')
    t3d = none_changed('-add_N')
    t3e = True
    for p in STARTS:
        for op, k in T3_OPS[p]:
            if op == 'add_G' and f_after(p, op, k) < F_FOLD_FRACTION-margin:
                r = res[f'{p}-{op}{k}-cv0.0']
                t3e &= r['G_to_N'] == r['G_before']
    return res, {'T3a_identical_all_or_none_at_fold': t3a, 'T3b_heterogeneous_partial': t3b,
                 'T3s_setpoint_0.40_0.60': t3b2, 'T3c_G_removal_no_change': t3c, 'T3d_N_addition_no_change': t3d,
                 'T3e_G_addition_converts_identical': t3e,
                 'T3b_counts': {'populations': pops, 'partial': partial, 'setpoint': setpoint}}


def assess_t4(rows):
    res, gaps, large, eclip = {}, 0., 0, 0
    for r in rows:
        _, p, w = r['task']
        for t, s in r['snapshots'].items():
            mf = mean([q['rho'] for q in s['fine']])
            mc = mean([q['rho'] for q in s['coarse']])
            res[f'{p}-{int(w)}-t{t}'] = {'mean_rho': mf, 'mean_rho_coarse': mc,
                                          'rho': [q['rho'] for q in s['fine']], 'mean_bound': mean([q['bound'] for q in s['fine']]),
                                          'unboxed_cells': sum(int(np.sum(np.asarray(q['box']) == 0)) for q in s['fine']),
                                          'populations_with_start_composition': sum(
                                              int(np.sum(np.asarray(q['box']) == -1)) == (8 if p == 'alternating_plus' else 11)
                                              for q in s['fine'])}
            if mf is not None and mc is not None:
                gaps = max(gaps, abs(mf-mc))
        for lv in ('fine', 'coarse'):
            large += r['clipping'][lv]['large_clips']
            eclip += r['clipping'][lv]['by_component_G_N_R_E'][3]
    t4 = all(res[f'{p}-300-t600.0']['mean_rho'] is not None and abs(res[f'{p}-300-t600.0']['mean_rho']-LNA_PRED[p]) <= .08
             for p in STARTS)
    return res, {'max_fine_coarse_mean_rho_gap': gaps, 'large_clips': large, 'e_clips': eclip}, {'T4n_noise_matches_LNA': t4}


def measurement(rows3):
    """T5: independent multiplicative lognormal noise on G and N of the identical-cell relaxed states."""
    out = {}
    rng = np.random.default_rng([SEED, 5])
    for p in STARTS:
        r = next(x for x in rows3 if x['task'][1] == p and x['task'][2] == 0. and x['task'][4] == 'sham' and x['task'][-1] == 'BDF')
        f = np.load(Path(B.OUT)/'cases'/f"{'-'.join(map(str, r['task']))}.npz")
        y = f['y_relax'][-1]
        G, N = split(y, N0)
        box = B.boxes(G, N)
        out[p] = {'bound': cluster_bound(G, N, box), 'noise_free_rho': rho(G, N)}
        for m in MEAS_CVS:
            vals = [rho(G*lognormal(rng, m, N0), N*lognormal(rng, m, N0)) for _ in range(MEAS_REPS)]
            out[p][str(m)] = {'mean_rho': mean(vals), 'sd_rho': float(np.std([v for v in vals if v is not None]))}
    t5 = all(abs(out[p]['0.1']['mean_rho']-out[p]['bound']) <= .02 for p in STARTS)
    return out, {'T5m_measurement_at_bound': t5}


def band_items(t1, t4, t5):
    cands = {p: {'gain0.1': t1[f'gain-0.1-{p}']['mean_rho'], 'capacity0.1': t1[f'capacity-0.1-{p}']['mean_rho'],
                 'two_axis0.1': t1[f'two_axis-0.1-{p}']['mean_rho'], 'noise300': t4[f'{p}-300-t600.0']['mean_rho'],
                 'measurement0.1': t5[p]['0.1']['mean_rho']} for p in STARTS}
    none88 = not any(in_band(v, OBS_LITTER_BAND) for v in cands['alternating_plus'].values())
    both511 = in_band(cands['long_plus']['noise300'], OBS_LITTER_BAND) and in_band(cands['long_plus']['measurement0.1'], OBS_LITTER_BAND)
    return cands, {'T1band88_none_in_band': none88, 'T1band511_noise_and_measurement_in_band': both511}


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--smoke', action='store_true')
    ap.add_argument('--parts', default='T1,T2,T3,T4', help='smoke only')
    args = ap.parse_args()
    if not PROTOCOL.exists() and not args.smoke:
        sys.exit('register docs/identity_gaps_battery_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    started = time.time()
    C.configure()
    ref, _, _ = B.reference_state()
    global DRAWS, POPULATIONS, NOISE_SNAPSHOTS, T3_END, RELAX
    if args.smoke:
        DRAWS, POPULATIONS = 2, 2
    tasks = t4_tasks()+t3_tasks()+t1_tasks()+t2_tasks()
    if args.smoke:
        tasks = [t for t in tasks if (t[0] != 'T4' or t[2] == 300.) and t[0] in args.parts.split(',')]
    rows, failures = [], []
    with ProcessPoolExecutor(args.workers, initializer=worker_init, initargs=(str(out), ref.tolist())) as ex:
        futs = {ex.submit(run_task, t): t for t in tasks}
        for i, f in enumerate(as_completed(futs), 1):
            try:
                rows.append(f.result())
            except Exception as e:  # preserved as a failure
                failures.append({'task': list(futs[f]), 'error': repr(e)})
            if i % 50 == 0:
                print(f'{i}/{len(tasks)} done, {len(failures)} failed', flush=True)
    B._init(str(out), ref.tolist())
    write_json(out/'rows.json', rows)
    n_exp = {k: sum(t[0] == k for t in tasks) for k in RUNNERS}
    finish(out, rows, failures, n_exp, args.smoke, args.workers, started)


def finish(out, rows, failures, n_exp, smoke, workers, started):
    """Assess saved rows (B.OUT must point at out) and write result.json."""
    part = lambda k: [r for r in rows if r['task'][0] == k]
    complete = {k: n_exp[k] > 0 and len(part(k)) == n_exp[k] and not any(f['task'][0] == k for f in failures)
                for k in RUNNERS}
    det_check = lambda rs: {'max_physical_slack': max([r['physical_slack'] for r in rs], default=None),
                            'max_budget': max([r['budget_relative'] for r in rs], default=None),
                            'max_end_rate': max([r['end_rate'] for r in rs], default=None)}
    result = {'version': 'identity-gaps-battery-v1', 'protocol_sha256': B.digest(PROTOCOL) if PROTOCOL.exists() else None,
              'smoke': smoke,
              'tasks': n_exp, 'failures': failures, 'python': sys.version, 'numpy': np.__version__,
              'scipy': scipy.__version__, 'platform': platform.platform(), 'workers': workers}
    gates, items = {}, {}
    if complete['T1']:
        t1, it = assess_t1(part('T1'))
        sp = solver_pairs(part('T1'), out)
        dc = det_check(part('T1'))
        tie = max(v['max_tie_shift'] for v in t1.values())
        gates['T1'] = {'complete': True, 'solver_path': sp['max_normalized_path_difference'] <= 1e-6 and sp['time_grid_mismatches'] == 0,
                       'solver_boxes': sp['box_disagreements'] == 0, 'budget': dc['max_budget'] <= 1e-9,
                       'slack': dc['max_physical_slack'] <= 1e-9, 'stationary_600': dc['max_end_rate'] <= 1e-6,
                       'tie_sensitivity': tie <= .05}
        result.update({'T1': t1, 'T1_solver': sp, 'T1_checks': dc, 'T1_max_tie_shift': tie})
        items.update(it)
    if complete['T2']:
        t2, it = assess_t2(part('T2'))
        sp = solver_pairs(part('T2'), out)
        dc = det_check(part('T2'))
        tie = max(v['max_tie_shift_t_le_10'] for v in t2.values())
        gates['T2'] = {'complete': True, 'solver_path': sp['max_normalized_path_difference'] <= 1e-6 and sp['time_grid_mismatches'] == 0,
                       'solver_boxes': sp['box_disagreements'] == 0, 'budget': dc['max_budget'] <= 1e-9,
                       'slack': dc['max_physical_slack'] <= 1e-9, 'tie_sensitivity_t_le_10': tie <= .05}
        result.update({'T2': t2, 'T2_solver': sp, 'T2_checks': dc, 'T2_max_tie_shift': tie})
        items.update(it)
    if complete['T3']:
        t3, it = assess_t3(part('T3'))
        sp = solver_pairs(part('T3'), out)
        dc = det_check(part('T3'))
        settled = all(r['boxes_constant_last_100'] for r in part('T3') if not r.get('skipped'))
        cv0 = [r for r in part('T3') if r['task'][2] == 0. and r['task'][4] == 'sham' and r['task'][-1] == 'BDF']
        ident = all(r['relaxed_box'].count(-1) == (8 if r['task'][1] == 'alternating_plus' else 11) for r in cv0)
        gates['T3'] = {'complete': True, 'solver_path': sp['max_normalized_path_difference'] <= 1e-6 and sp['time_grid_mismatches'] == 0,
                       'solver_boxes': sp['box_disagreements'] == 0, 'budget': dc['max_budget'] <= 1e-9,
                       'slack': dc['max_physical_slack'] <= 1e-9, 'boxes_settled_last_100': settled,
                       'end_rate': dc['max_end_rate'] <= 1e-4, 'identical_relaxed_composition': ident}
        result.update({'T3': t3, 'T3_solver': sp, 'T3_checks': dc})
        items.update(it)
        t5, it5 = measurement(part('T3'))
        result['T5'] = t5
        items.update(it5)
    if complete['T4']:
        t4, g4, it = assess_t4(part('T4'))
        gates['T4'] = {'complete': True, 'fine_coarse': g4['max_fine_coarse_mean_rho_gap'] <= .05,
                       'clipping_near_zero_only': g4['large_clips'] == 0, 'no_E_clips': g4['e_clips'] == 0}
        result.update({'T4': t4, 'T4_checks': g4})
        items.update(it)
    if complete['T1'] and complete['T3'] and complete['T4']:
        cands, it = band_items(result['T1'], result['T4'], result['T5'])
        result['band_candidates'] = cands
        items.update(it)
    result['gates'] = gates
    result['qualified'] = {k: bool(gates.get(k)) and all(gates[k].values()) for k in RUNNERS}
    result['items'] = items
    result['wall_seconds'] = time.time()-started
    write_json(out/'result.json', result)
    print('qualified', result['qualified'], 'failures', len(failures))


if __name__ == '__main__':
    main()
