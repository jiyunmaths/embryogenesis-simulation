"""Dose-duration map and ligand clamp under strong NANOG self-activation (dose-duration-clamp-v1).

One arm, g1_n3_L (Kag2 = 0.55, vsn2 = 3, Kaf = 10.388), the 16-cell shared pool, and the parent
states, boxes, clocks, integrators and segment-end sampling of exposure-threshold-v1. Two starts,
alternating_plus (8:8) and long_plus (5:11); the minus starts are exact permutations of these.

Part D (free pool): ERK activation x s for s in a grid and durations d in a grid; per-(start, s)
geometric bisection of the minimum duration; bisection of the critical dose s_crit at d = 600;
near-critical points below s_crit; fold continuation of the G-high group on the reduced two-group
steady-state system.

Part C (pool clamp, complete inhibition): the pool frozen at its own value from challenge onset
(own), clamped from t = 0 at a range of levels (map, alternating_plus), and at the two
compositions' pools for long_plus (swap); arithmetic bisection of the minimum duration.

Uncalibrated model units. Refuses to run until docs/dose_duration_clamp_protocol.json exists.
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
from benchmarks.stage_response import exposure_threshold as E
from embryo.reporting import write_json

PROTOCOL = B.ROOT/'docs/dose_duration_clamp_protocol.json'
V1 = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/exposure-threshold-v1')
ARM = E.ARM
EIGHT_EIGHT, FIVE_ELEVEN = 'alternating_plus', 'long_plus'
STARTS = (EIGHT_EIGHT, FIVE_ELEVEN)
S_GRID = (0., .25, .5, .6, .7, .75, .8, .85, .9, .95)
D_GRID = (.25, .5, 1, 2, 5, 10, 20, 50, 100, 200, 600)
D_HOLD = 600
RATIO, S_WIDTH, C_WIDTH, STEPS = 1.02, .002, .01, 8
DELTAS = (.003, .01, .03, .1)
F88, F511 = 0.0676149419748146, 0.09285577806780534  # BDF sham pools at t = 600 in exposure-threshold-v1
LEVELS = (.055, F88, .075, .08, .085, F511, .1, .11)
C_GRID = (.25, .5, .75, 1, 1.25, 1.5, 2, 3, 5)
STATIONARY_TOL = 1e-8
DS, S_TOL, DZ_MAX = .005, 5e-6, .05
RELAX, FOLLOW, SHAM_END = 600., 600., 1300.
REPLICATED = [('sham', 1., 0)]+[('inhibit', 0., d) for d in (.25, .5, 1, 2, 5)] \
    + [('inhibit', s, d) for s in (.25, .5) for d in (5, 20, 100)]


def c_configs():
    i88, i511 = LEVELS.index(F88), LEVELS.index(F511)
    return ([('own', p) for p in STARTS]+[(f'clamp{i}', EIGHT_EIGHT) for i in range(len(LEVELS))]
            + [(f'clamp{i88}', FIVE_ELEVEN), (f'clamp{i511}', FIVE_ELEVEN)])


def key(task):
    return '-'.join(map(str, task))


def part(task):
    return 'D' if task[0] == 'free' else 'C'


def sham_config(config):
    return 'free' if config in ('free', 'own') else config


def install():
    E.install()


# ---------------------------------------------------------------- tasks
def d_grid_tasks():
    tasks = []
    for p in STARTS:
        for m in B.METHODS:
            tasks.append(('free', p, 'sham', 1., 0, m))
            tasks += [('free', p, 'inhibit', s, d, m) for s in S_GRID for d in D_GRID]
    return tasks


def c_grid_tasks():
    tasks = []
    for config, p in c_configs():
        for m in B.METHODS:
            if config != 'own':
                tasks.append((config, p, 'sham', 1., 0, m))
            tasks += [(config, p, 'inhibit', 0., d, m) for d in C_GRID]
    return tasks


def v1_name(task):
    config, p, ch, s, d, m = task
    if ch == 'sham':
        return f'{ARM}-{p}-sham-0-{m}.npz'
    c = 'inhibit' if s == 0 else f'inhibit_s{s:g}'
    return f'{ARM}-{p}-{c}-{d}-{m}.npz'


def replication_tasks():
    return [('free', p, ch, s, d, m) for p in STARTS for m in B.METHODS for ch, s, d in REPLICATED]


# ---------------------------------------------------------------- dynamics
def integrate(model, y0, t0, t1, method, clamp=False):
    """exposure-threshold sampling (segment end always sampled); clamp freezes the pool row."""
    if not clamp:
        return E.integrate(model, y0, t0, t1, method)
    k = 4*B.N
    ts = np.r_[np.arange(t0, t1-1e-9, B.STEP), t1]
    def rhs(t, y):
        out = model.augmented_rhs(t, y)
        out[k] = 0.
        return out
    def jac(t, y):
        J = model.augmented_jacobian(t, y)
        J[k, :] = 0.
        return J
    sol = solve_ivp(rhs, (t0, t1), y0, t_eval=ts, method=method, jac=jac, **B.KW)
    if not sol.success or sol.t.size != ts.size:
        raise RuntimeError(f'integration failed: {sol.message}')
    return sol.t, sol.y.T


def segments(task, ref):
    config, _, ch, s, d, _ = task
    everywhere, after = config.startswith('clamp'), config == 'own'
    base = B.shared_model(ARM, ref)
    segs = [(0., RELAX, base, everywhere)]
    if ch == 'sham':
        segs.append((RELAX, SHAM_END, base, everywhere))
    else:
        mid = RELAX+d
        segs += [(RELAX, mid, B.shared_model(ARM, ref, s), everywhere or after),
                 (mid, mid+FOLLOW, base, everywhere or after)]
    return base, segs


def run_task(task):
    resource.setrlimit(resource.RLIMIT_AS, (6*2**30, 6*2**30))
    config, profile, ch, s, d, method = task
    ref = np.asarray(B.REF)
    started = time.monotonic()
    y0 = B.parent_state(profile, method)
    if config.startswith('clamp'):
        y0[4*B.N] = LEVELS[int(config[5:])]
    base, segs = segments(task, ref)
    times, states, ys = [], [], y0
    for k, (a, b, model, cl) in enumerate(segs):
        t, Y = integrate(model, ys, a, b, method, cl)
        times.append(t if k == 0 else t[1:])
        states.append(Y if k == 0 else Y[1:])
        ys = Y[-1]
    T, Y = np.concatenate(times), np.concatenate(states)
    k = 4*B.N
    scale = B.bounds(base, y0[k], 0.)
    phys = Y[:, :k+1]
    slack = max(0., float(np.max(-phys/scale)), float(np.max(phys/scale-1.)))
    budget, drift = 0., 0.
    for a, b, _, cl in segs:
        Ys = Y[(T >= a-1e-9) & (T <= b+1e-9)]
        if cl:
            drift = max(drift, float(np.max(np.abs(Ys[:, k]-Ys[0, k]))/abs(Ys[0, k])))
        else:
            bal = B.N*(Ys[:, k]-Ys[0, k])-((Ys[:, -2]-Ys[0, -2])-(Ys[:, -1]-Ys[0, -1]))
            budget = max(budget, float(np.max(np.abs(bal))/max(1., B.N*abs(Ys[0, k]))))
    at = lambda t: Y[int(np.argmin(np.abs(T-t)))]
    read = {'start': B.cell_summary(y0), 'relaxed': B.cell_summary(at(RELAX))}
    if ch != 'sham':
        ce, end = at(RELAX+d), at(RELAX+d+FOLLOW)
        read['challenge_end'] = B.cell_summary(ce)
        read['end'] = B.cell_summary(end)
        tail = Y[T >= RELAX+d+FOLLOW-100-1e-9]
        last = B.boxes(tail[-1][:k:4], tail[-1][1:k:4])
        read['tail_box_constant'] = bool(all(np.array_equal(B.boxes(r[:k:4], r[1:k:4]), last) for r in tail))
        read['challenge_end_time_sampled'] = bool(np.min(np.abs(T-(RELAX+d))) < 1e-9)
        follow = Y[T >= RELAX+d-1e-9]
        read['pool'] = {'onset': float(at(RELAX)[k]), 'challenge_end': float(ce[k]),
                        'follow_max': float(np.max(follow[:, k]))}
        hot, cl = segs[1][2], segs[1][3]
        f = hot.rhs(0., ce[:k+1])
        if cl:
            f[k] = 0.
        read['challenge_end_rate'] = float(np.max(np.abs(f)/scale))
    path = Path(B.OUT)/'cases'/f'{key(task)}.npz'
    np.savez_compressed(path, times=T, state=Y)
    return {'task': list(task), 'readouts': read, 'budget_relative_max': budget, 'clamp_drift_max': drift,
            'physical_box_slack': slack, 'seconds': time.monotonic()-started, 'saved_array_sha256': B.digest(path)}


# ---------------------------------------------------------------- refinement rules
class Search:
    """Fixed-rule bisection. 'geom' and 'arith' search a duration (p = 1 moves hi down); 's' searches the
    critical dose at the hold duration (p = 1 at dose x moves lo up)."""
    def __init__(self, name, template, lo, hi, rule):
        self.name, self.template, self.rule = name, template, rule
        self.lo, self.hi, self.initial, self.steps = lo, hi, [lo, hi], []

    def mid(self):
        return float(np.sqrt(self.lo*self.hi)) if self.rule == 'geom' else .5*(self.lo+self.hi)

    def done(self):
        if len(self.steps) >= STEPS:
            return True
        if self.rule == 'geom':
            return self.hi/self.lo <= RATIO
        return self.hi-self.lo <= (S_WIDTH if self.rule == 's' else C_WIDTH)

    def task(self, x, method='BDF'):
        return self.template(x, method)

    def update(self, x, p):
        self.steps.append({'x': x, 'p': p})
        if self.rule == 's':
            if p == 1:
                self.lo = x
            else:
                self.hi = x
        elif p == 1:
            self.hi = x
        else:
            self.lo = x

    def record(self):
        return {'name': list(self.name), 'rule': self.rule, 'initial': self.initial, 'final': [self.lo, self.hi],
                'steps': self.steps}


def interval(b):
    if b is None:
        return None
    return (b['lo'] if b['lo'] is not None else 0., b['hi'] if b['hi'] is not None else np.inf)


def closed(b):
    return b is not None and b['lo'] is not None and b['hi'] is not None


# ---------------------------------------------------------------- reduced continuation
def newton(f, J, z, tol=1e-13, iterations=50):
    """Plain Newton; diverging iterates near a fold are rejected (numpy overflow there is expected)."""
    z = np.array(z, dtype=float)
    with np.errstate(all='ignore'):
        for _ in range(iterations):
            r = f(z)
            if not np.isfinite(r).all():
                return None
            if np.max(np.abs(r)) < tol:
                break
            try:
                z = z-np.linalg.solve(J(z), r)
            except np.linalg.LinAlgError:
                return None
            if not np.isfinite(z).all():
                return None
        r = f(z)
    return z if np.isfinite(r).all() and np.max(np.abs(r)) <= 1e-10 else None


def follow(f, J, z, s, targets, scale, s_tol=S_TOL, dz_max=DZ_MAX):
    """Follow a steady-state branch of f(z, s) = 0 from (z, s) through targets, accepting a step only if
    Newton converges, the normalised change is <= dz_max and sign(det J) is unchanged. Returns
    (points, fold); fold is None if every target was reached."""
    sign = int(np.sign(np.linalg.det(J(z, s))))
    def accept(z0, s1):
        z1 = newton(lambda q: f(q, s1), lambda q: J(q, s1), z0)
        if z1 is None or np.max(np.abs(z1-z0)/scale) > dz_max or int(np.sign(np.linalg.det(J(z1, s1)))) != sign:
            return None
        return z1
    points = [(float(s), z.copy())]
    for target in targets:
        zn, h = accept(z, target), target-s
        while zn is None and abs(h) > s_tol:
            h /= 2
            zs = accept(z, s+h)
            if zs is not None:
                z, s = zs, s+h
                points.append((float(s), z.copy()))
                h = target-s
                zn = accept(z, target)
        if zn is None:
            probe = s+np.sign(target-s)*2*s_tol
            zp = newton(lambda q: f(q, probe), lambda q: J(q, probe), z)
            reason = ('no nearby solution' if zp is None else
                      'det sign change' if int(np.sign(np.linalg.det(J(zp, probe)))) != sign else 'step limit')
            return points, {'last_s': float(s), 'width_bound': 2*s_tol, 'next_target': float(target), 'reason': reason}
        z, s = zn, target
        points.append((float(s), z.copy()))
    return points, None


def reduced_rhs(model, z, nG, nN):
    cell, lig = model.cell, model.ligand
    prod = lambda n: lig['basal']+lig['vsf']*n**lig['z']/(lig['Kaf']**lig['z']+n**lig['z'])
    return np.r_[cell.rhs(z[:4], z[8]), cell.rhs(z[4:8], z[8]),
                 (nG*prod(z[1])+nN*prod(z[5]))/B.N-lig['kdf']*z[8]]


def reduced_jacobian(model, z, nG, nN):
    J = np.zeros((9, 9))
    for off, n in ((0, nG), (4, nN)):
        x = z[off:off+4]
        J[off:off+4, off:off+4] = model.cell.jacobian(x, z[8])
        J[off:off+4, 8] = model.cell.signal_derivative(x, z[8])
        J[8, off+1] = n*model.production_slope(x[1])/B.N
    J[8, 8] = -model.ligand['kdf']
    return J


def expand(z, groups):
    y = np.empty(4*B.N+1)
    cells = y[:4*B.N].reshape(B.N, 4)
    cells[groups == 1] = z[:4]
    cells[groups == -1] = z[4:8]
    y[4*B.N] = z[8]
    return y


def continuation(ref, out, profile):
    with np.load(out/'cases'/f"{key(('free', profile, 'sham', 1., 0, 'BDF'))}.npz") as f:
        T, Y = f['times'], f['state']
    y = Y[int(np.argmin(np.abs(T-RELAX)))]
    groups = B.boxes(y[:4*B.N:4], y[1:4*B.N:4])
    if (groups == 0).any():
        return {'error': 'cells outside both boxes at relaxation end'}
    nG, nN = int((groups == 1).sum()), int((groups == -1).sum())
    cells = y[:4*B.N].reshape(B.N, 4)
    cache = {}
    def model(s):
        if s not in cache:
            cache[s] = B.shared_model(ARM, ref, s)
        return cache[s]
    f = lambda z, s: reduced_rhs(model(s), z, nG, nN)
    J = lambda z, s: reduced_jacobian(model(s), z, nG, nN)
    lig = model(1.).ligand
    ub = model(1.).cell.upper_bounds
    scale = np.r_[ub, ub, (lig['basal']+lig['vsf']+.016)/lig['kdf']]
    z0 = newton(lambda q: f(q, 1.), lambda q: J(q, 1.), np.r_[cells[groups == 1].mean(0), cells[groups == -1].mean(0), y[4*B.N]])
    if z0 is None:
        return {'error': 'no steady state at s = 1 near the relaxed sham state'}
    targets = [round(1-DS*i, 10) for i in range(1, int(round(1/DS))+1)]
    pts, fold = follow(f, J, z0, 1., targets, scale)
    rows = []
    for s, z in pts:
        m = model(s)
        yz = expand(z, groups)
        rows.append({'s': s, 'state': z.tolist(), 'residual_full': float(np.max(np.abs(m.rhs(0., yz)))),
                     'reduced_max_real': float(np.max(np.linalg.eigvals(J(z, s)).real)),
                     'full_max_real': float(np.max(np.linalg.eigvals(m.jacobian(0., yz)).real))})
    return {'nG': nG, 'nN': nN, 'points': rows, 'fold': fold, 's_f': fold['last_s'] if fold else None,
            'max_residual': max(r['residual_full'] for r in rows),
            'full_unstable_before_fold': any(r['full_max_real'] > 1e-9 >= r['reduced_max_real'] for r in rows)}


# ---------------------------------------------------------------- assessment
def masks_from(idx):
    out = {}
    for t, r in idx.items():
        if t[2] == 'sham' and t[5] == 'BDF':
            s = r['readouts']
            out[(t[0], t[1])] = (np.array(s['start']['box']) == 1) & (np.array(s['relaxed']['box']) == 1)
    return out


def frac(row, masks):
    t = row['task']
    return E.start_fractions(row, masks[(sham_config(t[0]), t[1])])


def series(idx, masks, config, profile, s, method='BDF'):
    return {t[4]: frac(r, masks)[1] for t, r in idx.items()
            if t[:4] == (config, profile, 'inhibit', s) and t[5] == method}


def s_crit(hold):
    """lo = largest s with p = 1; hi = smallest larger s with p = 0 (s = 1 counts as p = 0)."""
    hold = {**hold, 1.: 0.}
    ones = [s for s, v in hold.items() if v == 1]
    if not ones:
        return {'lo': None, 'hi': min(hold)}
    lo = max(ones)
    return {'lo': lo, 'hi': min(s for s, v in hold.items() if s > lo and v == 0)}


def solver_metrics(idx, out, ref, subset):
    scale = S.arm_scale(ARM, ref)
    err, labels, pairs = 0., 0, 0
    for t, r in idx.items():
        o = t[:-1]+('Radau',)
        if t[-1] != 'BDF' or o not in idx or not subset(t):
            continue
        pairs += 1
        with np.load(out/'cases'/f'{key(t)}.npz') as a, np.load(out/'cases'/f'{key(o)}.npz') as b:
            err = max(err, float(np.max(np.abs(a['state'][:, :4*B.N+1]-b['state'][:, :4*B.N+1])/scale)))
        for k, v in r['readouts'].items():
            if isinstance(v, dict) and 'box' in v:
                labels += int(np.count_nonzero(np.not_equal(v['box'], idx[o]['readouts'][k]['box'])))
    return {'max_normalized_solver_path_error': err, 'solver_label_disagreements': labels, 'solver_pairs': pairs}


def d_metrics(idx, masks, near):
    out = {}
    for p in STARTS:
        svals = sorted({t[3] for t in idx if t[:3] == ('free', p, 'inhibit') and t[5] == 'BDF'})
        rows = {}
        for s in svals:
            ser = series(idx, masks, 'free', p, s)
            grid = {d: v for d, v in ser.items() if d in D_GRID}
            rows[str(s)] = {'s': s, 'p_by_d': {str(d): ser[d] for d in sorted(ser)},
                            'c_by_d': {str(d): frac(idx[('free', p, 'inhibit', s, d, 'BDF')], masks)[0] for d in sorted(ser)},
                            'grid_bracket': E.bracket(grid) if len(grid) == len(D_GRID) else None,
                            'refined_bracket': E.bracket(ser)}
        hold = {s: series(idx, masks, 'free', p, s)[D_HOLD] for s in svals if D_HOLD in series(idx, masks, 'free', p, s)}
        sc = s_crit(hold)
        row = idx.get(('free', p, 'inhibit', sc['hi'], D_HOLD, 'BDF')) if sc['hi'] is not None else None
        m = masks[('free', p)]
        persistent = bool(row is not None and np.all(np.array(row['readouts']['challenge_end']['box'])[m] == 1)
                          and row['readouts']['challenge_end_rate'] <= STATIONARY_TOL)
        hs = sorted(hold)
        out[p] = {'denominator': int(m.sum()), 'rows': rows, 'hold_p': {str(s): hold[s] for s in hs},
                  'hold_p_monotone': all(hold[a] >= hold[b] for a, b in zip(hs, hs[1:])),
                  's_crit': sc, 'hi_persistent': persistent, 'near_critical_s': near.get(p, [])}
    return out


def c_metrics(idx, masks):
    out = {}
    for config, p in c_configs():
        m = masks.get((sham_config(config), p))
        n = int(m.sum()) if m is not None else 0
        ser = series(idx, masks, config, p, 0.) if n else {}
        grid = {d: v for d, v in ser.items() if d in C_GRID}
        level = None if config == 'own' else LEVELS[int(config[5:])]
        out[f'{config}-{p}'] = {'config': config, 'profile': p, 'level': level, 'denominator': n,
                                'p_by_d': {str(d): ser[d] for d in sorted(ser)},
                                'grid_bracket': E.bracket(grid) if n and len(grid) == len(C_GRID) else None,
                                'refined_bracket': E.bracket(ser) if n else None}
    return out


def unresolved(idx, masks):
    n = 0
    for t, r in idx.items():
        if t[2] == 'inhibit':
            m = masks.get((sham_config(t[0]), t[1]))
            if m is not None and m.any():
                n += int(np.count_nonzero(np.array(r['readouts']['end']['box'])[m] == 0))
    return n


def all_or_none(idx, masks):
    for t, r in idx.items():
        if t[2] == 'inhibit':
            m = masks.get((sham_config(t[0]), t[1]))
            if m is not None and m.any():
                c, p = frac(r, masks)
                if c not in (0., 1.) or p not in (0., 1.):
                    return False
    return True


def interpret(dm, cm, cont, aon):
    mid = lambda b: .5*(b['lo']+b['hi'])
    gmid = lambda b: float(np.sqrt(b['lo']*b['hi']))
    out = {}
    out['D1_critical_dose_inside_grid'] = all(dm[p]['s_crit']['hi'] is not None and dm[p]['s_crit']['hi'] <= .95
                                              and dm[p]['hi_persistent'] for p in STARTS)
    mono = {}
    for p in STARTS:
        iv = [interval(dm[p]['rows'][str(s)]['refined_bracket']) for s in S_GRID if str(s) in dm[p]['rows']]
        mono[p] = all(not (iv[j][1] < iv[i][0]) for i in range(len(iv)) for j in range(i+1, len(iv)))
    out['D2_monotone_by_start'] = mono
    out['D2_monotone'] = all(mono.values())
    both = [s for s in S_GRID if str(s) in dm[EIGHT_EIGHT]['rows'] and str(s) in dm[FIVE_ELEVEN]['rows']
            and closed(dm[EIGHT_EIGHT]['rows'][str(s)]['refined_bracket'])
            and closed(dm[FIVE_ELEVEN]['rows'][str(s)]['refined_bracket'])]
    out['D3_closed_s'] = both
    out['D3_eight_eight_below_at_every_s'] = bool(both) and all(
        dm[EIGHT_EIGHT]['rows'][str(s)]['refined_bracket']['hi'] <= dm[FIVE_ELEVEN]['rows'][str(s)]['refined_bracket']['lo']
        for s in both)
    a, b = dm[EIGHT_EIGHT]['s_crit'], dm[FIVE_ELEVEN]['s_crit']
    out['s_crit_eight_eight_above'] = bool(closed(a) and closed(b) and a['lo'] >= b['hi'])
    d4, d5 = {}, {}
    for p in STARTS:
        sc, sf = dm[p]['s_crit'], cont.get(p, {}).get('s_f')
        if not closed(sc):
            d4[p] = {'class': 'no_s_crit'}
        else:
            m = mid(sc)
            cls = ('separatrix_limited' if sf is None else 'ghost_limited' if abs(m-sf) <= .005 else
                   'separatrix_limited' if m > sf+.005 else 'contradiction')
            d4[p] = {'class': cls, 's_crit_mid': m, 's_crit_width': sc['hi']-sc['lo'], 's_f': sf}
        pts = []
        for s in dm[p]['near_critical_s']:
            r = dm[p]['rows'].get(str(s))
            if r and closed(r['refined_bracket']) and closed(sc) and mid(sc)-s > 0:
                pts.append((mid(sc)-s, gmid(r['refined_bracket'])))
        slope = float(np.polyfit(np.log([x for x, _ in pts]), np.log([y for _, y in pts]), 1)[0]) if len(pts) >= 3 else None
        d5[p] = {'points': pts, 'slope': slope, 'in_range': slope is not None and -.65 <= slope <= -.35}
    out['D4'] = d4
    out['D4_ghost_limited_both'] = all(d4[p]['class'] == 'ghost_limited' for p in STARTS)
    out['D5'] = d5
    out['D5_slope_in_range_both'] = all(d5[p]['in_range'] for p in STARTS)
    out['all_or_none_every_path'] = aon
    # Part C
    mp = sorted((v for v in cm.values() if v['config'].startswith('clamp') and v['profile'] == EIGHT_EIGHT
                 and v['denominator'] > 0), key=lambda v: v['level'])
    iv = [interval(v['refined_bracket']) for v in mp]
    out['C1_levels_with_G_high'] = [v['level'] for v in mp]
    out['C1_monotone_in_F'] = bool(iv) and all(not (iv[j][1] < iv[i][0]) for i in range(len(iv)) for j in range(i+1, len(iv)))
    i88, i511 = LEVELS.index(F88), LEVELS.index(F511)
    m88, m511 = cm[f'clamp{i88}-{EIGHT_EIGHT}']['refined_bracket'], cm[f'clamp{i511}-{EIGHT_EIGHT}']['refined_bracket']
    f88, f511 = dm[EIGHT_EIGHT]['rows'].get(str(0.), {}).get('refined_bracket'), dm[FIVE_ELEVEN]['rows'].get(str(0.), {}).get('refined_bracket')
    c2 = {'map_F88': m88, 'map_F511': m511, 'free_8to8': f88, 'free_5to11': f511}
    if all(closed(x) for x in (m88, m511, f88, f511)):
        free_low = mid(f88) < mid(f511)
        order = m88['hi'] <= m511['lo'] if free_low else m511['hi'] <= m88['lo']
        ratio = (mid(m511)-mid(m88))/(mid(f511)-mid(f88))
        c2.update({'same_order_nonoverlap': bool(order), 'fraction_explained': ratio, 'holds': bool(order and ratio >= .8)})
    else:
        c2['holds'] = False
    out['C2'] = c2
    out['C2_static_level_account'] = c2['holds']
    c3 = {}
    for i in (i88, i511):
        s_, m_ = cm[f'clamp{i}-{FIVE_ELEVEN}']['refined_bracket'], cm[f'clamp{i}-{EIGHT_EIGHT}']['refined_bracket']
        c3[str(LEVELS[i])] = bool(closed(s_) and closed(m_) and max(s_['lo'], m_['lo']) <= min(s_['hi'], m_['hi']))
    out['C3'] = c3
    out['C3_swap_overlaps_both'] = all(c3.values())
    c4 = {}
    for p in STARTS:
        o, f = cm[f'own-{p}']['refined_bracket'], dm[p]['rows'].get(str(0.), {}).get('refined_bracket')
        if closed(o) and closed(f):
            c4[p] = {'nonoverlap': bool(o['hi'] <= f['lo'] or f['hi'] <= o['lo']),
                     'direction': 'clamp shorter' if mid(o) < mid(f) else 'clamp longer', 'own': o, 'free': f}
        else:
            c4[p] = {'nonoverlap': False, 'own': o, 'free': f}
    out['C4'] = c4
    out['C4_dynamic_feedback_some_start'] = any(v['nonoverlap'] for v in c4.values())
    return out


def replication(out, ref):
    scale = S.arm_scale(ARM, ref)
    worst, n = 0., 0
    for t in replication_tasks():
        with np.load(out/'cases'/f'{key(t)}.npz') as a, np.load(V1/'cases'/v1_name(t)) as b:
            if a['times'].shape != b['times'].shape or not np.array_equal(a['times'], b['times']):
                return {'compared': n, 'max_normalized_difference': None, 'note': f'clock mismatch {key(t)}'}
            worst = max(worst, float(np.max(np.abs(a['state'][:, :4*B.N+1]-b['state'][:, :4*B.N+1])/scale)))
        n += 1
    return {'compared': n, 'max_normalized_difference': worst}


def consistency(dm):
    v1 = json.loads((V1/'result.json').read_text())['refined_brackets']
    out = {}
    for p in STARTS:
        a, b = dm[p]['rows'].get(str(0.), {}).get('refined_bracket'), v1[p]
        out[p] = {'this': a, 'v1': b, 'overlap': bool(closed(a) and closed(b) and max(a['lo'], b['lo']) <= min(a['hi'], b['hi']))}
    return out


# ---------------------------------------------------------------- main
def main():
    global RELAX, FOLLOW, SHAM_END, S_GRID, D_GRID, D_HOLD, DELTAS, C_GRID, LEVELS
    ap = argparse.ArgumentParser()
    ap.add_argument('--output', required=True)
    ap.add_argument('--workers', type=int, default=2, choices=(1, 2))
    ap.add_argument('--smoke', action='store_true', help='code-path check only: short clocks, small grids')
    args = ap.parse_args()
    install()
    if args.smoke:
        RELAX, FOLLOW, SHAM_END = 10., 10., 20.
        S_GRID, D_GRID, D_HOLD, DELTAS = (0., .5, .9), (.5, 5, 50), 50, (.01,)
        C_GRID, LEVELS = (.5, 5), (F88, F511)
    elif not PROTOCOL.exists():
        raise SystemExit('register docs/dose_duration_clamp_protocol.json before running')
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=False)
    (out/'cases').mkdir()
    ref, _, _ = B.reference_state()
    write_json(out/'registration.json', {
        'protocol': json.loads(PROTOCOL.read_text()) if PROTOCOL.exists() else None, 'smoke': args.smoke,
        'arm': {'name': ARM, 'Kag2': L.arm_parameters(ARM)['Kag2'], 'vsn2': L.arm_parameters(ARM)['vsn2'],
                'Kaf_scale': L.kaf_scale(ARM)},
        'clocks': {'relax': RELAX, 'follow': FOLLOW, 'sham_end': SHAM_END},
        'grids': {'s': list(S_GRID), 'd': list(D_GRID), 'hold': D_HOLD, 'deltas': list(DELTAS), 'clamp_d': list(C_GRID),
                  'levels': list(LEVELS), 'c_configs': c_configs()},
        'runtime': {'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
                    'platform': platform.platform(), 'nice': os.nice(0),
                    'threads': {k: os.environ.get(k) for k in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS')}}})
    idx, failures, searches, near = {}, [], [], {}

    def run_batch(ex, tasks):
        tasks = [t for t in dict.fromkeys(tasks) if t not in idx]
        pend = {ex.submit(run_task, t): t for t in tasks}
        for f in as_completed(pend):
            t = pend[f]
            try:
                row = f.result()
                idx[tuple(row['task'])] = row
                write_json(out/'cases'/f"{key(row['task'])}.json", row)
            except Exception as exc:
                failures.append({'task': list(map(str, t)), 'part': part(t), 'error': repr(exc)})
        write_json(out/'progress.json', {'finished': len(idx), 'failed': len(failures), 'failures': failures})

    def run_searches(ex, group, masks):
        for _ in range(STEPS):
            todo = [(sr, sr.mid()) for sr in group if not sr.done()]
            if not todo:
                return
            run_batch(ex, [sr.task(x) for sr, x in todo])
            for sr, x in todo:
                row = idx.get(sr.task(x))
                if row is None:
                    sr.steps.append({'x': x, 'p': None, 'failed': True})
                    sr.steps += [{'x': None, 'p': None, 'abandoned': True}]*(STEPS-len(sr.steps))
                    continue
                sr.update(x, frac(row, masks)[1])

    with ProcessPoolExecutor(args.workers, initializer=B._init, initargs=(str(out), ref.tolist())) as ex:
        run_batch(ex, d_grid_tasks()+c_grid_tasks())
        bad = {f['part'] for f in failures}
        masks = masks_from(idx)
        phase_a = []
        if 'D' not in bad:
            for p in STARTS:
                if not masks[('free', p)].any():
                    continue
                for s in S_GRID:
                    b = E.bracket({d: frac(idx[('free', p, 'inhibit', s, d, 'BDF')], masks)[1] for d in D_GRID})
                    if closed(b):
                        phase_a.append(Search(('D', p, s), lambda x, m, p=p, s=s: ('free', p, 'inhibit', s, x, m),
                                              b['lo'], b['hi'], 'geom'))
                sc = s_crit({s: frac(idx[('free', p, 'inhibit', s, D_HOLD, 'BDF')], masks)[1] for s in S_GRID})
                if closed(sc):
                    phase_a.append(Search(('S', p), lambda x, m, p=p: ('free', p, 'inhibit', x, D_HOLD, m),
                                          sc['lo'], sc['hi'], 's'))
        if 'C' not in bad:
            for config, p in c_configs():
                mk = masks.get((sham_config(config), p))
                if mk is None or not mk.any():
                    continue
                b = E.bracket({d: frac(idx[(config, p, 'inhibit', 0., d, 'BDF')], masks)[1] for d in C_GRID})
                if closed(b):
                    phase_a.append(Search(('C', config, p), lambda x, m, c=config, p=p: (c, p, 'inhibit', 0., x, m),
                                          b['lo'], b['hi'], 'arith'))
        run_searches(ex, phase_a, masks)
        searches += phase_a
        phase_c = []
        for sr in phase_a:
            if sr.rule == 's':
                near[sr.name[1]] = [round(sr.lo-dl, 12) for dl in DELTAS if sr.lo-dl >= 0]
        run_batch(ex, [('free', p, 'inhibit', s, d, 'BDF') for p, ss in near.items() for s in ss for d in D_GRID])
        for p, ss in near.items():
            for s in ss:
                ser = {d: frac(idx[t], masks)[1] for d in D_GRID if (t := ('free', p, 'inhibit', s, d, 'BDF')) in idx}
                b = E.bracket(ser) if len(ser) == len(D_GRID) else None
                if closed(b):
                    phase_c.append(Search(('D', p, s), lambda x, m, p=p, s=s: ('free', p, 'inhibit', s, x, m),
                                          b['lo'], b['hi'], 'geom'))
        run_searches(ex, phase_c, masks)
        searches += phase_c
        ends = [sr.task(x, 'Radau') for sr in searches for x in (sr.lo, sr.hi) if not (sr.rule == 's' and x >= 1.)]
        run_batch(ex, ends)

    rows = sorted(idx.values(), key=lambda r: list(map(str, r['task'])))
    write_json(out/'cases.json', rows)
    bad = {f['part'] for f in failures}
    masks = masks_from(idx)
    report = {'failures': failures, 'searches': [sr.record() for sr in searches]}
    grid = d_grid_tasks()+c_grid_tasks()
    complete = {pt: pt not in bad and all(t in idx for t in grid if part(t) == pt) for pt in ('D', 'C')}
    cont = {p: continuation(ref, out, p) for p in STARTS} if complete['D'] else {}
    report['continuation'] = cont
    gates = {'D': {}, 'C': {}}
    for pt in ('D', 'C'):
        sub = [r for t, r in idx.items() if part(t) == pt]
        if not sub:
            gates[pt]['complete'] = False
            continue
        sm = solver_metrics(idx, out, ref, lambda t, pt=pt: part(t) == pt)
        report[f'solver_{pt}'] = sm
        report[f'max_budget_{pt}'] = max(r['budget_relative_max'] for r in sub)
        report[f'max_slack_{pt}'] = max(r['physical_box_slack'] for r in sub)
        gates[pt].update({'solver_path_error': sm['max_normalized_solver_path_error'] <= 1e-6,
                          'endpoint_label_agreement': sm['solver_label_disagreements'] == 0,
                          'ligand_budget': report[f'max_budget_{pt}'] <= 1e-9,
                          'physical_box': report[f'max_slack_{pt}'] <= 1e-9,
                          'challenge_end_sampled': all(r['readouts'].get('challenge_end_time_sampled', True) for r in sub),
                          'complete': complete[pt]})
    report['max_clamp_drift_C'] = max((r['clamp_drift_max'] for t, r in idx.items() if part(t) == 'C'), default=None)
    if report['max_clamp_drift_C'] is not None:
        gates['C']['clamp_constant'] = report['max_clamp_drift_C'] <= 1e-12
    if complete['D']:
        report['part_D'] = d_metrics(idx, masks, near)
        gates['D']['continuation'] = all('error' not in c and c['max_residual'] <= 1e-10 for c in cont.values())
        if args.smoke:
            report['replication'] = {'note': 'skipped in smoke (clocks differ)'}
            gates['D']['replication'] = True
            gates['D']['consistency'] = True
        else:
            rep = replication(out, ref)
            report['replication'] = rep
            gates['D']['replication'] = bool(rep['max_normalized_difference'] is not None and rep['compared'] == 48
                                             and rep['max_normalized_difference'] <= 1e-8)
            report['consistency'] = consistency(report['part_D'])
            gates['D']['consistency'] = all(v['overlap'] for v in report['consistency'].values())
    if complete['C']:
        report['part_C'] = c_metrics(idx, masks)
    if complete['D'] and complete['C']:
        report['unresolved_end_cells'] = unresolved(idx, masks)
        report['interpretation'] = interpret(report['part_D'], report['part_C'], cont, all_or_none(idx, masks))
    report['gates'] = gates
    report['qualified_D'] = bool(gates['D'] and all(gates['D'].values()) and 'D' not in bad)
    report['qualified_C'] = bool(gates['C'] and all(gates['C'].values()) and 'C' not in bad)
    report['qualified'] = report['qualified_D'] and report['qualified_C']
    write_json(out/'result.json', report)
    if args.smoke:  # gate values only: refinement counts or outcomes must not be seen before registration
        print('failed', len(failures), 'gates', gates)
    else:
        print('paths', len(idx), 'failed', len(failures), 'qualified_D', report['qualified_D'],
              'qualified_C', report['qualified_C'])


if __name__ == '__main__':
    main()
