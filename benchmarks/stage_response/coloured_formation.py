"""coloured-formation-v1: does formation under slow (coloured) noise at Omega behave like white noise at Omega/kappa, and does linear filtering predict kappa?

noise-gain-settled-v1's circuit, start, gain vectors, noise stream, 60-unit noise window, tail to t = 600 and rest checks, imported unchanged.
White arms pass the stream's normals to high_both_progenitor.Batch.step exactly as noise_gain_map.integrate does (tested bitwise).
Coloured arms pass c*sqrt(dt)*eta with eta lasting_fates' Ornstein-Uhlenbeck process (correlation time tau), switched off with the noise at t = 60.
kappa-hat is read off a white Omega ladder by interpolation in log Omega.
Design: docs/coloured_formation_protocol_DRAFT.md; build choices: docs/coloured_formation_build_notes.md.

Modes:
  smoke        short run on the pilot seed; prints that each step ran and structural checks only
  feasibility  full-length runs on the pilot seed for the numerically hardest batches; prints gate values only
  run          refuses without the protocol or with changed inputs
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import resource
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy

from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import lasting_fates as LF
from benchmarks.stage_response import noise_gain_map as Q
from benchmarks.stage_response import noise_gain_settled as NS
from embryo.reporting import write_json

PROTOCOL = H.REPO/'docs/coloured_formation_protocol.json'
SETTLED_B = H.OUTROOT/'noise-gain-settled-v1/B'
REPLAY_TASK, REPLAY_SEED, REPLAY_HISTORIES = ('none', 100, .10), NS.SEEDS['B'], (0, 9, 47)
SEED, PILOT_SEED = 20261217, 20261216
KINETICS = Q.KINETICS
WHITE_OMEGAS = (12.5, 25, 50, 100, 200, 400)
COLOURED_OMEGAS = (25, 50, 100, 200, 400)
CVS = (0., .10)
TAU_C = LF.TAU_C                                  # 2.248 units: Nanog mRNA over protein half-life
TAU_ARM = (1.0, 5.0)                              # extra correlation times at (none, 200, 0.10)
TAUS = (TAU_ARM[0], TAU_C, TAU_ARM[1])
HISTORIES, REPLICATES, VECTORS = Q.HISTORIES, Q.REPLICATES, Q.VECTORS
NOISE_UNITS, TOTAL, CONTINUE_TO = Q.NOISE_UNITS, NS.TOTAL, NS.CONTINUE_TO
ETA_EVERY, ETA_CHECK_UNITS = LF.ETA_EVERY, 600    # the eta gate runs the same streams for 600 units (the batches use the first 60)
KAPPA_OMEGAS = (100, 200, 400)                    # coloured points summarised into kappa-hat
LIMITS = dict(M.LIMITS, null_share=.08, eta_variance=.02, eta_autocorrelation=.02, **NS.LIMITS)
LINES = dict(kappa_range=(1.5, 8.), kappa_lin_factor=1.5, both_100=.75, both_400=.25, kappa_agree=2., both_calibrated=.75)
FORECASTS = dict(F1=.80, F2=.70, F3=.45, F4=.35, F5=.70, F6=.50, F7=.55, F8=.75, F9=.50, F10=.55)


# ---------------------------------------------------------------- tasks
def tasks():
    """(kinetics, Omega, CV, noise, tau): 36 white, 30 coloured at TAU_C, then the 2-batch tau arm."""
    w = [(k, o, c, 'white', None) for k in KINETICS for o in WHITE_OMEGAS for c in CVS]
    col = [(k, o, c, 'coloured', TAU_C) for k in KINETICS for o in COLOURED_OMEGAS for c in CVS]
    return w+col+[('none', 200, .10, 'coloured', t) for t in TAU_ARM]


def name_of(task):
    k, o, c, noise, tau = task
    return f'{k}-O{o:g}-CV{c:.2f}-white' if noise == 'white' else f'{k}-O{o:g}-CV{c:.2f}-coloured-tau{tau:.3f}'


def c_match(tau):
    """Scale that makes a loss-rate-1 linear gene's stationary variance equal under white and coloured noise."""
    return math.sqrt((1+tau)/(2*tau))


def kappa_lin(rate, tau=TAU_C):
    """Coloured/white variance ratio of a linear mode decaying at `rate` (or growing at -rate): (1+tau)/(1+|rate|*tau)."""
    return (1+tau)/(1+abs(rate)*tau)


def slowest_rate(kinetics):
    """Largest real part of the one-cell Jacobian at the kinetics' homogeneous point near the published start (fixed pool)."""
    p, l = M.modify(M.factors(kinetics)); z = H.homogeneous_point(p, l, 0., np.r_[.96, 1.50, 3., .5, .0585])
    f = lambda y: H.drift(p, l, y[None, :], z['F'], 0., 1.)[0][0]
    return float(np.linalg.eigvals(H.numjac(f, z['state'])).real.max())


def kappa_lin_table(tau=TAU_C):
    return {k: kappa_lin(slowest_rate(k), tau) for k in KINETICS}


# ---------------------------------------------------------------- integrator
def integrate(kinetics, omega, gains, histories, seed, noise_units=NOISE_UNITS, total_units=TOTAL, noise='white', tau=TAU_C, capture=False):
    """noise_gain_map.integrate with an optional coloured input during the noise window. Returns (levels, cls, GN, times, states, eta_diag)."""
    if noise not in ('white', 'coloured'):
        raise ValueError(noise)
    histories = list(histories); n = len(histories); fac = M.factors(kinetics); start = M.start_point(); p, l = M.modify(fac); pub = H.params()
    coloured = noise == 'coloured'; a = LF.ou_factor(H.FINE, tau); b = math.sqrt(1-a*a); c = c_match(tau)
    with Q.system_size(omega):
        lev = [H.Batch(p, l, start['state'], start['F'], gains, np.zeros((n, H.N0)), dt, True) for dt in (H.FINE, 2*H.FINE)]
        gens = [[np.random.default_rng([seed, 7, h, cc]) for cc in range(H.N0)] for h in histories]
        eta = LF.eta_start(seed, histories) if coloured else None
        acc = LF.EtaStats(round(tau/(ETA_EVERY*H.FINE))) if coloured else None
        T = M.sample_times(noise_units, total_units); S = len(T); cls = np.full((2, S, n, H.N0), -1, np.int8); GN = np.empty((2, S, n, H.N0, 2), np.float32)
        st = np.empty((2, total_units, n, 4*H.N0+1)) if capture else None
        def record(s):
            for li in (0, 1):
                cls[li, s] = M.classes(pub, lev[li].x); GN[li, s] = lev[li].x[..., :2]
        record(0); tsamp = 1
        for u in range(total_units):
            mask = np.full(n, u < noise_units); z = fine = coarse = None
            if mask.any():
                z = np.empty((H.PER_UNIT, n, H.N0, 3))
                for hi in range(n):
                    for cc in range(H.N0):
                        z[:, hi, cc] = gens[hi][cc].standard_normal((H.PER_UNIT, 3))
                if coloured:
                    fine, coarse, eta, used = LF.coloured_inputs(eta, z, a, b, c)
                    for e in used[::ETA_EVERY]:
                        acc.add(e)
            for k in range(H.PER_UNIT):
                if coloured and z is not None:
                    lev[0].step(u+k*H.FINE, 'abrupt', fine[k], mask)
                    if k % 2 == 1:
                        lev[1].step(u+(k-1)*H.FINE, 'abrupt', coarse[k//2], mask)
                else:
                    lev[0].step(u+k*H.FINE, 'abrupt', None if z is None else z[k], mask)
                    if k % 2 == 1:
                        lev[1].step(u+(k-1)*H.FINE, 'abrupt', None if z is None else (z[k-1]+z[k])/np.sqrt(2.), mask)
                if u < noise_units and (k+1) % M.SAMPLE_EVERY == 0:
                    record(tsamp); tsamp += 1
            if capture:
                for li in (0, 1):
                    st[li, u] = np.concatenate([lev[li].x.reshape(n, -1), lev[li].F[:, None]], axis=1)
            if u >= noise_units:
                record(tsamp); tsamp += 1
        if tsamp != S:
            raise RuntimeError('sample count')
    return lev, cls, GN, T, st, (acc.result(tau) if acc is not None and acc.c2 else None)


def run_batch(task, out_dir=None, seed=SEED, noise_units=NOISE_UNITS, total_units=TOTAL, histories=None, to=CONTINUE_TO):
    """noise_gain_map.run_batch rows plus noise_gain_settled's rest checks and 300-unit rebasing, for either noise."""
    kinetics, omega, cv, noise, tau = task; histories = list(range(HISTORIES)) if histories is None else list(histories)
    started = time.monotonic(); gains = Q.gain_matrix(cv, seed, histories)
    lev, cls, GN, T, st, diag = integrate(kinetics, omega, gains, histories, seed, noise_units, total_units, noise, TAU_C if tau is None else tau, capture=True)
    nend = int(np.flatnonzero(T == noise_units)[0]); scale = M.scale_bounds(M.factors(kinetics)); rows = []
    for li, bt in enumerate(lev):
        end = cls[li, -1]
        rows.append(dict(level=li, end_cls=end.tolist(), noise_end_cls=cls[li, nend].tolist(), end_G=bt.x[..., 0].tolist(), end_N=bt.x[..., 1].tolist(),
                         constant_tail=bool(total_units < noise_units+101 or (cls[li, -101:] == end[None]).all()), budget=float(bt.max_budget.max()),
                         hit_fraction=float((bt.hits/np.maximum(bt.cell_steps, 1)).max()), projection_rate=float((bt.correction/(H.N0*total_units*scale)).max())))
    row = dict(task=list(task), histories=histories, noise=True, units=total_units, noise_units=noise_units, gains=gains.tolist(), levels=rows, eta=diag)
    row['seconds'] = time.monotonic()-started; t1 = time.monotonic()
    row['settle'] = NS.settle(kinetics, st[:, -1], gains, [lv['end_cls'] for lv in rows], to=to, t0=total_units)
    for lv in rows:
        lv['hit_fraction'] *= NS.rebase(total_units); lv['projection_rate'] *= NS.rebase(total_units)
    row['settle_seconds'] = time.monotonic()-t1
    if out_dir is not None:
        path = Path(out_dir)/'cases'/f'{name_of(task)}.npz'
        np.savez_compressed(path, cls=cls, GN=GN, times=T, histories=np.array(histories), gains=gains)
        row.update(file=f'cases/{path.name}', sha=M.sha(path))
    return row


def eta_check(seed, tau, histories=None, window=NOISE_UNITS, units=ETA_CHECK_UNITS):
    """The coloured stream of a seed and tau run alone for `units` units: eta statistics over all of them (gated) and over the noise window (must equal the batches')."""
    histories = list(range(HISTORIES)) if histories is None else list(histories); n = len(histories)
    a = LF.ou_factor(H.FINE, tau); b = math.sqrt(1-a*a); c = c_match(tau)
    gens = [[np.random.default_rng([seed, 7, h, cc]) for cc in range(H.N0)] for h in histories]
    eta = LF.eta_start(seed, histories); acc = LF.EtaStats(round(tau/(ETA_EVERY*H.FINE))); win = None
    for u in range(units):
        z = np.empty((H.PER_UNIT, n, H.N0, 3))
        for hi in range(n):
            for cc in range(H.N0):
                z[:, hi, cc] = gens[hi][cc].standard_normal((H.PER_UNIT, 3))
        _, _, eta, used = LF.coloured_inputs(eta, z, a, b, c)
        for e in used[::ETA_EVERY]:
            acc.add(e)
        if u+1 == window:
            win = acc.result(tau)
    return dict(tau=tau, full=acc.result(tau), window=win, units=units)


def replay(histories=REPLAY_HISTORIES):
    """noise-gain-settled-v1 Part B's (none, 100, 0.10) batch, its seed: saved classes, levels, gains and times reproduced bitwise to t = 600."""
    h = list(histories)
    with np.load(SETTLED_B/'cases'/f'{Q.name_of(REPLAY_TASK)}.npz') as f:
        old = dict(cls=f['cls'][:, :, h], GN=f['GN'][:, :, h], times=f['times'], gains=f['gains'][h])
    gains = Q.gain_matrix(REPLAY_TASK[2], REPLAY_SEED, h)
    _, cls, GN, T, _, _ = integrate(REPLAY_TASK[0], REPLAY_TASK[1], gains, h, REPLAY_SEED, NOISE_UNITS, TOTAL, 'white')
    return dict(times=bool(np.array_equal(T, old['times'])), classes=bool(np.array_equal(cls, old['cls'])), levels=bool(np.array_equal(GN, old['GN'])),
                gains=bool(np.array_equal(gains, old['gains'])))


# ---------------------------------------------------------------- kappa-hat
def kappa_hat(omega_c, y_c, ladder):
    """kappa-hat = omega_c / omega_w, where the white readout ladder {omega: y} reaches y_c, interpolated linearly in log omega.
    The ladder must be monotone (ties allowed) with at least two distinct values, else 'undefined'. A y_c outside the ladder's range,
    or equal to an extreme the ladder holds at more than one point, is 'censored' with a bound on kappa-hat."""
    om = sorted(ladder); y = [ladder[o] for o in om]
    if y_c is None or any(v is None for v in y) or len(set(y)) < 2:
        return dict(status='undefined', value=None)
    d = np.diff(y)
    if not ((d >= 0).all() or (d <= 0).all()):
        return dict(status='undefined', value=None)
    up = y[-1] > y[0]; lo, hi = min(y), max(y)
    if y_c < lo or y_c > hi or ((y_c == lo) and y.count(lo) > 1) or ((y_c == hi) and y.count(hi) > 1):
        weak = (y_c >= hi) if up else (y_c <= lo)                    # beyond the high-Omega end: omega_w at least the top of the ladder
        return dict(status='censored', value=None, bound=('<=', omega_c/om[-1]) if weak else ('>=', omega_c/om[0]))
    for i in range(len(om)-1):
        a, b = y[i], y[i+1]
        if a != b and min(a, b) <= y_c <= max(a, b):
            lw = math.log(om[i])+(y_c-a)/(b-a)*(math.log(om[i+1])-math.log(om[i]))
            return dict(status='ok', value=omega_c/math.exp(lw), bracket=[om[i], om[i+1]])
    return dict(status='undefined', value=None)


def kappa_hat_loop(omega_c, y_c, ladder):
    """Second implementation: scan every adjacent pair from the low-Omega end in plain Python; returns the value or None."""
    om = sorted(ladder); y = [ladder[o] for o in om]
    if y_c is None or None in y or len(set(y)) < 2:
        return None
    inc = all(y[i] <= y[i+1] for i in range(len(y)-1)); dec = all(y[i] >= y[i+1] for i in range(len(y)-1))
    if not (inc or dec):
        return None
    for ext in (min(y), max(y)):
        if y_c == ext and y.count(ext) > 1:
            return None
    best = None
    for i in range(len(y)-1):
        a, b = y[i], y[i+1]
        if a == b:
            continue
        t = (y_c-a)/(b-a)
        if 0. <= t <= 1.:
            best = omega_c/(om[i]**(1-t)*om[i+1]**t); break
    return best


def geometric_mean(values, need):
    v = [x for x in values if x is not None]
    return float(math.exp(sum(math.log(x) for x in v)/len(v))) if len(v) >= need else None


# ---------------------------------------------------------------- readouts and items
def describe_all(cases, li):
    return {t: Q.describe(cases(t), li) for t in tasks()}


def kappa_tables(D):
    """kappa-hat per (kinetics, Omega_c) from S at CV 0.10, from 'both' at CV 0 (published only) and from N share at CV 0 (reported); tau arm from S."""
    out = dict(S={}, both={}, n_share={}, tau={})
    for k in KINETICS:
        lad = {o: D[(k, o, .10, 'white', None)]['S'] for o in WHITE_OMEGAS}
        out['S'][k] = {o: kappa_hat(o, D[(k, o, .10, 'coloured', TAU_C)]['S'], lad) for o in COLOURED_OMEGAS}
        lad = {o: D[(k, o, 0., 'white', None)]['n_share'] for o in WHITE_OMEGAS}
        out['n_share'][k] = {o: kappa_hat(o, D[(k, o, 0., 'coloured', TAU_C)]['n_share'], lad) for o in COLOURED_OMEGAS}
    lad = {o: D[('none', o, 0., 'white', None)]['both'] for o in WHITE_OMEGAS}
    out['both']['none'] = {o: kappa_hat(o, D[('none', o, 0., 'coloured', TAU_C)]['both'], lad) for o in COLOURED_OMEGAS}
    lad = {o: D[('none', o, .10, 'white', None)]['S'] for o in WHITE_OMEGAS}
    out['tau'] = {tau: kappa_hat(200, D[('none', 200, .10, 'coloured', tau)]['S'], lad) for tau in TAUS}
    out['kappa_S'] = {k: geometric_mean([out['S'][k][o]['value'] for o in KAPPA_OMEGAS], 2) for k in KINETICS}
    out['kappa_both'] = geometric_mean([out['both']['none'][o]['value'] for o in KAPPA_OMEGAS], 1)
    return out


def items(D, K, klin):
    L = LINES; S = lambda k, o, noise, cv=.10: D[(k, o, cv, noise, TAU_C if noise == 'coloured' else None)]['S']
    both = lambda k, o, cv: D[(k, o, cv, 'coloured', TAU_C)]['both']
    lt = lambda x, y: x is not None and y is not None and x < y
    ks = K['kappa_S']; lo, hi = L['kappa_range']; f = L['kappa_lin_factor']
    F1 = sum(all(lt(S(k, o, 'coloured'), S(k, o, 'white')) for o in KAPPA_OMEGAS) for k in KINETICS) >= 2
    F2 = sum(ks[k] is not None and lo <= ks[k] <= hi for k in KINETICS) >= 2
    F3 = sum(ks[k] is not None and klin[k]/f <= ks[k] <= klin[k]*f for k in KINETICS) >= 2
    F4 = all(ks[k] is not None for k in KINETICS) and ks['kin2x0.5'] < ks['none'] and ks['kin2x0.5'] < ks['vsn1x2']
    F7 = ks['none'] is not None and K['kappa_both'] is not None and 1/L['kappa_agree'] <= ks['none']/K['kappa_both'] <= L['kappa_agree']
    F8 = all(both(k, o, .10) >= L['both_calibrated'] for k in KINETICS for o in (25, 50))
    F9 = all(all(lt(S(k, a, 'coloured'), S(k, b, 'coloured')) for a, b in zip(COLOURED_OMEGAS, COLOURED_OMEGAS[1:])) for k in KINETICS)
    tv = [K['tau'][t]['value'] for t in TAUS]; F10 = all(v is not None for v in tv) and tv[0] < tv[1] < tv[2]
    out = dict(F1=F1, F2=F2, F3=F3, F4=F4, F5=both('none', 100, 0.) >= L['both_100'], F6=both('none', 400, 0.) >= L['both_400'], F7=F7, F8=F8, F9=F9, F10=F10)
    return {k: bool(v) for k, v in out.items()}


def brier(outcomes, forecasts=FORECASTS):
    return float(np.mean([(forecasts[k]-float(outcomes[k]))**2 for k in forecasts]))


# ---------------------------------------------------------------- checks
def gates(rows, refs, start, rep=None, etas=(), full=True):
    lv = [v for r in rows for v in r['levels']]; L = LIMITS; fc = M.fine_coarse(rows, None); white = [v for r in rows if r['task'][3] == 'white' for v in r['levels']]
    g = dict(start_residual=start['residual'] <= L['start_residual'], start_stable=start['antisymmetric_max_real'] < 0 and start['homogeneous_max_real'] < 0,
             start_coexpressing=int(M.classes(H.params(), np.array([start['state']]))[0]) == 2, budget=max(v['budget'] for v in lv) <= L['budget'],
             projection_hits=bool(white) and max(v['hit_fraction'] for v in white) <= L['projection_hit_fraction'],
             projection_rate=max(v['projection_rate'] for v in lv) <= L['normalized_projection_rate'], constant_tail=all(v['constant_tail'] for v in lv),
             fine_coarse_end=fc['end'] <= L['fine_coarse_band_fraction'], fine_coarse_noise_end=fc['noise_end'] <= L['fine_coarse_band_fraction'],
             fine_coarse_mean_GN=fc['mean_GN'] <= L['fine_coarse_mean_GN'])
    nulls = {name_of(tuple(r['task'])): [Q.gain_share(v['end_cls']) for v in r['levels']] for r in rows if r['task'][2] == 0. and len(r['histories']) == HISTORIES}
    if nulls:
        g['null_share'] = all(s is None or abs(s) <= L['null_share'] for q in nulls.values() for s in q)
    blocks_ok = True
    for r in rows:
        G = np.array(r['gains']).reshape(-1, REPLICATES, H.N0)
        blocks_ok &= bool((G == G[:, :1]).all()) and (r['task'][2] == 0. or len({tuple(q[0]) for q in G}) == len(G))
    g['replicate_gains'] = blocks_ok; g['normals_shared'] = Q.normals_shared(rows)
    rg, rv = NS.rest_gates(rows); g.update({k: bool(x) for k, x in rg.items()})
    hits = lambda kind: max([v['hit_fraction'] for r in rows if r['task'][3] == kind for v in r['levels']], default=None)
    values = dict(fc, budget=max(v['budget'] for v in lv), hit_fraction=hits('white'), hit_fraction_coloured=hits('coloured'),
                  projection_rate=max(v['projection_rate'] for v in lv), null_share=nulls, **rv)
    if etas:
        g['eta'] = all(abs(e['full']['variance']-1) <= L['eta_variance'] and e['full']['autocorrelation'] is not None
                       and abs(e['full']['autocorrelation']-e['full']['expected']) <= L['eta_autocorrelation'] for e in etas)
        by_tau = {e['tau']: e['window'] for e in etas}
        g['eta_prefix'] = all(r['eta'] is not None and r['task'][4] in by_tau and r['eta'] == by_tau[r['task'][4]] for r in rows if r['task'][3] == 'coloured')
        values['eta'] = {f"{e['tau']:.3f}": [e['full']['variance'], e['full']['autocorrelation'], e['full']['expected']] for e in etas}
    if full:
        g['complete'] = (sorted(map(name_of, (tuple(r['task']) for r in rows))) == sorted(map(name_of, tasks())) and all(len(r['histories']) == HISTORIES for r in rows)
                         and len(refs) == len(Q.REFERENCES) and rep is not None and sorted(e['tau'] for e in etas) == sorted(TAUS))
    if rep is not None:
        g['replay_identity'] = all(rep.values())
    if refs:
        g['reference_endpoint'] = all(max(r['em_endpoint']) <= L['reference_endpoint'] and all(r['end_classes_equal']) for r in refs)
        g['reference_class_agreement'] = all(min(r['class_agreement']) >= L['reference_class_agreement'] for r in refs)
        g['reference_order'] = all(r['order_ratio'] is None or L['reference_order'][0] <= r['order_ratio'] <= L['reference_order'][1] for r in refs)
        g['reference_solver'] = all(r['solver_difference'] <= L['reference_solver'] and all(r['success'].values()) for r in refs)
        values.update(reference_endpoint=max(max(r['em_endpoint']) for r in refs), reference_class_agreement=min(min(r['class_agreement']) for r in refs),
                      reference_order=[r['order_ratio'] for r in refs], reference_solver=max(r['solver_difference'] for r in refs))
    return {k: bool(v) for k, v in g.items()}, values


# ---------------------------------------------------------------- assembly
class Cases:
    def __init__(self, out):
        self.out, self.cache = Path(out), {}

    def __call__(self, task):
        if task not in self.cache:
            with np.load(self.out/'cases'/f'{name_of(task)}.npz') as f:
                self.cache = {task: {k: f[k] for k in f.files}}
        return self.cache[task]


def input_paths():
    return Q.input_paths()+[SETTLED_B/'cases'/f'{Q.name_of(REPLAY_TASK)}.npz', H.REPO/'docs/noise_gain_settled_protocol.json']


def jobs_for(batches=None, refs=Q.REFERENCES, taus=TAUS):
    return [('replay', None)]+[('reference', c) for c in refs]+[('eta', t) for t in taus]+[('batch', t) for t in (tasks() if batches is None else batches)]


def run_job(job, out_dir, kw):
    resource.setrlimit(resource.RLIMIT_AS, (8*2**30, 8*2**30)); kind, arg = job; seed = kw.get('seed', SEED)
    if kind == 'replay':
        return dict(replay=replay(**kw.get('replay', {})))
    if kind == 'reference':
        return dict(reference=NS.reference(arg, seed))
    if kind == 'eta':
        return dict(eta=eta_check(seed, arg, **kw.get('eta', {})))
    return dict(row=run_batch(arg, out_dir, seed=seed, **kw.get('batch', {})))


def execute(jobs, out, workers, kw):
    rows, refs, reps, etas, failures = [], [], [], [], []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('fork')) as ex:
        futs = {ex.submit(run_job, j, str(out), kw): j for j in jobs}
        for f in as_completed(futs):
            try:
                r = f.result()
                if 'replay' in r: reps.append(r['replay'])
                elif 'reference' in r: refs.append(r['reference'])
                elif 'eta' in r: etas.append(r['eta'])
                else: rows.append(r['row'])
            except Exception as e:              # preserved, not rescued
                failures.append(dict(job=[str(x) for x in futs[f]], error=repr(e)))
    return rows, refs, reps, etas, failures


def assess(out, rows, refs, reps, etas, failures, start):
    res = dict(version='coloured-formation-v1', failures=failures)
    g, v = gates(rows, refs, start, reps[0] if reps else None, etas); g['no_failed_job'] = not failures
    res.update(gates=g, gate_values=v)
    if g.get('complete'):
        cs = Cases(out); D = (describe_all(cs, 0), describe_all(cs, 1)); klin = kappa_lin_table()
        two = [(Q.gain_share(cs(t)['cls'][li][-1]), Q.gain_share_loop(cs(t)['cls'][li][-1])) for t in tasks() for li in (0, 1)]
        g['two_implementations'] = all((x is None) == (y is None) and (x is None or abs(x-y) <= 1e-12) for x, y in two)
        K = (kappa_tables(D[0]), kappa_tables(D[1]))
        kl = [kappa_hat_loop(o, D[0][(k, o, .10, 'coloured', TAU_C)]['S'], {w: D[0][(k, w, .10, 'white', None)]['S'] for w in WHITE_OMEGAS}) for k in KINETICS for o in COLOURED_OMEGAS]
        kv = [K[0]['S'][k][o]['value'] for k in KINETICS for o in COLOURED_OMEGAS]
        g['two_implementations'] &= all((x is None) == (y is None) and (x is None or abs(x-y) <= 1e-9*max(1., abs(x))) for x, y in zip(kv, kl))
        it, itc = items(D[0], K[0], klin), items(D[1], K[1], klin)
        res.update(items=it, items_coarse=itc, brier=brier(it), kappa_lin=klin, kappa=K[0], kappa_coarse=K[1],
                   values={name_of(t): D[0][t] for t in tasks()}, values_coarse={name_of(t): D[1][t] for t in tasks()},
                   late={name_of(t): NS.late(cs(t)) for t in tasks()})
    res['qualified'] = bool(g.get('complete')) and all(g.values())
    return res


FEASIBILITY = (('kin2x0.5', 12.5, .10, 'white', None), ('kin2x0.5', 12.5, 0., 'white', None), ('kin2x0.5', 25, .10, 'coloured', TAU_C),
               ('none', 25, 0., 'coloured', TAU_C), ('none', 200, .10, 'coloured', 5.0), ('vsn1x2', 12.5, 0., 'white', None))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'feasibility', 'run'), required=True); ap.add_argument('--output'); ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args(argv); started = time.time(); start = M.start_point()
    if a.mode == 'smoke':
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'cases').mkdir(); pick = [tasks()[0], tasks()[1], tasks()[40], tasks()[-1]]
            rows = [run_batch(t, out, seed=PILOT_SEED, noise_units=2, total_units=4, histories=range(8), to=10) for t in pick]
            etas = [eta_check(PILOT_SEED, t, histories=range(8), window=2, units=4) for t in TAUS]
            g, _ = gates(rows, [], start, etas=etas, full=False)
        print(json.dumps(dict(batches=len(rows), start_gates={k: g[k] for k in g if k.startswith('start')}, replicate_gains=g['replicate_gains'],
                              eta_present=[r['eta'] is not None for r in rows], continuation=g['rest_completed'], seconds=round(time.time()-started, 1))))
        return None
    if a.mode == 'feasibility':
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'cases').mkdir()
            rows, refs, reps, etas, fail = execute(jobs_for(FEASIBILITY), out, a.workers, dict(seed=PILOT_SEED))
            g, v = gates(rows, refs, start, reps[0] if reps else None, etas, full=False)
        v = {k: x for k, x in v.items() if k != 'null_share'}
        print(json.dumps(M.jsonable(dict(gates=g, values=v, failures=fail, seconds=time.time()-started,
                                         batch_seconds={name_of(tuple(r['task'])): [r['seconds'], r['settle_seconds']] for r in rows},
                                         per_batch={name_of(tuple(r['task'])): [[q['hit_fraction'], q['projection_rate'], q['constant_tail']] for q in r['levels']] for r in rows},
                                         settle={name_of(tuple(r['task'])): [[x['rate'], x['eigenvalue'], x['final_class']] for x in r['settle']] for r in rows})), indent=0))
        return None
    if not PROTOCOL.exists():
        raise SystemExit('not registered')
    proto = json.loads(PROTOCOL.read_text())
    if set(proto['input_sha256']) != {str(q) for q in input_paths()} or any(M.sha(k) != v for k, v in proto['input_sha256'].items()):
        raise SystemExit('inputs differ from registration')
    out = Path(a.output); (out/'cases').mkdir(parents=True, exist_ok=False)
    rows, refs, reps, etas, failures = execute(jobs_for(), out, a.workers, {})
    rows.sort(key=lambda r: [name_of(t) for t in tasks()].index(name_of(tuple(r['task'])))); refs.sort(key=lambda r: str(r['case'])); etas.sort(key=lambda e: e['tau'])
    write_json(out/'rows.json', M.jsonable(rows)); write_json(out/'references.json', M.jsonable(refs)); write_json(out/'eta.json', M.jsonable(etas))
    result = assess(out, rows, refs, reps, etas, failures, start)
    result.update(wall_seconds=time.time()-started, python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform(), protocol_sha256=M.sha(PROTOCOL))
    write_json(out/'result.json', M.jsonable(result))
    return result


if __name__ == '__main__':
    main()
