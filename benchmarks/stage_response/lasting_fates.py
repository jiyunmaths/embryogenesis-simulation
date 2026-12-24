"""lasting-fates-v1: do N and G fates last while intrinsic noise stays on, at calibrated Omega?

noise-gain-map-v1's circuit, start, gain vectors, noise stream and integrator (high_both_progenitor.Batch, unchanged), with the noise on from t = 0 to 600.
White arms pass the stream's normals to Batch.step exactly as noise_gain_map.integrate does. The coloured arm passes c*sqrt(dt)*eta, with eta a unit-variance
Ornstein-Uhlenbeck process (correlation time TAU_C) driven by the same normals, so the noise term becomes c*sqrt((p+d)/Omega)*eta*dt without editing the kernel.
Design: docs/lasting_fates_protocol_DRAFT.md; build choices: docs/lasting_fates_build_notes.md.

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
from scipy.stats import chi2

from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import noise_gain_map as Q
from embryo.reporting import write_json

PROTOCOL = H.REPO/'docs/lasting_fates_protocol.json'
SETTLED_A = H.OUTROOT/'noise-gain-settled-v1/A'
REPLAY_TASK, REPLAY_SEED, REPLAY_UNITS = ('none', 100, .10), Q.SEED, 60
SEED, PILOT_SEED = 20261215, Q.PILOT_SEED
KINETICS = Q.KINETICS
OMEGAS = (25, 50, 100)
CVS = (0., .15, .30)
COLOURED = tuple((k, 25, .15) for k in KINETICS)
HISTORIES, REPLICATES, VECTORS = Q.HISTORIES, Q.REPLICATES, Q.VECTORS
TOTAL = 600
WINDOW = (200, 600)
SAMPLE = M.SAMPLE_EVERY*H.FINE                    # 0.125 units between class samples
LAG = 58                                          # samples: 7.25 units = 24 h at the 2.3 h NANOG half-life clock
TAU_C = 4.72/2.1                                  # Nanog mRNA over protein half-life (noise_strength_calibration.md)
C_MATCH = math.sqrt((1+TAU_C)/(2*TAU_C))          # linear-response stationary variance equal to the white case (loss rate 1)
ETA_EVERY = 8                                     # eta diagnostics: every 8th fine step, all histories, cells and variables (running sums)
LIMITS = dict(M.LIMITS, projection_hit_fraction=.10, eta_variance=.02, eta_autocorrelation=.02)
LINES = dict(P24=.99, K400=.90, dN=.05, P24_all=.98, colour_factor=2., colour_min=3)
FORECASTS = dict(L1=.93, L2=.80, L3=.75, L4=.85, L5=.85, L6=.70, L7=.60, L8=.55, L9=.85, L10=.65)


# ---------------------------------------------------------------- tasks
def tasks():
    """(kinetics, Omega, CV, noise): 27 white batches then 3 coloured."""
    return [(k, o, c, 'white') for k in KINETICS for o in OMEGAS for c in CVS]+[(k, o, c, 'coloured') for k, o, c in COLOURED]


def name_of(task):
    return f'{task[0]}-O{task[1]}-CV{task[2]:.2f}-{task[3]}'


def sample_times(total=TOTAL):
    return np.arange(0, round(total/SAMPLE)+1)*SAMPLE


def ou_factor(dt, tau=TAU_C):
    return math.exp(-dt/tau)


# ---------------------------------------------------------------- integrator
def eta_start(seed, histories):
    """Stationary start of the OU process from its own stream [seed, 9, history, cell], independent of the noise stream [seed, 7, ...]."""
    return np.stack([[np.random.default_rng([seed, 9, h, c]).standard_normal(3) for c in range(H.N0)] for h in histories])


def coloured_inputs(eta, z, a, b, c=C_MATCH, dt=H.FINE):
    """One unit of coloured inputs. eta_k is used at fine step k, then eta_{k+1} = a*eta_k + b*z_k.
    Fine input c*sqrt(dt)*eta_k; coarse input over steps (2j, 2j+1) is c*sqrt(2dt)*(eta_2j + eta_2j+1)/2. Returns (fine, coarse, eta after the unit, etas used)."""
    used = np.empty_like(z); e = np.array(eta, float)
    for k in range(len(z)):
        used[k] = e; e = a*e+b*z[k]
    fine = c*math.sqrt(dt)*used; coarse = c*math.sqrt(2*dt)*(used[0::2]+used[1::2])/2.
    return fine, coarse, e, used


def integrate(kinetics, omega, gains, histories, seed, total=TOTAL, noise='white'):
    """Both timesteps, noise on throughout. Classes every SAMPLE units, levels every unit. Returns (levels, cls, GN, times, eta_diag)."""
    histories = list(histories); n = len(histories); fac = M.factors(kinetics); start = M.start_point(); p, l = M.modify(fac); pub = H.params()
    T = sample_times(total); cls = np.full((2, len(T), n, H.N0), -1, np.int8); GN = np.empty((2, total+1, n, H.N0, 2), np.float32)
    a = ou_factor(H.FINE); b = math.sqrt(1-a*a); coloured = noise == 'coloured'
    if noise not in ('white', 'coloured'):
        raise ValueError(noise)
    with Q.system_size(omega):
        lev = [H.Batch(p, l, start['state'], start['F'], gains, np.zeros((n, H.N0)), dt, True) for dt in (H.FINE, 2*H.FINE)]
        gens = [[np.random.default_rng([seed, 7, h, c]) for c in range(H.N0)] for h in histories]
        eta = eta_start(seed, histories) if coloured else None
        acc = EtaStats(round(TAU_C/(ETA_EVERY*H.FINE))) if coloured else None
        mask = np.ones(n, bool); s = 1
        for li in (0, 1):
            cls[li, 0] = M.classes(pub, lev[li].x); GN[li, 0] = lev[li].x[..., :2]
        for u in range(total):
            z = np.empty((H.PER_UNIT, n, H.N0, 3))
            for hi in range(n):
                for c in range(H.N0):
                    z[:, hi, c] = gens[hi][c].standard_normal((H.PER_UNIT, 3))
            if coloured:
                fine, coarse, eta, used = coloured_inputs(eta, z, a, b)
                for e in used[::ETA_EVERY]:
                    acc.add(e)
            for k in range(H.PER_UNIT):
                lev[0].step(u+k*H.FINE, 'abrupt', fine[k] if coloured else z[k], mask)
                if k % 2 == 1:
                    lev[1].step(u+(k-1)*H.FINE, 'abrupt', coarse[k//2] if coloured else (z[k-1]+z[k])/np.sqrt(2.), mask)
                if (k+1) % M.SAMPLE_EVERY == 0:
                    for li in (0, 1):
                        cls[li, s] = M.classes(pub, lev[li].x)
                    s += 1
            for li in (0, 1):
                GN[li, u+1] = lev[li].x[..., :2]
        if s != len(T):
            raise RuntimeError('sample count')
    return lev, cls, GN, T, (acc.result() if acc else None)


class EtaStats:
    """Running mean square of eta (zero-mean process) and its mean lagged product at `lag` samples, from a ring buffer."""

    def __init__(self, lag, every=ETA_EVERY):
        self.lag, self.every, self.buf, self.n = lag, every, [None]*lag, 0
        self.s2 = self.c2 = self.sp = self.cp = 0.

    def add(self, e):
        e = np.asarray(e, float); j = self.n % self.lag; old = self.buf[j]
        self.s2 += float((e*e).sum()); self.c2 += e.size
        if old is not None:
            self.sp += float((e*old).sum()); self.cp += e.size
        self.buf[j] = e.copy(); self.n += 1

    def result(self, tau=TAU_C):
        v = self.s2/self.c2
        return dict(variance=v, autocorrelation=(self.sp/self.cp)/v if self.cp else None, expected=math.exp(-self.lag*self.every*H.FINE/tau), samples=int(self.c2))


def run_batch(task, out_dir=None, seed=SEED, total=TOTAL, histories=None):
    kinetics, omega, cv, noise = task; histories = list(range(HISTORIES)) if histories is None else list(histories)
    started = time.monotonic(); gains = Q.gain_matrix(cv, seed, histories)
    lev, cls, GN, T, diag = integrate(kinetics, omega, gains, histories, seed, total, noise)
    scale = M.scale_bounds(M.factors(kinetics)); w = [int(np.flatnonzero(np.isclose(T, x))[0]) for x in (min(WINDOW[0], total), total)]; rows = []
    for li, b in enumerate(lev):
        rows.append(dict(level=li, budget=float(b.max_budget.max()), hit_fraction=float((b.hits/np.maximum(b.cell_steps, 1)).max()),
                         projection_rate=float((b.correction/(H.N0*total*scale)).max()), cls_window_start=cls[li, w[0]].tolist(), cls_end=cls[li, w[1]].tolist(),
                         GN_end=GN[li, -1].tolist(), GN_window_start=GN[li, min(WINDOW[0], total)].tolist()))
    row = dict(task=list(task), histories=histories, units=total, gains=gains.tolist(), levels=rows, eta=diag, seconds=time.monotonic()-started)
    if out_dir is not None:
        path = Path(out_dir)/'cases'/f'{name_of(task)}.npz'
        np.savez_compressed(path, cls=cls, GN=GN, times=T, histories=np.array(histories), gains=gains)
        row.update(file=f'cases/{path.name}', sha=M.sha(path))
    return row


def replay(histories=None):
    """With noise-gain-settled-v1 Part A's seed, the first 60 units reproduce its saved classes (every 0.125) and levels bitwise."""
    with np.load(SETTLED_A/'cases'/f'{Q.name_of(REPLAY_TASK)}.npz') as f:
        old = {k: f[k] for k in ('cls', 'GN', 'times', 'gains')}
    h = list(range(HISTORIES)) if histories is None else list(histories); n = round(REPLAY_UNITS/SAMPLE)+1
    gains = Q.gain_matrix(REPLAY_TASK[2], REPLAY_SEED, h)
    _, cls, GN, T, _ = integrate(REPLAY_TASK[0], REPLAY_TASK[1], gains, h, REPLAY_SEED, REPLAY_UNITS, 'white')
    oc, og = old['cls'][:, :n][:, :, h], old['GN'][:, :n][:, :, h]
    return dict(times=bool(np.array_equal(old['times'][:n], T)), classes=bool(np.array_equal(oc, cls)),
                levels=bool(np.array_equal(og[:, ::round(1/SAMPLE)], GN)), gains=bool(np.array_equal(old['gains'][h], gains)))


# ---------------------------------------------------------------- readouts
def labels(cls):
    """Last of N (0) or G (1) visited, carried through other classes; -1 before any. cls: (samples, ...)."""
    c = np.asarray(cls); lab = np.where((c == 0) | (c == 1), c, -1).astype(np.int8)
    for s in range(1, len(lab)):
        lab[s] = np.where(lab[s] < 0, lab[s-1], lab[s])
    return lab


def labels_loop(cls):
    """Second implementation, one cell at a time in plain Python."""
    c = np.asarray(cls); S = c.shape[0]; flat = c.reshape(S, -1); out = np.full(flat.shape, -1, np.int8)
    for j in range(flat.shape[1]):
        cur = -1
        for s in range(S):
            v = int(flat[s, j])
            if v in (0, 1):
                cur = v
            out[s, j] = cur
    return out.reshape(c.shape)


def window_index(T, window=WINDOW):
    return int(np.flatnonzero(np.isclose(T, window[0]))[0]), int(np.flatnonzero(np.isclose(T, window[1]))[0])


def readouts(cls, T, window=WINDOW, lag=LAG):
    """r, P24, K400, dN and reported quantities for one level. cls: (samples, histories, cells)."""
    lab = labels(cls); i0, i1 = window_index(T, window); W = lab[i0:i1+1]
    sw = (W[1:] != W[:-1]) & (W[:-1] >= 0)
    n2g = int((sw & (W[:-1] == 0)).sum()); g2n = int((sw & (W[:-1] == 1)).sum()); count = n2g+g2n
    labelled = int((W[0] >= 0).sum()); units = window[1]-window[0]
    r = 100.*count/(labelled*units) if labelled else None
    a, b = W[:-lag] if lag else W, W[lag:]
    ok = a >= 0; P24 = float((a[ok] == b[ok]).mean()) if ok.any() else None
    K400 = float((W[-1][W[0] >= 0] == W[0][W[0] >= 0]).mean()) if labelled else None
    nf = lambda x: (x == 0).mean(-1)
    dN = float(np.abs(nf(cls[i1])-nf(cls[i0])).mean())
    both = ((cls == 0).sum(-1) >= 2) & ((cls == 1).sum(-1) >= 2)
    form = [float(T[np.flatnonzero(both[:, h])[0]]) if both[:, h].any() else None for h in range(cls.shape[1])]
    lo = chi2.ppf(.05, 2*count)/2 if count else 0.; hi = chi2.ppf(.95, 2*count+2)/2
    scale = 100./(labelled*units) if labelled else None
    return dict(r=r, r_low=None if scale is None else lo*scale, r_high=None if scale is None else hi*scale, switches=count, n_to_g=n2g, g_to_n=g2n,
                labelled=labelled, P24=P24, K400=K400, dN=dN, formation=form, formed=float(np.mean([f is not None for f in form])),
                end_fractions=[float((cls[i1] == k).mean()) for k in range(4)])


def readouts_loop(cls, T, window=WINDOW, lag=LAG):
    """Second implementation of r, P24, K400, dN in plain Python (scorer cross-check)."""
    lab = labels_loop(cls); i0, i1 = window_index(T, window); S, h, n = lab.shape; count = labelled = same = pairs = keep = 0
    for a in range(h):
        for c in range(n):
            col = [int(x) for x in lab[i0:i1+1, a, c]]
            labelled += col[0] >= 0; keep += col[0] >= 0 and col[-1] == col[0]
            count += sum(1 for s in range(1, len(col)) if col[s-1] >= 0 and col[s] != col[s-1])
            for s in range(len(col)-lag):
                if col[s] >= 0:
                    pairs += 1; same += col[s+lag] == col[s]
    dN = sum(abs(sum(int(cls[i1, a, c]) == 0 for c in range(n))/n-sum(int(cls[i0, a, c]) == 0 for c in range(n))/n) for a in range(h))/h
    units = window[1]-window[0]
    return dict(r=100.*count/(labelled*units) if labelled else None, P24=same/pairs if pairs else None, K400=keep/labelled if labelled else None, dN=dN)


# ---------------------------------------------------------------- items
def items(R):
    """R: task -> readouts (fine level). Items L1-L10 as registered."""
    L = LINES; w = lambda k, o, c: R[(k, o, c, 'white')]
    ge = lambda x, y: x is not None and x >= y-1e-12; le = lambda x, y: x is not None and x <= y+1e-12
    def colour(k):
        cw, cc = w(k, 25, .15), R[(k, 25, .15, 'coloured')]
        if cw['r'] is None or cc['r'] is None:
            return False
        return cc['switches'] >= L['colour_min'] if cw['switches'] == 0 else cc['r'] >= L['colour_factor']*cw['r']-1e-12
    gt = lambda x, y: x is not None and y is not None and x > y
    out = dict(L1=ge(w('none', 25, .15)['P24'], L['P24']), L2=ge(w('none', 25, 0.)['P24'], L['P24']), L3=ge(w('kin2x0.5', 25, .15)['P24'], L['P24']),
               L4=ge(w('vsn1x2', 25, .15)['P24'], L['P24']), L5=ge(w('none', 25, .15)['K400'], L['K400']),
               L6=all(gt(w(k, 25, .15)['r'], w(k, 100, .15)['r']) for k in KINETICS), L7=sum(colour(k) for k in KINETICS) >= 2,
               L8=all(w(k, 25, .30)['r'] is not None and w(k, 25, 0.)['r'] is not None and w(k, 25, .30)['r'] <= w(k, 25, 0.)['r']+1e-12 for k in KINETICS),
               L9=le(w('none', 25, .15)['dN'], L['dN']), L10=all(ge(R[t]['P24'], L['P24_all']) for t in R if t[3] == 'white'))
    return {k: bool(v) for k, v in out.items()}


def brier(outcomes, forecasts=FORECASTS):
    return float(np.mean([(forecasts[k]-float(outcomes[k]))**2 for k in forecasts]))


# ---------------------------------------------------------------- checks
def gates(rows, refs, start, rep=None, full=True):
    lv = [v for r in rows for v in r['levels']]; L = LIMITS; B = H.published_bounds(H.params())
    fc = dict(window_start=0., end=0., mean_GN=0.)
    for r in rows:
        a, b = r['levels']
        for key, name in (('cls_window_start', 'window_start'), ('cls_end', 'end')):
            fa, fb = (np.array([(np.array(v[key]) == k).mean() for k in range(4)]) for v in (a, b)); fc[name] = max(fc[name], float(np.abs(fa-fb).max()))
        for key in ('GN_end', 'GN_window_start'):
            ga, gb = np.array(a[key]), np.array(b[key]); fc['mean_GN'] = max([fc['mean_GN']]+[abs(float(ga[..., j].mean()-gb[..., j].mean()))/B[j] for j in (0, 1)])
    g = dict(start_residual=start['residual'] <= L['start_residual'], start_stable=start['antisymmetric_max_real'] < 0 and start['homogeneous_max_real'] < 0,
             start_coexpressing=int(M.classes(H.params(), np.array([start['state']]))[0]) == 2, budget=max(v['budget'] for v in lv) <= L['budget'],
             projection_hits=max(v['hit_fraction'] for r in rows if r['task'][3] == 'white' for v in r['levels']) <= L['projection_hit_fraction'], projection_rate=max(v['projection_rate'] for v in lv) <= L['normalized_projection_rate'],
             fine_coarse_window_start=fc['window_start'] <= L['fine_coarse_band_fraction'], fine_coarse_end=fc['end'] <= L['fine_coarse_band_fraction'],
             fine_coarse_mean_GN=fc['mean_GN'] <= L['fine_coarse_mean_GN'])
    eta = [r['eta'] for r in rows if r['task'][3] == 'coloured']
    g['eta'] = bool(eta) and all(e is not None and e['autocorrelation'] is not None and abs(e['variance']-1) <= L['eta_variance'] and abs(e['autocorrelation']-e['expected']) <= L['eta_autocorrelation'] for e in eta)
    blocks_ok = True
    for r in rows:
        G = np.array(r['gains']).reshape(-1, REPLICATES, H.N0)
        blocks_ok &= bool((G == G[:, :1]).all()) and (r['task'][2] == 0. or len({tuple(q[0]) for q in G}) == len(G))
    g['replicate_gains'] = blocks_ok; g['normals_shared'] = Q.normals_shared(rows)
    hits = lambda kind: max([v['hit_fraction'] for r in rows if r['task'][3] == kind for v in r['levels']], default=None)
    values = dict(fc, budget=max(v['budget'] for v in lv), hit_fraction=hits('white'), hit_fraction_coloured=hits('coloured'), projection_rate=max(v['projection_rate'] for v in lv),
                  eta=[[e['variance'], e['autocorrelation'], e['expected']] if e else None for e in eta])
    if full:
        g['complete'] = sorted(tuple(r['task']) for r in rows) == sorted(tasks()) and all(len(r['histories']) == HISTORIES for r in rows) and len(refs) == len(Q.REFERENCES) and rep is not None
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
    return Q.input_paths()+[SETTLED_A/'cases'/f'{Q.name_of(REPLAY_TASK)}.npz', H.REPO/'docs/noise_gain_settled_protocol.json']


def jobs_for(batches=None, refs=Q.REFERENCES):
    return [('replay', None)]+[('reference', c) for c in refs]+[('batch', t) for t in (tasks() if batches is None else batches)]


def run_job(job, out_dir, kw):
    resource.setrlimit(resource.RLIMIT_AS, (8*2**30, 8*2**30)); kind, arg = job
    if kind == 'replay':
        return dict(replay=replay(**kw.get('replay', {})))
    if kind == 'reference':
        return dict(reference=Q.reference(arg, seed=kw.get('seed', SEED)))
    return dict(row=run_batch(arg, out_dir, seed=kw.get('seed', SEED), **kw.get('batch', {})))


def execute(jobs, out, workers, kw):
    rows, refs, reps, failures = [], [], [], []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('fork')) as ex:
        futs = {ex.submit(run_job, j, str(out), kw): j for j in jobs}
        for f in as_completed(futs):
            try:
                r = f.result()
                if 'replay' in r: reps.append(r['replay'])
                elif 'reference' in r: refs.append(r['reference'])
                else: rows.append(r['row'])
            except Exception as e:              # preserved, not rescued
                failures.append(dict(job=[str(x) for x in futs[f]], error=repr(e)))
    return rows, refs, reps, failures


def assess(out, rows, refs, reps, failures, start):
    res = dict(version='lasting-fates-v1', failures=failures)
    g, v = gates(rows, refs, start, reps[0] if reps else None); g['no_failed_job'] = not failures
    res.update(gates=g, gate_values=v)
    if g.get('complete'):
        cs = Cases(out); R = ({}, {})
        for t in tasks():
            c = cs(t)
            for li in (0, 1):
                R[li][t] = readouts(c['cls'][li], c['times'])
        check = [readouts_loop(cs(t)['cls'][0], cs(t)['times']) for t in tasks()]
        g['two_implementations'] = all(all((a[k] is None and b[k] is None) or abs(a[k]-b[k]) <= 1e-12 for k in ('r', 'P24', 'K400', 'dN')) for a, b in zip((R[0][t] for t in tasks()), check))
        it, itc = items(R[0]), items(R[1]); res.update(items=it, items_coarse=itc, brier=brier(it), readouts={name_of(t): R[0][t] for t in tasks()},
                                                     readouts_coarse={name_of(t): R[1][t] for t in tasks()})
    res['qualified'] = bool(g.get('complete')) and all(g.values())
    return res


FEASIBILITY = (('kin2x0.5', 25, .30, 'white'), ('kin2x0.5', 25, .15, 'coloured'), ('none', 25, 0., 'white'))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'feasibility', 'run'), required=True); ap.add_argument('--output'); ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args(argv); started = time.time(); start = M.start_point()
    if a.mode == 'smoke':
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'cases').mkdir()
            rows = [run_batch(t, out, seed=PILOT_SEED, total=3, histories=range(8)) for t in tasks()[:2]+tasks()[-2:]]
            g, _ = gates(rows, [], start, full=False); c = Cases(out)(tuple(rows[0]['task']))
            rd = readouts(c['cls'][0], c['times'], window=(1, 3), lag=2)
        print(json.dumps(dict(batches=len(rows), start_gates={k: g[k] for k in g if k.startswith('start')}, replicate_gains=g['replicate_gains'],
                              readout_keys=sorted(rd), eta_present=[r['eta'] is not None for r in rows], seconds=round(time.time()-started, 1))))
        return None
    if a.mode == 'feasibility':
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'cases').mkdir()
            rows, refs, reps, fail = execute(jobs_for(FEASIBILITY), out, a.workers, dict(seed=PILOT_SEED))
            g, v = gates(rows, refs, start, reps[0] if reps else None, full=False)
        print(json.dumps(M.jsonable(dict(gates=g, values=v, failures=fail, seconds=time.time()-started,
                                         batch_seconds={name_of(tuple(r['task'])): r['seconds'] for r in rows},
                                         per_batch={name_of(tuple(r['task'])): [[q['hit_fraction'], q['projection_rate']] for q in r['levels']] for r in rows})), indent=0))
        return None
    if not PROTOCOL.exists():
        raise SystemExit('not registered')
    proto = json.loads(PROTOCOL.read_text())
    if set(proto['input_sha256']) != {str(q) for q in input_paths()} or any(M.sha(k) != v for k, v in proto['input_sha256'].items()):
        raise SystemExit('inputs differ from registration')
    out = Path(a.output); (out/'cases').mkdir(parents=True, exist_ok=False)
    rows, refs, reps, failures = execute(jobs_for(), out, a.workers, {})
    rows.sort(key=lambda r: tasks().index(tuple(r['task']))); refs.sort(key=lambda r: str(r['case']))
    write_json(out/'rows.json', M.jsonable(rows)); write_json(out/'references.json', M.jsonable(refs))
    result = assess(out, rows, refs, reps, failures, start)
    result.update(wall_seconds=time.time()-started, python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform(), protocol_sha256=M.sha(PROTOCOL))
    write_json(out/'result.json', M.jsonable(result))
    return result


if __name__ == '__main__':
    main()
