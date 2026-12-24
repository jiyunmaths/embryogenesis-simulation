"""commitment-speed-v1: does a sustained change in kinetics commit cells within the embryo's decision window?

The published circuit (A = 0, 16-cell shared pool) starts at its coexpressing resting state; the kinetics switch at t = 0.
Noise law, integrator and paired timesteps are those of high_both_progenitor (its Batch, unchanged). Committed means N or G by
the published bounds in every arm. Protocol: docs/commitment_speed_protocol.json (design: docs/commitment_speed_protocol_DRAFT.md).

Modes:
  smoke        short run on pilot seeds; prints that each step ran and structural checks only
  feasibility  full-length runs on pilot seeds for the numerically hard batches; prints gate values only
  run          refuses without the protocol or with changed inputs
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import platform
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import solve_ivp

from benchmarks.stage_response import high_both_progenitor as H
from embryo.noise_formation import activity_bands
from embryo.reporting import write_json

PROTOCOL = H.REPO/'docs/commitment_speed_protocol.json'
CANDIDATES = H.REPO/'archive/study-launches/2026-11-23-commitment-speed/design/speed_scan_random.json'
CANDIDATE_INDEX = 1
SEED, PILOT_SEED = 20261128, 20261129
GAIN_CV = 0.10
HISTORIES = 24
NOISE_UNITS, TAIL_UNITS = 60, 240               # noise to t = 60, noise-off (or reverted) to t = 300
SAMPLE_EVERY = 100                              # fine steps; 0.125 units while the noise runs, then one sample per unit
RAMP = 5.
KINETICS = ('none', 'kin2x0.7', 'kin2x0.5', 'vsn1x2', 'candidate1')
VARIATIONS = ('a', 'b', 'c')                    # noise only; noise and gain spread; gain spread only
EXTRA = (('kin2x0.5', 'b', 'ramp'), ('candidate1', 'b', 'ramp'), ('kin2x0.5', 'b', 'revert'), ('candidate1', 'b', 'revert'))
C_LO, C_HI = .23, .90                           # committed-fraction thresholds
MAIN = 'kin2x0.5'
LIMITS = dict(start_residual=1e-10, budget=1e-10, fine_coarse_band_fraction=.03, fine_coarse_mean_GN=.03, projection_hit_fraction=.05,
              normalized_projection_rate=.005, reference_endpoint=2e-3, reference_class_agreement=.99, reference_order=(1.7, 2.3),
              reference_solver=1e-6)
RTOL, ATOL = 1e-12, 1e-14
MIN_EVALUABLE = 12                              # histories with both lineages needed for S6


# ---------------------------------------------------------------- kinetics
def candidate_factors():
    return json.loads(CANDIDATES.read_text())[CANDIDATE_INDEX]['factors']


def factors(kinetics):
    return dict(none={}, vsn1x2=dict(vsn1=2.), candidate1=candidate_factors(), **{'kin2x0.5': dict(Kin2=.5), 'kin2x0.7': dict(Kin2=.7)})[kinetics]


def modify(fac, weight=1.):
    """Published parameters with each factor applied as 1 + (f - 1) * weight."""
    p, l = dict(H.params()), dict(H.lig())
    for k, f in fac.items():
        if k in l:
            l[k] *= 1+(f-1)*weight
        else:
            p[k] *= 1+(f-1)*weight
    return p, l


def kinetics_at(form, fac, t, revert_at=NOISE_UNITS):
    """The parameter sets in force at time t (the switch is at t = 0)."""
    if form == 'revert' and t >= revert_at:
        return modify({})
    if form == 'ramp':
        return modify(fac, min(t/RAMP, 1.))
    return modify(fac)


def start_point():
    return H.homogeneous_point(H.params(), H.lig(), 0., np.r_[.96, 1.50, 3., .5, .0585])


def classes(p_pub, x):
    return activity_bands(x[..., 0], x[..., 1], H.published_bounds(p_pub))


# ---------------------------------------------------------------- tasks and streams
def tasks():
    return [(k, v, 'main') for k in KINETICS for v in VARIATIONS]+list(EXTRA)


def name_of(task):
    return f'{task[0]}-{task[1]}-{task[2]}'


def gain_vector(variation, h, seed):
    if variation == 'a':
        return np.ones(H.N0)
    return H.X.lognormal(np.random.default_rng([seed, 1, h]), GAIN_CV, H.N0)


def sample_times(noise_units, total_units):
    fine = np.arange(1, noise_units*8+1)*(SAMPLE_EVERY*H.FINE)
    return np.r_[0., fine, np.arange(noise_units+1, total_units+1, dtype=float)]


def scale_bounds(fac):
    a = [np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn'], (p['vsfr1']+p['vsfr2'])/p['kdfr'], 1.])
         for p in (modify({})[0], modify(fac)[0])]
    return np.maximum(*a)


# ---------------------------------------------------------------- batch
def run_batch(task, histories, out_dir=None, seed=SEED, noise_units=NOISE_UNITS, total_units=NOISE_UNITS+TAIL_UNITS, noise_on=None, capture=False):
    """One arm over histories at both timesteps. Every history shares the noise streams of the other arms."""
    kinetics, variation, form = task; histories = list(histories); n = len(histories); fac = factors(kinetics)
    noise_on = variation != 'c' if noise_on is None else noise_on
    start = start_point(); gains = np.stack([gain_vector(variation, h, seed) for h in histories]); zero = np.zeros((n, H.N0))
    p, l = kinetics_at(form, fac, 0.)
    lev = [H.Batch(p, l, start['state'], start['F'], gains, zero, dt, noise_on) for dt in (H.FINE, 2*H.FINE)]
    gens = [[np.random.default_rng([seed, 7, h, c]) for c in range(H.N0)] for h in histories]
    T = sample_times(noise_units, total_units); S = len(T); pub = H.params()
    cls = np.full((2, S, n, H.N0), -1, np.int8); GN = np.empty((2, S, n, H.N0, 2), np.float32); st = np.empty((2, total_units, n, 4*H.N0+1)) if capture else None
    def record(li, s):
        cls[li, s] = classes(pub, lev[li].x); GN[li, s] = lev[li].x[..., :2]
    for li in (0, 1):
        record(li, 0)
    tsamp = 1; started = time.monotonic()
    for u in range(total_units):
        mask = np.full(n, bool(noise_on and u < noise_units)); z = None
        if mask.any():
            z = np.empty((H.PER_UNIT, n, H.N0, 3))
            for hi in range(n):
                for c in range(H.N0):
                    z[:, hi, c] = gens[hi][c].standard_normal((H.PER_UNIT, 3))
        for k in range(H.PER_UNIT):
            t = u+k*H.FINE
            if form != 'main' and (form == 'ramp' and t < RAMP or form == 'revert' and t >= noise_units and k == 0):
                p, l = kinetics_at(form, fac, t, noise_units)
                lev[0].p, lev[0].l = p, l
                if k % 2 == 0:
                    lev[1].p, lev[1].l = p, l
            lev[0].step(t, 'abrupt', None if z is None else z[k], mask)
            if k % 2 == 1:
                lev[1].step(u+(k-1)*H.FINE, 'abrupt', None if z is None else (z[k-1]+z[k])/np.sqrt(2.), mask)
            if u < noise_units and (k+1) % SAMPLE_EVERY == 0:
                for li in (0, 1):
                    record(li, tsamp)
                tsamp += 1
        if form == 'ramp' and u+1 == math.ceil(RAMP):
            p, l = kinetics_at(form, fac, float(u+1))
            lev[0].p, lev[0].l, lev[1].p, lev[1].l = p, l, p, l
        if capture:
            for li in (0, 1):
                st[li, u] = np.concatenate([lev[li].x.reshape(n, -1), lev[li].F[:, None]], axis=1)
        if u >= noise_units:
            for li in (0, 1):
                record(li, tsamp)
            tsamp += 1
    if tsamp != S:
        raise RuntimeError('sample count')
    nend = int(np.flatnonzero(T == noise_units)[0]); scale = scale_bounds(fac); rows = []
    for li, b in enumerate(lev):
        end = cls[li, -1]; rows.append(dict(
            level=li, end_cls=end.tolist(), noise_end_cls=cls[li, nend].tolist(), end_G=b.x[..., 0].tolist(), end_N=b.x[..., 1].tolist(),
            constant_tail=bool(total_units < noise_units+101 or (cls[li, -101:] == end[None]).all()), budget=float(b.max_budget.max()),
            hit_fraction=float((b.hits/np.maximum(b.cell_steps, 1)).max()), projection_rate=float((b.correction/(H.N0*total_units*scale)).max())))
    row = dict(task=list(task), histories=histories, noise=bool(noise_on), units=total_units, noise_units=noise_units, gains=gains.tolist(), levels=rows,
               seconds=time.monotonic()-started)
    if out_dir is not None:
        path = Path(out_dir)/'cases'/f'{name_of(task)}.npz'
        np.savez_compressed(path, cls=cls, GN=GN, times=T, histories=np.array(histories), gains=gains)
        row.update(file=f'cases/{path.name}', sha=hashlib.sha256(path.read_bytes()).hexdigest())
    return (row, st) if capture else row


# ---------------------------------------------------------------- deterministic references
REFERENCES = tuple((k, 'c', 'main') for k in KINETICS)+(('none', 'a', 'main'),)+tuple((k, 'c', f) for k, _, f in EXTRA)


def reference(task, seed=SEED, history=0, rtol=RTOL, atol=ATOL):
    """Noise-off Euler (both levels) against BDF and Radau at every unit, one history. Pieces stop at the parameter discontinuities."""
    kinetics, variation, form = task; fac = factors(kinetics); start = start_point(); gains = gain_vector(variation, history, seed)
    total = NOISE_UNITS+TAIL_UNITS
    _, st = run_batch(task, [history], seed=seed, noise_on=False, capture=True)
    em = st[:, :, 0]
    cuts = [0.]+[c for c in (RAMP if form == 'ramp' else None, float(NOISE_UNITS) if form == 'revert' else None) if c is not None]+[float(total)]
    y0 = np.r_[np.tile(start['state'], H.N0), start['F']]; out = dict(case=list(task), success={})
    sols = {}
    for method in ('BDF', 'Radau'):
        y, traj, ok = y0.copy(), [], True
        for a, b in zip(cuts[:-1], cuts[1:]):
            def rhs(t, s, _a=a):
                tt = min(max(t, _a), np.nextafter(b, a)) if form == 'revert' else t
                p, l = kinetics_at(form, fac, tt)
                dx, dF, _ = H.drift(p, l, s[:4*H.N0].reshape(H.N0, 4), s[4*H.N0], np.zeros(H.N0), gains)
                return np.r_[dx.ravel(), dF]
            tt = np.arange(math.floor(a)+1, int(b)+1, dtype=float)
            r = solve_ivp(rhs, (a, b), y, method=method, t_eval=tt, rtol=rtol, atol=atol, max_step=1.)
            ok &= bool(r.success); traj.append(r.y.T); y = r.y[:, -1] if r.y.size else y
        sols[method] = np.concatenate(traj); out['success'][method] = ok
    sc = np.r_[np.tile(scale_bounds(fac), H.N0), start['F']]
    out['solver_difference'] = float(np.abs((sols['BDF']-sols['Radau'])/sc).max())
    out['em_difference'] = [float(np.abs((em[li]-sols['BDF'])/sc).max()) for li in (0, 1)]
    out['em_endpoint'] = [float(np.abs((em[li][-1]-sols['BDF'][-1])/sc).max()) for li in (0, 1)]
    cl = lambda y: classes(H.params(), y[:, :4*H.N0].reshape(len(y), H.N0, 4)); ref = cl(sols['BDF']); same = [cl(em[li]) == ref for li in (0, 1)]
    out['class_agreement'] = [float(q.mean()) for q in same]; out['end_classes_equal'] = [bool(q[-1].all()) for q in same]
    out['order_ratio'] = out['em_difference'][1]/out['em_difference'][0] if out['em_difference'][0] > 1e-4 else None
    return out


# ---------------------------------------------------------------- readouts
class Cases:
    def __init__(self, out):
        self.out, self.cache = Path(out), {}

    def __call__(self, task):
        f = f'cases/{name_of(task)}.npz'
        if f not in self.cache:
            with np.load(self.out/f) as a:
                self.cache[f] = {k: a[k] for k in a.files}
        return self.cache[f]


def committed_series(cls):
    """C(t): mean over cells and histories of N or G. cls is (samples, histories, cells)."""
    return ((cls == 0) | (cls == 1)).mean((1, 2))


def first_time(series, times, line):
    k = np.flatnonzero(series >= line-1e-12)
    return float(times[k[0]]) if k.size else None


def durations(series, times):
    """Dc: first sample at or above 0.23 to first at or above 0.90. T90 from the switch. None means never."""
    a, b = first_time(series, times, C_LO), first_time(series, times, C_HI)
    return (b-a if a is not None and b is not None else None), b


def loop_durations(cls, times):
    """Second implementation in plain Python."""
    lo = hi = None
    for s in range(cls.shape[0]):
        n = sum(int(c in (0, 1)) for h in cls[s] for c in h); f = n/(cls.shape[1]*cls.shape[2])
        if lo is None and f >= C_LO-1e-12: lo = float(times[s])
        if hi is None and f >= C_HI-1e-12: hi = float(times[s])
    return (hi-lo if lo is not None and hi is not None else None), hi


def both_fraction(end):
    return float(np.mean([((e == 0).sum() >= 2) and ((e == 1).sum() >= 2) for e in end]))


def n_share_ok(end):
    out = []
    for e in end:
        n, g = int((e == 0).sum()), int((e == 1).sum()); out.append(bool(n+g and .25 <= n/(n+g) <= .75))
    return float(np.mean(out))


def gain_auc(end, gains):
    """Per history with both lineages: AUC that a G cell's gain exceeds an N cell's."""
    v = [H.auc(g[e == 1], g[e == 0]) for e, g in zip(end, gains) if (e == 0).any() and (e == 1).any()]
    return (float(np.mean(v)) if v else None), len(v)


def order_fraction(cls, times):
    """Share of histories whose median first-N time is below the median first-G time. Histories lacking either are not counted as holding."""
    ok = []
    for h in range(cls.shape[1]):
        t = {}
        for k in (0, 1):
            first = [times[np.flatnonzero(cls[:, h, c] == k)[0]] for c in range(cls.shape[2]) if (cls[:, h, c] == k).any()]
            t[k] = float(np.median(first)) if first else None
        ok.append(t[0] is not None and t[1] is not None and t[0] < t[1])
    return float(np.mean(ok))


def kept_fraction(noise_end, end):
    """Share of cells committed when the noise stops that hold the same class at the end, pooled over histories."""
    noise_end, end = np.asarray(noise_end), np.asarray(end)
    c = (noise_end == 0) | (noise_end == 1)
    return float((end[c] == noise_end[c]).mean()) if c.any() else None


def describe(case, gains, li):
    cls, T = case['cls'][li], case['times']; end = cls[-1]; s = committed_series(cls); d, t90 = durations(s, T); auc, n = gain_auc(end, gains)
    return dict(Dc=d, T90=t90, committed_end=float(s[-1]), both=both_fraction(end), n_share_ok=n_share_ok(end), gain_auc=auc, gain_auc_n=n,
                order=order_fraction(cls, T), class_fractions=[float((end == k).mean()) for k in range(4)])


def items(cases):
    """Registered items at the fine level, and the same verdicts recomputed at the coarse level."""
    out = {}
    for li in (0, 1):
        b, a = cases((MAIN, 'b', 'main')), cases((MAIN, 'a', 'main')); n, rv = cases(('none', 'b', 'main')), cases((MAIN, 'b', 'revert'))
        x = describe(b, b['gains'], li); y = describe(a, a['gains'], li); z = describe(n, n['gains'], li)
        nend = int(np.flatnonzero(rv['times'] == NOISE_UNITS)[0]); keep = kept_fraction(rv['cls'][li][nend], rv['cls'][li][-1])
        S6 = x['gain_auc'] is not None and x['gain_auc_n'] >= MIN_EVALUABLE
        out[f'level{li}'] = dict(
            S1=x['Dc'] is not None and x['Dc'] <= 2.4, S2=x['Dc'] is not None and x['Dc'] <= 7.2, S3=x['T90'] is not None and x['T90'] <= 7.2,
            S4=x['both'] >= .90, S5=y['both'] >= .75, S6=bool(S6 and x['gain_auc'] >= .90), S7=x['n_share_ok'] >= .75, S8=x['order'] >= .75,
            S9=bool(keep is not None and keep >= .95), S10=z['Dc'] is None or z['Dc'] > 30.,
            values=dict(b=x, a=y, none=z, kept=keep))
    return out


# ---------------------------------------------------------------- gates
def gates(rows, refs, start, cases):
    lv = [v for r in rows for v in r['levels']]; fc = fine_coarse(rows, cases); pairs = [r['levels'] for r in rows]
    g = dict(start_residual=start['residual'] <= LIMITS['start_residual'], start_stable=start['antisymmetric_max_real'] < 0 and start['homogeneous_max_real'] < 0,
             start_coexpressing=int(classes(H.params(), np.array([start['state']]))[0]) == 2,
             budget=max(v['budget'] for v in lv) <= LIMITS['budget'], projection_hits=max(v['hit_fraction'] for v in lv) <= LIMITS['projection_hit_fraction'],
             projection_rate=max(v['projection_rate'] for v in lv) <= LIMITS['normalized_projection_rate'], constant_tail=all(v['constant_tail'] for p in pairs for v in p),
             fine_coarse_end=fc['end'] <= LIMITS['fine_coarse_band_fraction'], fine_coarse_noise_end=fc['noise_end'] <= LIMITS['fine_coarse_band_fraction'],
             fine_coarse_mean_GN=fc['mean_GN'] <= LIMITS['fine_coarse_mean_GN'])
    values = dict(fc, budget=max(v['budget'] for v in lv), hit_fraction=max(v['hit_fraction'] for v in lv), projection_rate=max(v['projection_rate'] for v in lv))
    if refs:
        g['reference_endpoint'] = all(max(r['em_endpoint']) <= LIMITS['reference_endpoint'] and all(r['end_classes_equal']) for r in refs)
        g['reference_class_agreement'] = all(min(r['class_agreement']) >= LIMITS['reference_class_agreement'] for r in refs)
        g['reference_order'] = all(r['order_ratio'] is None or LIMITS['reference_order'][0] <= r['order_ratio'] <= LIMITS['reference_order'][1] for r in refs)
        g['reference_solver'] = all(r['solver_difference'] <= LIMITS['reference_solver'] and all(r['success'].values()) for r in refs)
        values.update(reference_endpoint=max(max(r['em_endpoint']) for r in refs), reference_transient=max(max(r['em_difference']) for r in refs),
                      reference_class_agreement=min(min(r['class_agreement']) for r in refs), reference_order=[r['order_ratio'] for r in refs], reference_solver=max(r['solver_difference'] for r in refs))
    return {k: bool(v) for k, v in g.items()}, values


def fine_coarse(rows, cases):
    """Largest class-fraction difference (end, noise end) and mean G, N difference (published bounds) over batches."""
    B = H.published_bounds(H.params()); end = nend = mean = 0.
    for r in rows:
        a, b = r['levels']; f = lambda v, key: np.array([(np.array(v[key]) == k).mean() for k in range(4)])
        end = max(end, float(np.abs(f(a, 'end_cls')-f(b, 'end_cls')).max())); nend = max(nend, float(np.abs(f(a, 'noise_end_cls')-f(b, 'noise_end_cls')).max()))
        mean = max([mean]+[abs(float(np.mean(a[q])-np.mean(b[q])))/B[j] for q, j in (('end_G', 0), ('end_N', 1))])
    return dict(end=end, noise_end=nend, mean_GN=mean)


def prefix_identity(cases):
    """The revert arm equals the main arm bitwise until the noise ends."""
    worst = 0.
    for k, v, f in EXTRA:
        if f != 'revert':
            continue
        a, b = cases((k, v, 'main')), cases((k, v, f)); m = a['times'] <= NOISE_UNITS
        worst = max(worst, float(np.abs(a['GN'][:, m]-b['GN'][:, m]).max()), float((a['cls'][:, m] != b['cls'][:, m]).any()))
    return worst == 0.


# ---------------------------------------------------------------- assembly
def input_paths():
    return [CANDIDATES]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def run_task(job, out_dir, kw):
    resource.setrlimit(resource.RLIMIT_AS, (8*2**30, 8*2**30))
    if job[0] == 'reference':
        return dict(reference=reference(job[1], **kw.get('ref', {})))
    return dict(row=run_batch(job[1], job[2], out_dir, **kw.get('batch', {})))


def execute(jobs, out, workers, kw):
    rows, refs, failures = [], [], []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('fork')) as ex:
        futs = {ex.submit(run_task, j, str(out), kw): j for j in jobs}
        for f in as_completed(futs):
            try:
                r = f.result()
                if 'reference' in r: refs.append(r['reference'])
                else: rows.append(r['row'])
            except Exception as e:              # preserved, not rescued
                failures.append(dict(job=[str(x) for x in futs[f]], error=repr(e)))
    return rows, refs, failures


def jsonable(v):
    if isinstance(v, dict): return {str(k): jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, np.ndarray)): return [jsonable(x) for x in v]
    if isinstance(v, np.generic): v = v.item()
    return None if isinstance(v, float) and not math.isfinite(v) else v


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'feasibility', 'run'), required=True)
    ap.add_argument('--output'); ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args(argv); started = time.time(); start = start_point()
    if a.mode == 'smoke':
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'cases').mkdir()
            kw = dict(batch=dict(seed=PILOT_SEED, noise_units=3, total_units=5))
            rows = [run_batch(t, [900, 901], out, **kw['batch']) for t in tasks()]
            cases = Cases(out); same = all(durations(committed_series(cases(tuple(r['task']))['cls'][0]), cases(tuple(r['task']))['times']) ==
                                           loop_durations(cases(tuple(r['task']))['cls'][0], cases(tuple(r['task']))['times']) for r in rows)
            for r in rows:
                describe(cases(tuple(r['task'])), np.array(r['gains']), 0)
            g, v = gates(rows, [], start, cases)
        print(json.dumps(dict(batches=len(rows), duration_implementations_agree=same, start_gates={k: g[k] for k in g if k.startswith('start')}, seconds=round(time.time()-started, 1))))
        return None
    if a.mode == 'feasibility':
        kw = dict(batch=dict(seed=PILOT_SEED), ref=dict(seed=PILOT_SEED, history=900))
        jobs = [('reference', t) for t in REFERENCES]+[('batch', t, list(range(900, 900+HISTORIES))) for t in (('kin2x0.5', 'a', 'main'), ('kin2x0.5', 'b', 'main'), ('candidate1', 'b', 'main'), ('vsn1x2', 'b', 'main'), ('kin2x0.7', 'a', 'main'), ('none', 'b', 'main'))]
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'cases').mkdir(); rows, refs, fail = execute(jobs, out, a.workers, kw); g, v = gates(rows, refs, start, Cases(out))
        print(json.dumps(jsonable(dict(gates=g, values=v, failures=fail, seconds=time.time()-started,
                                       references={'/'.join(r['case']): dict(solver=r['solver_difference'], em=r['em_difference'], end=r['em_endpoint'], agree=r['class_agreement'], ratio=r['order_ratio']) for r in refs},
                                       constant_tail={'/'.join(r['task']): [q['constant_tail'] for q in r['levels']] for r in rows})), indent=0))
        return None
    if not PROTOCOL.exists():
        raise SystemExit('not registered')
    proto = json.loads(PROTOCOL.read_text())
    if set(proto['input_sha256']) != {str(q) for q in input_paths()} or any(sha(k) != v for k, v in proto['input_sha256'].items()):
        raise SystemExit('inputs differ from registration')
    out = Path(a.output); (out/'cases').mkdir(parents=True, exist_ok=False)
    jobs = [('reference', t) for t in REFERENCES]+[('batch', t, list(range(HISTORIES))) for t in tasks()]
    rows, refs, failures = execute(jobs, out, a.workers, {})
    rows.sort(key=lambda r: tasks().index(tuple(r['task']))); refs.sort(key=lambda r: str(r['case']))
    write_json(out/'rows.json', jsonable(rows)); write_json(out/'references.json', jsonable(refs))
    cases = Cases(out); result = dict(version='commitment-speed-v1', failures=failures)
    if not failures:
        g, values = gates(rows, refs, start, cases); g['replay_identity'] = prefix_identity(cases); g['complete'] = len(rows) == len(tasks()) and len(refs) == len(REFERENCES)
        g['two_implementations'] = all(durations(committed_series(cases(t)['cls'][li]), cases(t)['times']) == loop_durations(cases(t)['cls'][li], cases(t)['times']) for t in tasks() for li in (0, 1))
        it = items(cases)
        result.update(gates=g, gate_values=values, qualified=all(g.values()), items={k: v for k, v in it['level0'].items() if k != 'values'},
                      items_coarse={k: v for k, v in it['level1'].items() if k != 'values'}, item_values=it['level0']['values'],
                      all_batches={name_of(t): describe(cases(t), cases(t)['gains'], 0) for t in tasks()},
                      same_fate_with_and_without_noise={k: float((cases((k, 'b', 'main'))['cls'][0][-1] == cases((k, 'c', 'main'))['cls'][0][-1]).mean()) for k in KINETICS})
    else:
        result.update(gates=dict(complete=False), qualified=False)
    result.update(wall_seconds=time.time()-started, python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform(),
                  protocol_sha256=sha(PROTOCOL))
    write_json(out/'result.json', jsonable(result))
    return result


if __name__ == '__main__':
    main()
