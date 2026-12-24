"""noise-gain-map-v1: with the same ERK gains and fresh noise, does a cell take the same fate again?

Published circuit (A = 0, 16-cell shared pool) from its coexpressing state; the kinetics switch at t = 0. Noise law, integrator and paired
timesteps are those of high_both_progenitor (its Batch, unchanged; the system size Omega is set on that module inside each job).
48 histories per batch = 6 gain vectors x 8 noise replicates. Protocol: docs/noise_gain_map_protocol.json (design: docs/noise_gain_map_protocol_DRAFT.md).

Modes:
  smoke        short run on pilot seeds; prints that each step ran and structural checks only
  feasibility  full-length runs on pilot seeds for the numerically hard batches; prints gate values only
  run          refuses without the protocol or with changed inputs
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import resource
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import solve_ivp

from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
from embryo.reporting import write_json

PROTOCOL = H.REPO/'docs/noise_gain_map_protocol.json'
REPLAY_CASE = H.OUTROOT/'commitment-speed-v1/cases/kin2x0.5-b-main.npz'
SEED, PILOT_SEED = 20261205, 20261206
KINETICS = ('none', 'kin2x0.5', 'vsn1x2')
OMEGAS = (25, 100, 400)
CVS = (0., .05, .10, .20)
VECTORS, REPLICATES = 6, 8
HISTORIES = VECTORS*REPLICATES
NOISE_UNITS, TAIL_UNITS = 60, 240
REF_POINT = (100, .10)
DIAGONALS = (((.05, 100), (.10, 25)), ((.05, 400), (.10, 100), (.20, 25)), ((.10, 400), (.20, 100)))
LIMITS = dict(M.LIMITS, null_share=.08)
V_RANGE = (.1, .9)


# ---------------------------------------------------------------- tasks and streams
def tasks():
    return [(k, o, c) for k in KINETICS for o in OMEGAS for c in CVS]


def name_of(task):
    return f'{task[0]}-O{task[1]}-CV{task[2]:.2f}'


def gain_matrix(cv, seed, histories):
    """One gain vector per block of REPLICATES histories, the same normals at every CV."""
    return np.stack([H.X.lognormal(np.random.default_rng([seed, 1, h//REPLICATES]), cv, H.N0) for h in histories])


@contextmanager
def system_size(omega):
    old, H.OMEGA = H.OMEGA, float(omega)
    try:
        yield
    finally:
        H.OMEGA = old


# ---------------------------------------------------------------- batch
def integrate(kinetics, omega, gains, histories, seed, noise_units, total_units, noise_on=True, capture=False):
    """Main-form batch at both timesteps; noise stream [seed, 7, history, cell], shared by every batch."""
    histories = list(histories); n = len(histories); fac = M.factors(kinetics); start = M.start_point(); p, l = M.modify(fac); pub = H.params()
    with system_size(omega):
        lev = [H.Batch(p, l, start['state'], start['F'], gains, np.zeros((n, H.N0)), dt, noise_on) for dt in (H.FINE, 2*H.FINE)]
        gens = [[np.random.default_rng([seed, 7, h, c]) for c in range(H.N0)] for h in histories]
        T = M.sample_times(noise_units, total_units); S = len(T); cls = np.full((2, S, n, H.N0), -1, np.int8); GN = np.empty((2, S, n, H.N0, 2), np.float32)
        st = np.empty((2, total_units, n, 4*H.N0+1)) if capture else None
        def record(s):
            for li in (0, 1):
                cls[li, s] = M.classes(pub, lev[li].x); GN[li, s] = lev[li].x[..., :2]
        record(0); tsamp = 1
        for u in range(total_units):
            mask = np.full(n, bool(noise_on and u < noise_units)); z = None
            if mask.any():
                z = np.empty((H.PER_UNIT, n, H.N0, 3))
                for hi in range(n):
                    for c in range(H.N0):
                        z[:, hi, c] = gens[hi][c].standard_normal((H.PER_UNIT, 3))
            for k in range(H.PER_UNIT):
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
    return lev, cls, GN, T, st


def run_batch(task, out_dir=None, seed=SEED, noise_units=NOISE_UNITS, total_units=NOISE_UNITS+TAIL_UNITS, histories=None, capture=False):
    kinetics, omega, cv = task; histories = list(range(HISTORIES)) if histories is None else list(histories)
    started = time.monotonic(); gains = gain_matrix(cv, seed, histories)
    lev, cls, GN, T, st = integrate(kinetics, omega, gains, histories, seed, noise_units, total_units, capture=capture)
    nend = int(np.flatnonzero(T == noise_units)[0]); scale = M.scale_bounds(M.factors(kinetics)); rows = []
    for li, b in enumerate(lev):
        end = cls[li, -1]
        rows.append(dict(level=li, end_cls=end.tolist(), noise_end_cls=cls[li, nend].tolist(), end_G=b.x[..., 0].tolist(), end_N=b.x[..., 1].tolist(),
                         constant_tail=bool(total_units < noise_units+101 or (cls[li, -101:] == end[None]).all()), budget=float(b.max_budget.max()),
                         hit_fraction=float((b.hits/np.maximum(b.cell_steps, 1)).max()), projection_rate=float((b.correction/(H.N0*total_units*scale)).max())))
    row = dict(task=list(task), histories=histories, noise=True, units=total_units, noise_units=noise_units, gains=gains.tolist(), levels=rows, seconds=time.monotonic()-started)
    if out_dir is not None:
        path = Path(out_dir)/'cases'/f'{name_of(task)}.npz'
        np.savez_compressed(path, cls=cls, GN=GN, times=T, histories=np.array(histories), gains=gains)
        row.update(file=f'cases/{path.name}', sha=hashlib.sha256(path.read_bytes()).hexdigest())
    return (row, st) if capture else row


def replay(histories=(0, 1)):
    """commitment-speed-v1's main arm (Omega 100, its seed and gains) reproduced by this integrator: worst difference in saved classes and levels."""
    with np.load(REPLAY_CASE) as a:
        old = {k: a[k][..., list(histories), :] if k == 'cls' else a[k][:, :, list(histories)] if k == 'GN' else a[k] for k in ('cls', 'GN', 'times')}
    gains = np.stack([M.gain_vector('b', h, M.SEED) for h in histories])
    _, cls, GN, T, _ = integrate('kin2x0.5', 100, gains, histories, M.SEED, M.NOISE_UNITS, M.NOISE_UNITS+M.TAIL_UNITS)
    return dict(classes=bool(np.array_equal(cls, old['cls'])), levels=bool(np.array_equal(GN, old['GN'])), times=bool(np.array_equal(T, old['times'])))


# ---------------------------------------------------------------- deterministic references
REFERENCES = tuple((k, .20) for k in KINETICS)+(('none', 0.),)


def reference(case, seed=SEED, vector=0, rtol=M.RTOL, atol=M.ATOL):
    """Noise-off Euler (both levels) against BDF and Radau at every unit for one gain vector."""
    kinetics, cv = case; h = vector*REPLICATES; gains = gain_matrix(cv, seed, [h]); fac = M.factors(kinetics); p, l = M.modify(fac); start = M.start_point(); total = NOISE_UNITS+TAIL_UNITS
    _, _, _, _, st = integrate(kinetics, 100, gains, [h], seed, NOISE_UNITS, total, noise_on=False, capture=True); em = st[:, :, 0]
    def rhs(t, s):
        dx, dF, _ = H.drift(p, l, s[:4*H.N0].reshape(H.N0, 4), s[4*H.N0], np.zeros(H.N0), gains[0]); return np.r_[dx.ravel(), dF]
    y0 = np.r_[np.tile(start['state'], H.N0), start['F']]; sol, ok = {}, {}
    for m in ('BDF', 'Radau'):
        r = solve_ivp(rhs, (0., total), y0, method=m, t_eval=np.arange(1, total+1, dtype=float), rtol=rtol, atol=atol, max_step=1.); sol[m], ok[m] = r.y.T, bool(r.success)
    sc = np.r_[np.tile(M.scale_bounds(fac), H.N0), start['F']]; out = dict(case=[kinetics, cv], success=ok)
    out['solver_difference'] = float(np.abs((sol['BDF']-sol['Radau'])/sc).max())
    out['em_difference'] = [float(np.abs((em[li]-sol['BDF'])/sc).max()) for li in (0, 1)]
    out['em_endpoint'] = [float(np.abs((em[li][-1]-sol['BDF'][-1])/sc).max()) for li in (0, 1)]
    cl = lambda y: M.classes(H.params(), y[:, :4*H.N0].reshape(len(y), H.N0, 4)); ref = cl(sol['BDF']); same = [cl(em[li]) == ref for li in (0, 1)]
    out['class_agreement'] = [float(q.mean()) for q in same]; out['end_classes_equal'] = [bool(q[-1].all()) for q in same]
    out['order_ratio'] = out['em_difference'][1]/out['em_difference'][0] if out['em_difference'][0] > 1e-4 else None
    return out


# ---------------------------------------------------------------- readouts
def blocks(end):
    """(vectors, replicates, cells) class array of a batch."""
    return np.asarray(end).reshape(VECTORS, REPLICATES, H.N0)


def gain_share(end):
    """Two-way (cells x replicates) intraclass correlation of the N and G indicators, sums of squares pooled over vectors and indicators."""
    B = blocks(end); n, R = H.N0, REPLICATES; ssb = sse = 0.
    for k in (0, 1):
        for y in (B == k).astype(float):                      # y: replicates x cells
            g, c, r = y.mean(), y.mean(0), y.mean(1); ssb += R*((c-g)**2).sum(); sse += ((y-c[None, :]-r[:, None]+g)**2).sum()
    msb, mse = ssb/(2*VECTORS*(n-1)), sse/(2*VECTORS*(n-1)*(R-1)); d = msb+(R-1)*mse
    return float((msb-mse)/d) if d > 1e-12 else None


def gain_share_loop(end):
    """Second implementation in plain Python from the two-way table, replicate effect removed by explicit residuals."""
    E = np.asarray(end).tolist(); R, n = REPLICATES, H.N0; ssb = sse = 0.; msb_dof = mse_dof = 0
    for v in range(VECTORS):
        table = [E[v*R+r] for r in range(R)]
        for k in (0, 1):
            y = [[1. if table[r][c] == k else 0. for c in range(n)] for r in range(R)]; tot = sum(map(sum, y)); g = tot/(R*n)
            cm = [sum(y[r][c] for r in range(R))/R for c in range(n)]; rm = [sum(y[r])/n for r in range(R)]
            ssb += R*sum((x-g)**2 for x in cm); sse += sum((y[r][c]-cm[c]-rm[r]+g)**2 for r in range(R) for c in range(n)); msb_dof += n-1; mse_dof += (n-1)*(R-1)
    msb, mse = ssb/msb_dof, sse/mse_dof; d = msb+(R-1)*mse
    return (msb-mse)/d if d > 1e-12 else None


def composition(end):
    """Variance of the N count over replicates of a vector / binomial variance at that vector's N fraction; mean over vectors in V_RANGE."""
    v = []
    for B in blocks(end) == 0:
        n = B.sum(1); p = n.mean()/H.N0
        if V_RANGE[0] <= p <= V_RANGE[1]:
            v.append(float(n.var(ddof=1)/(H.N0*p*(1-p))))
    return (float(np.mean(v)) if v else None), len(v)


def describe(case, li):
    cls, T, gains = case['cls'][li], case['times'], case['gains']; end = cls[-1]; s = M.committed_series(cls); d, t90 = M.durations(s, T); auc, n = M.gain_auc(end, gains)
    nend = int(np.flatnonzero(T == NOISE_UNITS)[0]) if (T == NOISE_UNITS).any() else len(T)-1
    v, vn = composition(end)
    return dict(S=gain_share(end), S_noise_end=gain_share(cls[nend]), V=v, V_vectors=vn, both=M.both_fraction(end), n_share=float((end == 0).mean()), committed_end=float(s[-1]),
                T90=t90, gain_auc=auc, gain_auc_n=n, changed_lineage=changed_lineage(cls), class_fractions=[float((end == k).mean()) for k in range(4)])


def changed_lineage(cls):
    """Share of cells that end in a lineage other than the one they first entered."""
    S, h, n = cls.shape; m = c = 0
    for a in range(h):
        for b in range(n):
            e = cls[:, a, b]; k = np.flatnonzero((e == 0) | (e == 1))
            if k.size and e[-1] in (0, 1):
                m += 1; c += e[k[0]] != e[-1]
    return c/m if m else None


def collapse(S):
    """Number of kinetics in which every diagonal's S range is at most 0.15 (S: task -> value)."""
    ok = 0
    for k in KINETICS:
        good = True
        for d in DIAGONALS:
            v = [S[(k, o, c)] for c, o in d]
            good &= all(x is not None for x in v) and max(v)-min(v) <= .15
        ok += good
    return ok


def items(cases):
    out = {}
    for li in (0, 1):
        D = {t: describe(cases(t), li) for t in tasks()}; S = {t: D[t]['S'] for t in tasks()}; o, c = REF_POINT
        get = lambda k, om=o, cv=c: S[(k, om, cv)]; kin = KINETICS
        ge = lambda x, y: x is not None and x >= y; le = lambda x, y: x is not None and x <= y
        I3 = get('none') is not None and get('kin2x0.5') is not None and get('none') > get('kin2x0.5')
        out[f'level{li}'] = dict(
            I1=ge(get('vsn1x2'), .50), I2=le(get('kin2x0.5'), .35), I3=I3, I4=all(le(get(k, 100, .05), .50) for k in kin), I5=collapse(S) >= 2,
            I6=all(D[('kin2x0.5', om, 0.)]['both'] >= .75 for om in OMEGAS), I7=D[('vsn1x2', 400, 0.)]['both'] >= .75, I8=D[('none', 400, 0.)]['both'] <= .25,
            I9=all(le(D[(k, 100, .10)]['V'], .5) for k in kin),
            I10=all(get(k, 400, .10) is not None and get(k, 25, .10) is not None and get(k, 400, .10) > get(k, 25, .10) for k in kin), collapse=collapse(S))
        out[f'level{li}']['values'] = {name_of(t): D[t] for t in tasks()}
    return out


# ---------------------------------------------------------------- gates
def gates(rows, refs, start, cases, rep=None):
    lv = [v for r in rows for v in r['levels']]; fc = M.fine_coarse(rows, None)
    g = dict(start_residual=start['residual'] <= LIMITS['start_residual'], start_stable=start['antisymmetric_max_real'] < 0 and start['homogeneous_max_real'] < 0,
             start_coexpressing=int(M.classes(H.params(), np.array([start['state']]))[0]) == 2, budget=max(v['budget'] for v in lv) <= LIMITS['budget'],
             projection_hits=max(v['hit_fraction'] for v in lv) <= LIMITS['projection_hit_fraction'], projection_rate=max(v['projection_rate'] for v in lv) <= LIMITS['normalized_projection_rate'],
             constant_tail=all(v['constant_tail'] for r in rows for v in r['levels']), fine_coarse_end=fc['end'] <= LIMITS['fine_coarse_band_fraction'],
             fine_coarse_noise_end=fc['noise_end'] <= LIMITS['fine_coarse_band_fraction'], fine_coarse_mean_GN=fc['mean_GN'] <= LIMITS['fine_coarse_mean_GN'])
    nulls = {name_of(tuple(r['task'])): [gain_share(v['end_cls']) for v in r['levels']] for r in rows if r['task'][2] == 0. and len(r['histories']) == HISTORIES}
    if nulls:
        g['null_share'] = all(s is None or abs(s) <= LIMITS['null_share'] for q in nulls.values() for s in q)
    blocks_ok = True
    for r in rows:
        G = np.array(r['gains']).reshape(-1, REPLICATES, H.N0) if len(r['histories']) % REPLICATES == 0 else None
        if G is not None:
            blocks_ok &= bool((G == G[:, :1]).all()) and (r['task'][2] == 0. or len({tuple(q[0]) for q in G}) == len(G))
    g['replicate_gains'] = blocks_ok
    values = dict(fc, budget=max(v['budget'] for v in lv), hit_fraction=max(v['hit_fraction'] for v in lv), projection_rate=max(v['projection_rate'] for v in lv), null_share=nulls)
    if rep is not None:
        g['replay_identity'] = all(rep.values())
    if refs:
        g['reference_endpoint'] = all(max(r['em_endpoint']) <= LIMITS['reference_endpoint'] and all(r['end_classes_equal']) for r in refs)
        g['reference_class_agreement'] = all(min(r['class_agreement']) >= LIMITS['reference_class_agreement'] for r in refs)
        g['reference_order'] = all(r['order_ratio'] is None or LIMITS['reference_order'][0] <= r['order_ratio'] <= LIMITS['reference_order'][1] for r in refs)
        g['reference_solver'] = all(r['solver_difference'] <= LIMITS['reference_solver'] and all(r['success'].values()) for r in refs)
        values.update(reference_endpoint=max(max(r['em_endpoint']) for r in refs), reference_transient=max(max(r['em_difference']) for r in refs),
                      reference_class_agreement=min(min(r['class_agreement']) for r in refs), reference_order=[r['order_ratio'] for r in refs], reference_solver=max(r['solver_difference'] for r in refs))
    return {k: bool(v) for k, v in g.items()}, values


def normals_shared(rows):
    """The same standardised normals underlie every CV and Omega of a seed (gain vectors recovered by inverting the lognormal)."""
    ref = None
    for r in rows:
        cv = r['task'][2]
        if cv == 0.:
            continue
        s = np.sqrt(np.log(1+cv**2)); z = (np.log(np.array(r['gains']))+s**2/2)/s
        if ref is None:
            ref = z
        elif np.abs(z-ref).max() > 1e-9:
            return False
    return ref is not None


# ---------------------------------------------------------------- assembly
def input_paths():
    return [M.CANDIDATES, REPLAY_CASE]


def run_job(job, out_dir, kw):
    resource.setrlimit(resource.RLIMIT_AS, (8*2**30, 8*2**30))
    if job[0] == 'reference':
        return dict(reference=reference(job[1], **kw.get('ref', {})))
    if job[0] == 'replay':
        return dict(replay=replay())
    return dict(row=run_batch(job[1], out_dir, **kw.get('batch', {})))


def execute(jobs, out, workers, kw):
    rows, refs, reps, failures = [], [], [], []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('fork')) as ex:
        futs = {ex.submit(run_job, j, str(out), kw): j for j in jobs}
        for f in as_completed(futs):
            try:
                r = f.result()
                if 'reference' in r: refs.append(r['reference'])
                elif 'replay' in r: reps.append(r['replay'])
                else: rows.append(r['row'])
            except Exception as e:              # preserved, not rescued
                failures.append(dict(job=[str(x) for x in futs[f]], error=repr(e)))
    return rows, refs, reps, failures


FEASIBILITY = (('kin2x0.5', 25, .20), ('none', 25, 0.), ('vsn1x2', 25, .20), ('none', 400, .20), ('kin2x0.5', 400, 0.), ('vsn1x2', 400, .05), ('none', 100, .05))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'feasibility', 'run'), required=True); ap.add_argument('--output'); ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args(argv); started = time.time(); start = M.start_point()
    if a.mode == 'smoke':
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'cases').mkdir()
            kw = dict(seed=PILOT_SEED, noise_units=2, total_units=3)
            rows = [run_batch(t, out, **kw) for t in tasks()]; cases = Cases(out)
            for r in rows:
                t = tuple(r['task']); c = cases(t); describe(c, 0)
                if gain_share(c['cls'][0][-1]) != gain_share_loop(c['cls'][0][-1]) and abs((gain_share(c['cls'][0][-1]) or 0)-(gain_share_loop(c['cls'][0][-1]) or 0)) > 1e-12:
                    raise RuntimeError('gain share implementations differ')
            g, v = gates(rows, [], start, cases)
        print(json.dumps(dict(batches=len(rows), normals_shared=normals_shared(rows), start_gates={k: g[k] for k in g if k.startswith('start')}, replicate_gains=g['replicate_gains'], seconds=round(time.time()-started, 1))))
        return None
    if a.mode == 'feasibility':
        jobs = [('reference', c) for c in REFERENCES]+[('replay', None)]+[('batch', t) for t in FEASIBILITY]; kw = dict(batch=dict(seed=PILOT_SEED), ref=dict(seed=PILOT_SEED))
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'cases').mkdir(); rows, refs, reps, fail = execute(jobs, out, a.workers, kw); g, v = gates(rows, refs, start, None, reps[0] if reps else None)
        v = {k: x for k, x in v.items() if k != 'null_share'}
        print(json.dumps(M.jsonable(dict(gates=g, values=v, null_share_rows=sum(r['task'][2] == 0. for r in rows), failures=fail, seconds=time.time()-started, batch_seconds={name_of(tuple(r['task'])): r['seconds'] for r in rows},
                                         references={'/'.join(map(str, r['case'])): dict(solver=r['solver_difference'], em=r['em_difference'], end=r['em_endpoint'], agree=r['class_agreement'], ratio=r['order_ratio']) for r in refs},
                                         constant_tail={name_of(tuple(r['task'])): [q['constant_tail'] for q in r['levels']] for r in rows}, normals_shared=normals_shared(rows))), indent=0))
        return None
    if not PROTOCOL.exists():
        raise SystemExit('not registered')
    proto = json.loads(PROTOCOL.read_text())
    if set(proto['input_sha256']) != {str(q) for q in input_paths()} or any(M.sha(k) != v for k, v in proto['input_sha256'].items()):
        raise SystemExit('inputs differ from registration')
    out = Path(a.output); (out/'cases').mkdir(parents=True, exist_ok=False)
    jobs = [('reference', c) for c in REFERENCES]+[('replay', None)]+[('batch', t) for t in tasks()]
    rows, refs, reps, failures = execute(jobs, out, a.workers, {})
    rows.sort(key=lambda r: tasks().index(tuple(r['task']))); refs.sort(key=lambda r: str(r['case']))
    write_json(out/'rows.json', M.jsonable(rows)); write_json(out/'references.json', M.jsonable(refs))
    cases = Cases(out); result = dict(version='noise-gain-map-v1', failures=failures)
    if not failures:
        g, values = gates(rows, refs, start, cases, reps[0] if reps else dict(missing=False))
        g['normals_shared'] = normals_shared(rows); g['complete'] = len(rows) == len(tasks()) and len(refs) == len(REFERENCES) and len(reps) == 1
        two = [(gain_share(cases(t)['cls'][li][-1]), gain_share_loop(cases(t)['cls'][li][-1])) for t in tasks() for li in (0, 1)]
        g['two_implementations'] = all((x is None) == (y is None) and (x is None or abs(x-y) <= 1e-12) for x, y in two)
        it = items(cases)
        result.update(gates=g, gate_values=values, qualified=all(g.values()), items={k: v for k, v in it['level0'].items() if k.startswith('I')}, items_coarse={k: v for k, v in it['level1'].items() if k.startswith('I')},
                      collapse_kinetics=it['level0']['collapse'], all_batches=it['level0']['values'])
    else:
        result.update(gates=dict(complete=False), qualified=False)
    result.update(wall_seconds=time.time()-started, python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform(), protocol_sha256=M.sha(PROTOCOL))
    write_json(out/'result.json', M.jsonable(result))
    return result


class Cases:
    def __init__(self, out):
        self.out, self.cache = Path(out), {}

    def __call__(self, task):
        f = f'cases/{name_of(task)}.npz'
        if f not in self.cache:
            with np.load(self.out/f) as a:
                self.cache[f] = {k: a[k] for k in a.files}
        return self.cache[f]


if __name__ == '__main__':
    main()
