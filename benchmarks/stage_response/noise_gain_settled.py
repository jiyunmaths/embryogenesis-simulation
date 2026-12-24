"""noise-gain-settled-v1: noise-gain-map-v1 with the tail extended to t = 600 and a check that every history is at rest.

Part A repeats v1 on its own seed (bitwise v1 up to t = 300, so not blind); Part B is the same design on a fresh seed. Batches, streams, readouts and items are
noise_gain_map's, imported unchanged. Design: docs/noise_gain_settled_protocol_DRAFT.md; build choices: docs/noise_gain_settled_build_notes.md.

Modes:
  smoke        short run on pilot seeds; prints that each step ran and structural checks only
  feasibility  full-length runs on the pilot seed for the slowest pilot batches; prints gate values only
  run          refuses without the protocol or with changed inputs
"""
from __future__ import annotations

import argparse
import json
import platform
import resource
import sys
import tempfile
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
from benchmarks.stage_response import noise_gain_map as Q
from embryo.reporting import write_json

PROTOCOL = H.REPO/'docs/noise_gain_settled_protocol.json'
V1 = H.OUTROOT/'noise-gain-map-v1'
SEEDS = dict(A=Q.SEED, B=20261210)
PILOT_SEED = Q.PILOT_SEED
TOTAL, V1_TOTAL, CONTINUE_TO = 600, 300, 3000
CONT_RTOL, CONT_ATOL = 1e-10, 1e-12
LIMITS = dict(rest_rate=1e-6, rest_eigenvalue=-.001)
BOOTSTRAP, BOOTSTRAP_SEED = 2000, 20261209


@contextmanager
def horizon(total):
    """noise_gain_map.reference reads its run length from TAIL_UNITS."""
    old, Q.TAIL_UNITS = Q.TAIL_UNITS, total-Q.NOISE_UNITS
    try:
        yield
    finally:
        Q.TAIL_UNITS = old


def rebase(total):
    """Run-averaged checks (projection hits, projection rate, class agreement) are put back on v1's 300-unit basis, so added quiet units cannot loosen them."""
    return max(1., total/V1_TOTAL)


# ---------------------------------------------------------------- rest and continuation
def field(kinetics, gains):
    p, l = M.modify(M.factors(kinetics))
    def rhs(t, s):
        dx, dF, _ = H.drift(p, l, s[:4*H.N0].reshape(H.N0, 4), s[4*H.N0], np.zeros(H.N0), gains); return np.r_[dx.ravel(), dF]
    return rhs


def jacobian(f, y, h=1e-7):
    f0 = f(0., y); J = np.empty((y.size, y.size))
    for j in range(y.size):
        d = h*max(1., abs(y[j])); e = y.copy(); e[j] += d; J[:, j] = (f(0., e)-f0)/d
    return J


def settle(kinetics, states, gains, end_cls, to=CONTINUE_TO, t0=TOTAL):
    """Per level over histories: worst normalised rate and Jacobian real part at the end state, and whether the class there is the class at t = `to` (BDF)."""
    sc = np.r_[np.tile(M.scale_bounds(M.factors(kinetics)), H.N0), M.start_point()['F']]; pub, out = H.params(), []
    for li in (0, 1):
        rate, eig, ok, same = [], [], True, True
        for h, y in enumerate(states[li]):
            f = field(kinetics, gains[h]); rate.append(float(np.abs(f(0., y)/sc).max())); eig.append(float(np.linalg.eigvals(jacobian(f, y)).real.max()))
            r = solve_ivp(f, (float(t0), float(to)), y, method='BDF', rtol=CONT_RTOL, atol=CONT_ATOL, t_eval=[float(to)]); ok &= bool(r.success and r.y.size and np.isfinite(r.y).all())
            same &= bool(ok and (M.classes(pub, r.y[:4*H.N0, -1].reshape(H.N0, 4)) == np.asarray(end_cls[li][h])).all())
        out.append(dict(level=li, rate=max(rate), eigenvalue=max(eig), completed=ok, final_class=same))
    return out


def run_batch(task, out_dir=None, seed=SEEDS['B'], total_units=TOTAL, noise_units=Q.NOISE_UNITS, histories=None, to=CONTINUE_TO):
    row, st = Q.run_batch(task, out_dir, seed=seed, noise_units=noise_units, total_units=total_units, histories=histories, capture=True)
    started = time.monotonic(); gains = np.array(row['gains'])
    row['settle'] = settle(task[0], st[:, -1], gains, [lv['end_cls'] for lv in row['levels']], to=to, t0=total_units)
    for lv in row['levels']:
        lv['hit_fraction'] *= rebase(total_units); lv['projection_rate'] *= rebase(total_units)
    row['settle_seconds'] = time.monotonic()-started
    return row


def reference(case, seed, total=TOTAL):
    """v1's reference at the new horizon; class agreement is put back on v1's 300-unit basis (the disagreements counted against 300 units)."""
    with horizon(total):
        r = Q.reference(case, seed=seed)
    r['class_agreement_raw'] = r['class_agreement']; r['class_agreement'] = [1-(1-a)*rebase(total) for a in r['class_agreement_raw']]; r['seed'] = seed
    return r


# ---------------------------------------------------------------- readouts
def share_general(end, vectors):
    """noise_gain_map.gain_share for any number of vectors (8 replicates each)."""
    B = np.asarray(end).reshape(vectors, Q.REPLICATES, H.N0); n, R = H.N0, Q.REPLICATES; ssb = sse = 0.
    for k in (0, 1):
        for y in (B == k).astype(float):
            g, c, r = y.mean(), y.mean(0), y.mean(1); ssb += R*((c-g)**2).sum(); sse += ((y-c[None]-r[:, None]+g)**2).sum()
    msb, mse = ssb/(2*vectors*(n-1)), sse/(2*vectors*(n-1)*(R-1)); d = msb+(R-1)*mse
    return float((msb-mse)/d) if d > 1e-12 else None


def pooled_share(cases_a, cases_b, task, n=BOOTSTRAP):
    """S over the twelve vectors of both parts, with a 90% bootstrap over vectors (reported only)."""
    e = np.concatenate([np.asarray(c(task)['cls'][0][-1]) for c in (cases_a, cases_b)]); v = 2*Q.VECTORS; B = e.reshape(v, Q.REPLICATES, H.N0)
    rng = np.random.default_rng([BOOTSTRAP_SEED, Q.tasks().index(task)]); boot = [share_general(B[rng.integers(0, v, v)], v) for _ in range(n)]; boot = [x for x in boot if x is not None]
    return dict(S=share_general(e, v), low=float(np.quantile(boot, .05)) if boot else None, high=float(np.quantile(boot, .95)) if boot else None)


def late(case):
    """Last class change and share of cells whose class differs between t = 300 and the end, per level (reported only)."""
    T = case['times']; i = int(np.flatnonzero(T == V1_TOTAL)[0]) if (T == V1_TOTAL).any() else None; out = []
    for cls in case['cls']:
        d = (cls[1:] != cls[:-1]).any((1, 2)); k = np.flatnonzero(d)
        out.append(dict(last_change=float(T[1:][k[-1]]) if k.size else 0., changed_after_300=None if i is None else float((cls[i] != cls[-1]).mean())))
    return out


# ---------------------------------------------------------------- checks
def prefix_equal(case, old):
    """Saved classes, levels, gains and times up to t = 300 are bitwise v1's."""
    n = int(old['times'].size); m = case['times'][:n]
    return bool(np.array_equal(m, old['times']) and np.array_equal(case['cls'][:, :n], old['cls']) and np.array_equal(case['GN'][:, :n], old['GN']) and np.array_equal(case['gains'], old['gains']))


def prefix_gate(cases):
    v1 = Q.Cases(V1); return all(prefix_equal(cases(t), v1(t)) for t in Q.tasks())


def fresh_gate(cases_a, cases_b):
    """Part B is a different sample: gains differ at every CV > 0 and the CV-0 trajectories differ."""
    ok = True
    for t in Q.tasks():
        a, b = cases_a(t), cases_b(t); ok &= not np.array_equal(a['gains'], b['gains']) if t[2] > 0 else not np.array_equal(a['GN'], b['GN'])
    return bool(ok)


def rest_gates(rows):
    s = [x for r in rows for x in r['settle']]
    return (dict(rest_rate=max(x['rate'] for x in s) <= LIMITS['rest_rate'], rest_stable=max(x['eigenvalue'] for x in s) <= LIMITS['rest_eigenvalue'],
                 rest_completed=all(x['completed'] for x in s), final_class=all(x['final_class'] for x in s)),
            dict(rest_rate=max(x['rate'] for x in s), rest_eigenvalue=max(x['eigenvalue'] for x in s)))


def part_gates(rows, refs, start, cases, rep):
    g, v = Q.gates(rows, refs, start, cases, rep); rg, rv = rest_gates(rows); g.update({k: bool(x) for k, x in rg.items()}); v.update(rv)
    g['normals_shared'] = Q.normals_shared(rows); g['complete'] = len(rows) == len(Q.tasks()) and len(refs) == 2*len(Q.REFERENCES) and rep is not None
    two = [(Q.gain_share(cases(t)['cls'][li][-1]), Q.gain_share_loop(cases(t)['cls'][li][-1])) for t in Q.tasks() for li in (0, 1)]
    g['two_implementations'] = all((x is None) == (y is None) and (x is None or abs(x-y) <= 1e-12) for x, y in two)
    return g, v


# ---------------------------------------------------------------- assembly
def input_paths():
    return Q.input_paths()+[V1/'cases'/f'{Q.name_of(t)}.npz' for t in Q.tasks()]+[V1/'result.json']


def jobs_for(parts, refs=Q.REFERENCES, batches=None):
    return [('replay', None, None)]+[('reference', p, c) for p in parts for c in refs]+[('batch', p, t) for p in parts for t in (Q.tasks() if batches is None else batches)]


def run_job(job, out_dir, kw):
    resource.setrlimit(resource.RLIMIT_AS, (8*2**30, 8*2**30)); kind, part, arg = job; seed = kw.get('seeds', SEEDS).get(part)
    if kind == 'replay':
        return dict(replay=Q.replay())
    if kind == 'reference':
        return dict(reference=reference(arg, seed, **kw.get('ref', {})))
    return dict(part=part, row=run_batch(arg, Path(out_dir)/part, seed=seed, **kw.get('batch', {})))


def execute(jobs, out, workers, kw):
    rows, refs, reps, failures = {p: [] for p in 'AB'}, {p: [] for p in 'AB'}, [], []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('fork')) as ex:
        futs = {ex.submit(run_job, j, str(out), kw): j for j in jobs}
        for f in as_completed(futs):
            kind, part, _ = futs[f]
            try:
                r = f.result()
                if 'replay' in r: reps.append(r['replay'])
                elif 'reference' in r: refs[part].append(r['reference'])
                else: rows[part].append(r['row'])
            except Exception as e:              # preserved, not rescued
                failures.append(dict(job=[str(x) for x in futs[f]], part=part, kind=kind, error=repr(e)))
    return rows, refs, reps, failures


def blocks_part(failures, part):
    """Failures that stop a part: its own batch, or any shared job (replay, either part's reference)."""
    return [f for f in failures if f['kind'] != 'batch' or f['part'] == part]


FEASIBILITY = (('none', 100, .10), ('none', 100, .20), ('none', 400, .05), ('kin2x0.5', 25, .05), ('kin2x0.5', 400, .10), ('vsn1x2', 25, 0.), ('vsn1x2', 25, .05))


def assess(out, rows, refs, reps, failures, start):
    """Per-part gates, items and readouts, and the parts' comparison."""
    allrefs = refs['A']+refs['B']; res = dict(version='noise-gain-settled-v1', failures=failures, parts={}); cs = {p: Q.Cases(out/p) for p in 'AB'}; done = {}
    for p in 'AB':
        if blocks_part(failures, p):
            res['parts'][p] = dict(gates=dict(complete=False), qualified=False); continue
        g, v = part_gates(rows[p], allrefs, start, cs[p], reps[0] if reps else None); done[p] = True
        it = Q.items(cs[p]); res['parts'][p] = dict(gates=g, gate_values=v, items={k: x for k, x in it['level0'].items() if k.startswith('I')}, items_coarse={k: x for k, x in it['level1'].items() if k.startswith('I')},
                                                    collapse_kinetics=it['level0']['collapse'], all_batches=it['level0']['values'], late={Q.name_of(t): late(cs[p](t)) for t in Q.tasks()})
    if 'A' in done:
        res['parts']['A']['gates']['prefix'] = prefix_gate(cs['A'])
    if 'A' in done and 'B' in done:
        res['parts']['B']['gates']['fresh'] = fresh_gate(cs['A'], cs['B']); res['pooled'] = {Q.name_of(t): pooled_share(cs['A'], cs['B'], t) for t in Q.tasks() if t[2] > 0}
    elif 'B' in done:
        res['parts']['B']['gates']['fresh'] = all(not np.array_equal(Q.gain_matrix(c, SEEDS['A'], range(Q.HISTORIES)), Q.gain_matrix(c, SEEDS['B'], range(Q.HISTORIES))) for c in Q.CVS if c > 0)
    for p in done:
        res['parts'][p]['qualified'] = all(res['parts'][p]['gates'].values())
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'feasibility', 'run'), required=True); ap.add_argument('--output'); ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args(argv); started = time.time(); start = M.start_point()
    if a.mode == 'smoke':
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'B'/'cases').mkdir(parents=True)
            rows = [run_batch(t, out/'B', seed=PILOT_SEED, noise_units=2, total_units=3, to=10) for t in Q.tasks()[:3]+Q.tasks()[-3:]]; cases = Q.Cases(out/'B')
            g, v = Q.gates(rows, [], start, cases); rg, _ = rest_gates(rows)
            for r in rows:
                Q.describe(cases(tuple(r['task'])), 0)
        print(json.dumps(dict(batches=len(rows), start_gates={k: g[k] for k in g if k.startswith('start')}, replicate_gains=g['replicate_gains'], continuation=rg['rest_completed'], seconds=round(time.time()-started, 1))))
        return None
    if a.mode == 'feasibility':
        jobs = jobs_for(('B',), batches=FEASIBILITY); kw = dict(seeds=dict(B=PILOT_SEED))
        with tempfile.TemporaryDirectory() as d:
            out = Path(d); (out/'B'/'cases').mkdir(parents=True); rows, refs, reps, fail = execute(jobs, out, a.workers, kw); rows, refs = rows['B'], refs['B']
            g, v = Q.gates(rows, refs, start, None, reps[0] if reps else None); rg, rv = rest_gates(rows); g.update({k: bool(x) for k, x in rg.items()}); v.update(rv)
        v = {k: x for k, x in v.items() if k != 'null_share'}
        print(json.dumps(M.jsonable(dict(gates=g, values=v, failures=fail, seconds=time.time()-started, batch_seconds={Q.name_of(tuple(r['task'])): [r['seconds'], r['settle_seconds']] for r in rows},
                                         references={'/'.join(map(str, r['case'])): dict(solver=r['solver_difference'], em=r['em_difference'], end=r['em_endpoint'], agree=r['class_agreement'], ratio=r['order_ratio']) for r in refs},
                                         constant_tail={Q.name_of(tuple(r['task'])): [q['constant_tail'] for q in r['levels']] for r in rows},
                                         settle={Q.name_of(tuple(r['task'])): [[x['rate'], x['eigenvalue'], x['final_class']] for x in r['settle']] for r in rows}, normals_shared=Q.normals_shared(rows))), indent=0))
        return None
    if not PROTOCOL.exists():
        raise SystemExit('not registered')
    proto = json.loads(PROTOCOL.read_text())
    if set(proto['input_sha256']) != {str(q) for q in input_paths()} or any(M.sha(k) != v for k, v in proto['input_sha256'].items()):
        raise SystemExit('inputs differ from registration')
    out = Path(a.output)
    for p in 'AB':
        (out/p/'cases').mkdir(parents=True, exist_ok=False)
    rows, refs, reps, failures = execute(jobs_for('AB'), out, a.workers, {})
    for p in 'AB':
        rows[p].sort(key=lambda r: Q.tasks().index(tuple(r['task']))); refs[p].sort(key=lambda r: str(r['case'])); write_json(out/p/'rows.json', M.jsonable(rows[p])); write_json(out/p/'references.json', M.jsonable(refs[p]))
    result = assess(out, rows, refs, reps, failures, start)
    result.update(wall_seconds=time.time()-started, python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform(), protocol_sha256=M.sha(PROTOCOL))
    write_json(out/'result.json', M.jsonable(result))
    return result


if __name__ == '__main__':
    main()
