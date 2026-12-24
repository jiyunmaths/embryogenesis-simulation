"""noisy-pulse-v1: tissue-wide and single-cell ligand pulses on Codex's formed preparations, with the formation noise left on.

Start states, origin tags, parameters, pool and timesteps are fresh_feedback_pulse's and fresh_reverse_pulse's, read only. The update is theirs with two additions: perceived ligand per cell and noise strength
as an argument. Design: docs/noisy_pulse_protocol_DRAFT.md; build choices: docs/noisy_pulse_build_notes.md.

Modes:
  smoke        a few short histories on the pilot seed; structural checks only
  feasibility  full-length histories on the pilot seed for part of the design; prints gate values only, no fate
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
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy
from numba import njit
from scipy.integrate import solve_ivp

from benchmarks.stage_response import fresh_feedback_pulse as P
from benchmarks.stage_response import fresh_reverse_pulse as R
from benchmarks.stage_response.candidate1_subsets import hill4
from embryo.noise_formation import activity_bands
from embryo.reporting import write_json

REPO = P.ROOT
PROTOCOL = REPO/'docs/noisy_pulse_protocol.json'
OUTROOT = P.OUT.parent
SEED, PILOT_SEED = 20261212, 20261211
OMEGAS, REPLICATES, CELLS = (100, 400), 5, P.CELLS
FINE, STEPS = P.FINE, round(1/P.FINE)                    # fine steps per model unit
NOISE, TOTAL, CONTINUE_TO = 200, 600, 3000               # units after withdrawal
LIVE, HIGH, LOW = -1., .2, 0.
ARMS = {'sham': (None, 48, None), 'high48': (HIGH, 48, None), 'low24': (LOW, 24, None), 'one_high48': (HIGH, 48, 0), 'one_low24': (LOW, 24, 1), 'fresh': (None, 48, None)}
TAGGED = {'high48': 0, 'low24': 1}                       # class whose memory is measured after a whole-tissue pulse (0 NANOG, 1 GATA6)
PULSED = {'one_high48': 1, 'one_low24': 0}               # class the pulse pushes the target to
LIMITS = dict(budget=1e-10, projection=.05, fine_coarse=.03, rest_rate=1e-6, rest_eigenvalue=-.001, memory_null=.03)
SHUFFLES, SHUFFLE_SEED, BOOTSTRAP, BOOTSTRAP_SEED = 1000, 20261213, 2000, 20261214
REPORT_TIMES = (60, 200)
EDGE = 1e-12                                             # lines include their edges, also after averaging in floating point


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------- model
@njit(nogil=True)
def advance(x, ligand, z, omega, cue, dt, pars, steps):
    """The parent's intact-feedback update; `cue` < 0 means the live pool, `omega` 0 means no noise (dividing by Omega, as the parent does, keeps Omega 100 bitwise equal)."""
    (vg1, vg2, vn1, vn2, vr1, vr2, va, vin, kg, kn, kr, ke, kgg, kng, ken, knn, kgn, kgr, knr, kd, ka, ki, vf, kf, kdf, basal) = pars
    ke3, ken3 = ke**3, ken**3
    kgg4, kng4, knn4, kgn4, kf4 = kgg**4, kng**4, knn**4, kgn**4, kf**4
    produced = lost = 0.
    clips = 0
    for step in range(steps):
        source = 0.
        for c in range(len(x)):
            g, n, r, e = x[c]
            e3 = e**3
            lig = ligand if cue[c] < 0 else cue[c]
            pg = (vg1*e3/(ke3+e3)+vg2*hill4(g, kgg4))*(1-hill4(n, kng4))
            pn = (vn1*(1-e3/(ken3+e3))+vn2*hill4(n, knn4))*(1-hill4(g, kgn4))
            pr = vr2*g/(kgr+g)+vr1*(1-n/(knr+n))
            dg, dn, dr = kg*g, kn*n, kr*r
            de = va*r*lig/(lig+kd)*(1-e)/(ka+1-e)-vin*e/(ki+e)
            source += basal+vf*hill4(n, kf4)
            g, n, r, e = g+dt*(pg-dg), n+dt*(pn-dn), r+dt*(pr-dr), e+dt*de
            if omega > 0:
                g += np.sqrt(dt*(pg+dg)/omega)*z[step, c, 0]
                n += np.sqrt(dt*(pn+dn)/omega)*z[step, c, 1]
                r += np.sqrt(dt*(pr+dr)/omega)*z[step, c, 2]
            clips += int(g < 0)+int(n < 0)+int(r < 0)+int(e < 0)+int(e > 1)
            x[c, 0], x[c, 1], x[c, 2], x[c, 3] = max(0., g), max(0., n), max(0., r), min(1., max(0., e))
        added = dt*source/len(x)
        removed = dt*kdf*ligand
        ligand += added-removed
        produced += added
        lost += removed
    return ligand, produced, lost, clips


def classes(x):
    return activity_bands(x[..., 0], x[..., 1], P.BOUNDS)


def pulse_steps(hours):
    """Fine steps of a pulse, rounded to an even number so both timesteps cover it exactly."""
    n = round(hours/P.CLOCK/FINE)
    return n+n % 2


def cohort():
    """Codex's 40 fine-clock checkpoints: ids, start (40, 65) and origin tags (40, 16), 0 NANOG, 1 GATA6, -1 neither."""
    return R.source('fine')


def target_of(origins, k, cls):
    """The single-cell target of a preparation: the lowest-index tag of the class."""
    return int(np.flatnonzero(origins[k] == cls)[0])


def simulate(x0, pool0, cue, hours, omega, key, total=TOTAL, noise=NOISE, capture=False):
    """One tissue on both timesteps: exposure, `noise` noisy units after withdrawal, then quiet to `total`.

    omega None: noise off throughout. `cue`: perceived ligand per cell during the exposure (LIVE: the pool). Returns classes per unit after withdrawal (level, unit, cell), end states and diagnostics."""
    rng = np.random.default_rng(list(key))
    om = 0. if omega is None else float(omega)
    states = [np.array(x0, dtype=float), np.array(x0, dtype=float)]
    pools, tot = [float(pool0)]*2, np.zeros((2, 3))
    live, empty = np.full(CELLS, LIVE), np.empty((0, CELLS, 3))
    cls = np.empty((2, total, CELLS), np.int8)
    stream = None
    used = 0

    def go(n, c, noisy):
        nonlocal stream, used
        z = zc = empty
        if noisy and om > 0:
            z = rng.standard_normal((n, CELLS, 3))
            zc = (z[::2]+z[1::2])/np.sqrt(2)
            if stream is None:
                stream = z[0].ravel().copy()
        for lv, (zz, d) in enumerate(((z, 1), (zc, 2))):
            pools[lv], a, b, k = advance(states[lv], pools[lv], zz, om if noisy else 0., c, FINE*d, P.VALUES, n//d)
            tot[lv] += [a, b, k]
        used += n
    left, width = pulse_steps(hours), STEPS
    while left:
        n = min(left, width)
        go(n, cue, True)
        left -= n
    at_withdrawal = [s.copy() for s in states]
    for t in range(total):
        go(STEPS, live, t < noise)
        for lv in (0, 1):
            cls[lv, t] = classes(states[lv])
    out = dict(cls=cls, end=[(s.copy(), p) for s, p in zip(states, pools)], budget=[float(abs(p-pool0-tot[lv, 0]+tot[lv, 1])) for lv, p in enumerate(pools)], clip=[float(tot[lv, 2]/(CELLS*5*used/(lv+1))) for lv in (0, 1)], stream=stream)
    if capture:
        out['withdrawal'] = at_withdrawal
    return out


# ---------------------------------------------------------------- rest
def flat_rhs(y):
    """The noise-free rate of change of packed tissues (rows of 65)."""
    return P.rhs(y, (1., 1.), None)


def jacobian(y, h=1e-7):
    d = h*np.maximum(1., np.abs(y))
    return ((flat_rhs(y[None]+np.diag(d))-flat_rhs(y[None]))/d[:, None]).T


def rest(x, pool):
    """Largest normalised rate and largest real part of the Jacobian's eigenvalues at an end state."""
    y = np.r_[np.asarray(x).ravel(), pool]
    drift, _ = P.unpack(flat_rhs(y[None]))
    return float(np.abs(drift/P.BOUNDS).max()), float(np.linalg.eigvals(jacobian(y)).real.max())


def settle(x, pool, end_cls, t0=TOTAL, to=CONTINUE_TO):
    """Continue to t = `to` with BDF; True when it completes with finite states and the class there equals `end_cls`."""
    y = np.r_[np.asarray(x).ravel(), pool]
    r = solve_ivp(lambda t, s: flat_rhs(np.atleast_2d(s.T)).T.reshape(s.shape), (float(t0), float(to)), y, method='BDF', rtol=1e-10, atol=1e-12, t_eval=[float(to)], vectorized=True)
    if not (r.success and r.y.size and np.isfinite(r.y).all()):
        return False, False
    return True, bool((classes(r.y[:4*CELLS, -1].reshape(CELLS, 4)) == np.asarray(end_cls)).all())


# ---------------------------------------------------------------- readouts (cls: preparations x replicates x cells)
def both_groups(end):
    """Share of histories with at least two cells of each class (R)."""
    e = np.asarray(end)
    return float((((e == 0).sum(-1) >= 2) & ((e == 1).sum(-1) >= 2)).mean())


def both_groups_loop(end):
    e = np.asarray(end).reshape(-1, CELLS)
    return sum(int(list(h).count(0) >= 2 and list(h).count(1) >= 2) for h in e)/len(e)


def memory_by_prep(end, origins, cls):
    """Per preparation: P(end class cls | origin cls) - P(end class cls | the other tagged origin), replicates averaged."""
    e = np.asarray(end) == cls
    out = []
    for k in range(len(e)):
        own, other = origins[k] == cls, origins[k] == 1-cls
        out.append(e[k][:, own].mean()-e[k][:, other].mean())
    return np.array(out)


def memory(end, origins, cls):
    return float(memory_by_prep(end, origins, cls).mean())


def memory_loop(end, origins, cls):
    tot = 0.
    for k in range(len(end)):
        hits, n = [0, 0], [0, 0]
        for rep in range(len(end[k])):
            for c in range(CELLS):
                o = origins[k][c]
                if o < 0:
                    continue
                i = 0 if o == cls else 1
                n[i] += 1
                hits[i] += int(end[k][rep][c] == cls)
        tot += hits[0]/n[0]-hits[1]/n[1]
    return tot/len(end)


def kept(end, origins, cls):
    """Share of cells tagged `cls` that end in `cls`, preparations weighted equally (K)."""
    e = np.asarray(end) == cls
    return float(np.mean([e[k][:, origins[k] == cls].mean() for k in range(len(e))]))


def kept_loop(end, origins, cls):
    tot = 0.
    for k in range(len(end)):
        v = [int(end[k][rep][c] == cls) for rep in range(len(end[k])) for c in range(CELLS) if origins[k][c] == cls]
        tot += sum(v)/len(v)
    return tot/len(end)


def target_share(end, origins, pick, cls):
    """Share of (preparation, replicate) whose chosen target ends in `cls`."""
    return float(np.mean([(np.asarray(end)[k][:, target_of(origins, k, pick)] == cls).mean() for k in range(len(end))]))


def memory_null(end, origins, cls, n=SHUFFLES):
    """Mean M over shuffles of the origin labels among the tagged cells of each preparation."""
    rng = np.random.default_rng(SHUFFLE_SEED)
    tot = 0.
    for _ in range(n):
        o = np.array(origins)
        for k in range(len(o)):
            i = np.flatnonzero(o[k] >= 0)
            o[k, i] = rng.permutation(o[k, i])
        tot += memory(end, o, cls)
    return tot/n


def interval(end, origins, cls, n=BOOTSTRAP):
    m = memory_by_prep(end, origins, cls)
    rng = np.random.default_rng(BOOTSTRAP_SEED)
    b = m[rng.integers(0, len(m), (n, len(m)))].mean(1)
    return [float(np.quantile(b, .05)), float(np.quantile(b, .95))]


def items(end, origins):
    """K1-K9 from end classes: end[arm][omega] -> preparations x replicates x cells."""
    E = lambda arm, om=100: end[arm][om]
    r100, rf = both_groups(E('high48')), both_groups(E('fresh'))
    mh, ml, ml400 = memory(E('high48'), origins, TAGGED['high48']), memory(E('low24'), origins, TAGGED['low24']), memory(E('low24', 400), origins, TAGGED['low24'])
    ks = [kept(E('sham'), origins, c) for c in (0, 1)]
    one = {a: target_share(E(a), origins, 1-PULSED[a], PULSED[a]) for a in PULSED}
    whole = {a: target_share(E(a[4:]), origins, 1-PULSED[a], PULSED[a]) for a in PULSED}
    r400 = both_groups(E('high48', 400))
    ge, le = lambda x, y: x >= y-EDGE, lambda x, y: x <= y+EDGE
    it = dict(K1=ge(r100, .50), K2=le(abs(r100-rf), .15), K3=le(abs(mh), .10), K4=ge(ml, .50), K5=ge(ml400, .50), K6=ge(min(ks), .80),
              K7=all(ge(one[a], ks[PULSED[a]]-.10) for a in PULSED), K8=all(ge(one[a]-whole[a], .30) for a in PULSED), K9=le(r400, .25))
    v = dict(R_high48=r100, R_fresh=rf, R_high48_400=r400, M_high=mh, M_low=ml, M_low_400=ml400, K_sham_N=ks[0], K_sham_G=ks[1],
             **{f'{a}_target': one[a] for a in one}, **{f'{a[4:]}_whole_target': whole[a] for a in whole})
    return {k: bool(x) for k, x in it.items()}, v


# ---------------------------------------------------------------- jobs
def conditions():
    return [(arm, om) for arm in ARMS for om in OMEGAS]+[(arm, None) for arm in ARMS]


def start_for(arm, k, start, origins):
    x0, pool = start[k, :-1].reshape(CELLS, 4), float(start[k, -1])
    if arm == 'fresh':
        x0, pool = np.broadcast_to(P.X0, (CELLS, 4)).copy(), float(P.F0)
    value, hours, pick = ARMS[arm]
    cue = np.full(CELLS, LIVE)
    if value is not None:
        cue[slice(None) if pick is None else target_of(origins, k, pick)] = value
    return x0, pool, cue, hours


def run_job(job, seed=SEED, reps=REPLICATES, total=TOTAL, noise=NOISE, to=CONTINUE_TO):
    """One (arm, omega, preparation): all replicates (one without noise) on both timesteps, with rest and continuation checks."""
    resource.setrlimit(resource.RLIMIT_AS, (8*2**30, 8*2**30))
    arm, om, k = job
    ids, start, origins = cohort()
    out = dict(job=job, cls=[], coarse=[], rest=[], settle=[], budget=0., clip=0., streams=[])
    for rep in range(reps if om is not None else 1):
        x0, pool, cue, hours = start_for(arm, k, start, origins)
        s = simulate(x0, pool, cue, hours, om, (seed, int(ids[k]), rep), total, noise)
        out['cls'].append(s['cls'][0])
        out['coarse'].append(s['cls'][1])
        out['rest'].append([rest(x, p) for x, p in s['end']])
        out['settle'].append(settle(*s['end'][0], s['cls'][0, -1], t0=total, to=to))
        out['budget'], out['clip'] = max(out['budget'], *s['budget']), max(out['clip'], *s['clip'])
        out['streams'].append(s['stream'])
        if arm == 'fresh' and om is None:
            out['identical'] = bool(np.ptp(s['end'][0][0], axis=0).max() == 0 and np.ptp(s['end'][1][0], axis=0).max() == 0)
    for q in ('cls', 'coarse'):
        out[q] = np.array(out[q])
    return out


def execute(jobs, workers, kw):
    rows, failures = [], []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('fork')) as ex:
        futs = {ex.submit(run_job, j, **kw): j for j in jobs}
        for f in as_completed(futs):
            try:
                rows.append(f.result())
            except Exception as e:                # preserved, not rescued
                failures.append(dict(job=[str(x) for x in futs[f]], error=repr(e)))
    return rows, failures


# ---------------------------------------------------------------- checks
def kernel_check():
    """Bitwise equality with the parent's update (Omega 100, live pool) off equilibrium, and a cue equal to the pool reproduces the live-pool tissue for one step."""
    rng = np.random.default_rng(404)
    x, z = P.X0*rng.uniform(.4, 1.4, (CELLS, 4)), rng.standard_normal((64, CELLS, 3))
    a, b = x.copy(), x.copy()
    r = P.advance(a, .06, z, True, FINE, P.VALUES, P.ANCHOR, (1., 1.), 64)
    s = advance(b, .06, z, 100., np.full(CELLS, LIVE), FINE, P.VALUES, 64)
    ok = bool(np.array_equal(a, b) and r[0] == s[0] and r[1] == s[1] and r[2] == s[2] and r[3] == s[3])
    a, b = x.copy(), x.copy()
    advance(a, .06, z, 100., np.full(CELLS, LIVE), FINE, P.VALUES, 1)
    advance(b, .06, z, 100., np.full(CELLS, .06), FINE, P.VALUES, 1)
    return ok and bool(np.array_equal(a, b))


def codex_classes(arm, k, ids, origins):
    """Codex's +1440 h classes of all cells (fine clock, DOP853): the same preparation, arm and target."""
    if arm in ('sham', 'high48', 'low24'):
        with np.load(R.OUT/f'fine_DOP853_native_{arm}.npz') as z:
            return z['classes'][-1][k] if arm == 'sham' else z['follow'][-1][k]
    folder, cls = {'one_high48': ('single-nanog-pulse-v1', 0), 'one_low24': ('single-gata6-pulse-v1', 1)}[arm]
    t = target_of(origins, k, cls)
    for f in sorted((OUTROOT/folder).glob('fine_DOP853_*.npz')):
        with np.load(f) as z:
            i = np.flatnonzero((z['histories'] == ids[k]) & (z['targets'] == t))
            if i.size:
                return z['follow'][-1][int(i[0])]
    raise ValueError('no archived single-cell record')


def anchor_gate(rows):
    ids, _, origins = cohort()
    ok = {}
    for r in rows:
        arm, om, k = r['job']
        if om is None and arm != 'fresh':
            ok.setdefault(arm, []).append(bool(np.array_equal(r['cls'][0, -1], codex_classes(arm, k, ids, origins))))
    return all(len(v) == 40 and all(v) for v in ok.values()) and len(ok) == 5, {a: int(sum(v)) for a, v in ok.items()}


def stream_gate(rows):
    """Within a preparation and replicate every arm and Omega starts from the same normals; different preparations and replicates do not."""
    seen = {}
    for r in rows:
        arm, om, k = r['job']
        if om is None:
            continue
        for rep, s in enumerate(r['streams']):
            seen.setdefault((k, rep), []).append(np.asarray(s))
    if not seen:
        return False
    firsts = [v[0] for v in seen.values()]
    return all(np.array_equal(v[0], q) for v in seen.values() for q in v) and len({tuple(q) for q in firsts}) == len(firsts)


def stack(rows):
    """end[arm][omega] -> (preparations, replicates, cells) fine; the same for the coarse level; full class series in `series`."""
    end, coarse, series = {}, {}, {}
    for arm, om in conditions():
        sel = sorted((r for r in rows if r['job'][0] == arm and r['job'][1] == om), key=lambda r: r['job'][2])
        if not sel:
            continue
        series.setdefault(arm, {})[om] = np.stack([r['cls'] for r in sel])
        end.setdefault(arm, {})[om] = np.stack([r['cls'][:, -1] for r in sel])
        coarse.setdefault(arm, {})[om] = np.stack([r['coarse'][:, -1] for r in sel])
    return end, coarse, series


def gates(rows, origins, preps=40, reps=REPLICATES, anchor=True, nulls=True, complete=True):
    """Every check of the protocol. `anchor`, `nulls` and `complete` are off for feasibility, which runs part of the design. An incomplete run stops here."""
    g, v = {}, {}
    full = [(a, o, k) for a, o in conditions() for k in range(preps)]
    g['complete'] = sorted((r['job'] for r in rows), key=str) == sorted(full, key=str) and all(len(r['cls']) == (1 if r['job'][1] is None else reps) for r in rows)
    if complete and not g['complete']:
        return dict(complete=False), v
    end, coarse, series = stack(rows)
    g['kernel'] = kernel_check()
    if anchor:
        g['anchor'], v['anchor'] = anchor_gate(rows)
    g['identical_fresh'] = all(r.get('identical', False) for r in rows if r['job'][0] == 'fresh' and r['job'][1] is None)
    v['budget'], v['projection'] = max(r['budget'] for r in rows), max(r['clip'] for r in rows)
    g['budget'], g['projection'] = v['budget'] <= LIMITS['budget'], v['projection'] <= LIMITS['projection']
    tail = [np.concatenate([r['cls'][:, -101:], r['coarse'][:, -101:]]) for r in rows]
    g['constant_tail'] = all(bool((t == t[:, -1:]).all()) for t in tail)
    rates = [x for r in rows for rep in r['rest'] for x in rep]
    v['rest_rate'], v['rest_eigenvalue'] = max(q[0] for q in rates), max(q[1] for q in rates)
    g['rest_rate'], g['rest_stable'] = v['rest_rate'] <= LIMITS['rest_rate'], v['rest_eigenvalue'] <= LIMITS['rest_eigenvalue']
    s = [x for r in rows for x in r['settle']]
    g['rest_completed'], g['final_class'] = all(x[0] for x in s), all(x[1] for x in s)
    diffs = {}
    for arm in end:
        for om in end[arm]:
            a, b = (np.bincount(q[arm][om].ravel(), minlength=4)/q[arm][om].size for q in (end, coarse))
            diffs[f'{arm}/{om}'] = float(np.abs(a-b).max())
    v['fine_coarse'] = max(diffs.values())
    g['fine_coarse'] = v['fine_coarse'] <= LIMITS['fine_coarse']
    g['streams'] = stream_gate(rows)
    if nulls:
        v['memory_null'] = {f'{a}/{o}': memory_null(end[a][o], origins[:preps], c) for a, c in TAGGED.items() for o in OMEGAS}
        g['memory_null'] = all(abs(x) <= LIMITS['memory_null'] for x in v['memory_null'].values())
        two = []
        for arm in end:
            for om in end[arm]:
                e = end[arm][om]
                two.append(abs(both_groups(e)-both_groups_loop(e)))
                for c in (0, 1):
                    two += [abs(memory(e, origins[:preps], c)-memory_loop(e, origins[:preps], c)), abs(kept(e, origins[:preps], c)-kept_loop(e, origins[:preps], c))]
        v['two_implementations'] = float(max(two))
        g['two_implementations'] = v['two_implementations'] <= 1e-12
    return {k: bool(x) for k, x in g.items()}, v


def reported(end, coarse, series, origins):
    """Reported-only quantities: R, M, K over time and for every arm, double-positive tissue, time to two groups."""
    out = {}
    for arm in end:
        for om in end[arm]:
            s, e = series[arm][om], end[arm][om]
            d = dict(R={str(t): both_groups(s[:, :, t-1]) for t in (*REPORT_TIMES, TOTAL)}, coarse_R=both_groups(coarse[arm][om]), class_fractions=(np.bincount(e.ravel(), minlength=4)/e.size).tolist(), all_double_positive=float((e == 2).all(-1).mean()))
            for c, n in ((0, 'N'), (1, 'G')):
                d[f'M_{n}'], d[f'K_{n}'] = {str(t): memory(s[:, :, t-1], origins, c) for t in (*REPORT_TIMES, TOTAL)}, {str(t): kept(s[:, :, t-1], origins, c) for t in (*REPORT_TIMES, TOTAL)}
                d[f'M_{n}_interval'] = interval(e, origins, c)
            two = ((s == 0).sum(-1) >= 2) & ((s == 1).sum(-1) >= 2)
            d['median_first_two_groups'] = float(np.median(np.where(two.any(2), two.argmax(2)+1, np.inf))) if two.any(2).mean() >= .5 else None
            out[f'{arm}/{om}'] = d
    return out


# ---------------------------------------------------------------- assembly
def input_paths():
    ids, _, _ = cohort()
    own = [P.OUT/'intact_fine_native_high.npz']+[P.OUT/f'formation_{int(h):02d}.npz' for h in ids]
    own += [R.OUT/f'fine_DOP853_native_{a}.npz' for a in ('sham', 'high48', 'low24')]
    own += [f for d in ('single-nanog-pulse-v1', 'single-gata6-pulse-v1') for f in sorted((OUTROOT/d).glob('fine_DOP853_*.npz'))]
    return own


def all_jobs(preps=range(40), conds=None):
    return [(a, o, k) for a, o in (conditions() if conds is None else conds) for k in preps]


def warm():
    """Compile the kernels before forking, so every worker starts from the same binary."""
    kernel_check()


def jsonable(o):
    if isinstance(o, dict): return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray): return jsonable(o.tolist())
    if isinstance(o, np.generic): o = o.item()
    if isinstance(o, float) and not np.isfinite(o): return None
    return o


def assess(rows, failures):
    ids, _, origins = cohort()
    res = dict(version='noisy-pulse-v1', failures=failures)
    if failures or not rows:
        return dict(res, qualified=False, gates=dict(complete=False))
    g, v = gates(rows, origins)
    end, coarse, series = stack(rows)
    it, values = items(end, origins)
    itc, vc = items(coarse, origins)
    return dict(res, gates=g, gate_values=v, qualified=all(g.values()), items=it, values=values, items_coarse=itc, values_coarse=vc, reported=reported(end, coarse, series, origins))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'feasibility', 'run'), required=True)
    ap.add_argument('--output')
    ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args(argv)
    started = time.time()
    if a.mode == 'smoke':
        warm()
        rows, fail = execute([('sham', 100, 0), ('high48', 400, 1), ('one_low24', 100, 2), ('fresh', None, 0)], 2, dict(seed=PILOT_SEED, reps=1, total=4, noise=2, to=10))
        print(json.dumps(dict(rows=len(rows), failures=fail, kernel=kernel_check(), shapes=sorted(str(r['cls'].shape) for r in rows), seconds=round(time.time()-started, 1))))
        return None
    if a.mode == 'feasibility':
        warm()
        preps = range(0, 40, 8)
        rows, fail = execute(all_jobs(preps), a.workers, dict(seed=PILOT_SEED, reps=1))
        _, _, origins = cohort()
        g, v = gates(rows, origins, preps=40, reps=1, anchor=False, nulls=False, complete=False)
        g.pop('complete')
        ids, _, o = cohort()
        got = [bool(np.array_equal(r['cls'][0, -1], codex_classes(r['job'][0], r['job'][2], ids, o))) for r in rows if r['job'][1] is None and r['job'][0] != 'fresh']
        late = sorted((int(np.flatnonzero((q[1:] != q[:-1]).any(1))[-1]+1) if (q[1:] != q[:-1]).any() else 0 for r in rows for q in r['cls']), reverse=True)[:5]
        print(json.dumps(jsonable(dict(gates=g, values=v, failures=fail, anchor=f'{sum(got)}/{len(got)}', latest_class_change=late, histories=sum(len(r['cls']) for r in rows), seconds=round(time.time()-started, 1))), indent=0))
        return None
    if not PROTOCOL.exists():
        raise SystemExit('not registered')
    proto = json.loads(PROTOCOL.read_text())
    if set(proto['input_sha256']) != {str(q) for q in input_paths()} or any(sha(k) != v for k, v in proto['input_sha256'].items()):
        raise SystemExit('inputs differ from registration')
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=False)
    warm()
    rows, failures = execute(all_jobs(), a.workers, {})
    end, coarse, series = stack(rows)
    for arm in series:                            # also written when a job failed; `preps` names the rows
        np.savez_compressed(out/f'{arm}.npz', **{f'fine_{om}': series[arm][om] for om in series[arm]}, **{f'coarse_end_{om}': coarse[arm][om] for om in coarse[arm]},
                            **{f'preps_{om}': np.array(sorted(r['job'][2] for r in rows if r['job'][:2] == (arm, om))) for om in series[arm]})
    result = assess(rows, failures)
    result.update(wall_seconds=time.time()-started, python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform(), protocol_sha256=sha(PROTOCOL))
    write_json(out/'result.json', jsonable(result))
    return result


if __name__ == '__main__':
    main()
