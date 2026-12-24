"""entry-cue-v1 Part A: one sperm-entry-like chemical cue at the first cleavage, then only the equations, on recorded zygote geometry.

The N/G/F regulatory amount equations are replayed on the recorded feedback-off native geometry (volumes, contact graphs, all 31
divisions) of fresh regulatory histories 1201-1203, at both developmental clocks, as in the tiny-input study. Immediately after the
ordinary first birth map, N amount eps*(A0+A1)/2 moves to one first daughter from the other (embryo.regulatory_impulse, unchanged).
Side +1: lineage 0 receives; side -1: lineage 1 receives. No other perturbation or noise.
Design: docs/entry_cue_protocol_DRAFT.md; build choices: docs/entry_cue_build_notes.md.

Modes:
  smoke        one epoch-limited replay per history; prints that each step ran
  feasibility  the eps = 0 BDF replays (fine clock) and the eps = 0.3 BDF replays: numerical gates and seconds only (no profiles)
  run          refuses without the protocol or with changed inputs
"""
from __future__ import annotations

import argparse
import functools
import hashlib
import importlib.util
import json
import platform
import resource
import sys
import tempfile
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
import scipy

from embryo.regulation import RegulatoryNetwork
from embryo.regulatory_impulse import redistribute_first_daughters
from embryo.reporting import write_json
from embryo.reference_streaming import reference_adapter

REPO = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location('qualified_reference', REPO/'archive/study-reviews/2026-10-30-fresh-regulatory-reference/run.py')
R = importlib.util.module_from_spec(_spec); sys.modules[_spec.name] = R; _spec.loader.exec_module(R)

PROTOCOL = REPO/'docs/entry_cue_protocol.json'
STUDIES = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies')
HISTORIES = (1201, 1202, 1203)
CLOCKS = ('fine', 'refined')
EPSILONS = (0., 1e-6, 1e-4, 1e-3, 1e-2, 3e-2, .1, .3)
SIDES = (1, -1)
SOLVER_EPS = (0., .1)
RTOL, ATOL, MAX_STEP = 1e-12, 1e-14, .0046875
THRESHOLDS = ((.15, .85), (.2, .8), (.25, .75))
PRIMARY = (.2, .8)
SUSTAIN = 1.                                       # sustained coexistence window (fresh_regulatory_assays.formation)
LIMITS = dict(budget=1e-8, event=1e-10, birth=1e-7, volume=1e-7, impulse=1e-14, online=1e-3, solver_log=1e-5)
LINES = dict(changed=4, sign_effect=1., n_low=13, n_high=19, n_shift=4, eps_star=1e-3, eps_cue=.1, eps_small=1e-2, eps_large=.3, eps_tiny=1e-6)
FORECASTS = dict(E1=.80, E2=.85, E3=.50, E4=.60, E5=.65, E6=.55, E7=.75, E8=.40)
N_RECORDS, N_EVENTS = 161, 31


# ---------------------------------------------------------------- jobs
def source(history, clock):
    return STUDIES/'fresh-regulatory-pilot'/f'h1201_control_{clock}' if history == 1201 else STUDIES/f'fresh-regulatory-h{history}'/'control'/f'h{history}_control_{clock}'


def arms():
    """(eps, side): eps = 0 once (side +1), every other eps on both sides."""
    return [(0., 1)]+[(e, s) for e in EPSILONS[1:] for s in SIDES]


def jobs():
    """108 jobs: BDF for every (history, clock, arm); Radau for eps 0 and +-0.1."""
    out = [dict(history=h, clock=c, eps=e, side=s, method='BDF') for h in HISTORIES for c in CLOCKS for e, s in arms()]
    out += [dict(history=h, clock=c, eps=e, side=s, method='Radau') for h in HISTORIES for c in CLOCKS for e, s in arms() if e in SOLVER_EPS]
    return out


def key(job):
    return f"h{job['history']}_{job['clock']}_eps{job['eps']:g}_{'plus' if job['side'] > 0 else 'minus'}_{job['method']}"


# ---------------------------------------------------------------- the cue
def apply_cue(state, ids, children, eps, side):
    """Side +1: children[0] (lineage 0) receives; side -1: children[1] receives. Returns (state, record)."""
    if side not in SIDES:
        raise ValueError('side must be +1 or -1')
    order = list(children) if side > 0 else list(children)[::-1]
    after, rec = redistribute_first_daughters(state, list(ids), order, eps)
    rec.update(side=int(side), receiving_child=int(order[0]))
    return after, rec


# ---------------------------------------------------------------- replay
def load(src):
    history, events, mechanics = R.read(src/'history.json'), R.read(src/'events.json'), R.read(src/'mechanical-events.json')
    with np.load(src/'native-geometry.npz') as z:
        arrays = dict(z)
    geos = [R.REF.Geometry(arrays, i) for i in range(N_EVENTS+1)]; maps = [R.REF.transfer(e) for e in mechanics]
    assert len(events) == len(maps) == N_EVENTS and len(history) == N_RECORDS
    assert mechanics[0]['parent_address'] == '' and mechanics[0]['child_addresses'] == ['0', '1']
    for i, (e, m, T) in enumerate(zip(events, mechanics, maps)):
        assert e['time'] == m['time'] == geos[i].t[-1] == geos[i+1].t[0]
        assert e['ids_before'] == geos[i].ids and e['ids_after'] == geos[i+1].ids
        np.testing.assert_array_equal(T, e['transfer'])
        np.testing.assert_array_equal(e['volumes_before'], geos[i].v[-1]); np.testing.assert_array_equal(e['volumes_after'], geos[i+1].v[0])
    return history, events, mechanics, geos, maps


def replay(job, src=None, epochs=None):
    """Integrate the amount equations epoch by epoch with the cue after the first birth map. Returns (result, samples)."""
    c = chemistry(); src = source(job['history'], job['clock']) if src is None else src; begin = time.monotonic()
    history, events, mechanics, geos, maps = load(src)
    records = [dict(time=h['time'], ids=h['ids'], values=np.array(h['paths']['2']['concentrations'])[0], kind='record', index=i) for i, h in enumerate(history)]
    initial = np.array(history[0]['paths']['2']['amounts'])[0].ravel(); state = np.r_[initial, 0., 0., 0.]; initial_ligand = initial[2:].sum()
    q, u = np.array(history[0]['q']), np.array(history[0]['u'])
    errors = dict(budget=0., event=0., birth=0., volume=0., impulse=0.); online = 0.; samples = []; cue = None
    last = len(geos) if epochs is None else epochs
    last_cleavage = None
    audits = []
    integrate = reference_adapter(R, initial_ligand, audits)
    for epoch, geo in enumerate(geos[:last]):
        n = len(geo.ids)
        states, internal, _ = integrate(geo, state, q, u, c, job['method'], RTOL, ATOL, MAX_STEP)
        for values in (states, internal):
            if not (np.isfinite(values).all() and np.all(values[:, :-3] > 0)):
                raise FloatingPointError('non-positive or non-finite amounts')
            P, B, U = values[:, -3:].T
            den = np.maximum(1., np.maximum(initial_ligand, np.maximum(abs(P), abs(B)+abs(U))))
            errors['budget'] = max(errors['budget'], float((abs(values[:, 2*n:3*n].sum(1)-initial_ligand-P+B+U)/den).max()))
        for row in records:
            if row['ids'] != geo.ids:
                continue
            ix = int(np.argmin(abs(geo.t-row['time'])))
            if abs(geo.t[ix]-row['time']) >= 1e-9:
                continue
            y = (states[ix, :-3]/R.REF.scales(geo.v[ix], c['eta'])).reshape(3, n)
            if job['eps'] == 0. and row['kind'] == 'record':
                online = max(online, R.logerr(y, row['values']))
            samples.append(dict(time=float(row['time']), ids=list(geo.ids), concentrations=y.tolist(), index=row['index'], kind=row['kind']))
        state = states[-1].copy()
        if epoch < N_EVENTS:
            state, q, u, err = R.birth(state, maps[epoch], geo.v[-1], geos[epoch+1].v[0], q, u, c['eta'])
            for k, v in err.items():
                errors[k] = max(errors[k], v)
            if epoch == 0:
                state, cue = apply_cue(state, geos[1].ids, mechanics[0]['children'], job['eps'], job['side'])
                cue.update(time=float(geo.t[-1]), addresses=['0', '1']); errors['impulse'] = cue['conservation_error']
            if epoch == N_EVENTS - 1:
                after = geos[epoch + 1]
                y = state[:-3] / R.REF.scales(after.v[0], c['eta'])
                last_cleavage = dict(time=float(after.t[0]), ids=after.ids,
                                     concentrations=y.reshape(3, len(after.ids)).tolist())
    samples = [s for s in samples if s['kind'] == 'record']; samples.sort(key=lambda s: s['index'])
    final = history[-1]; done = epochs is None
    if done and (len(samples) != N_RECORDS or samples[-1]['ids'] != final['ids']):
        raise RuntimeError('record count')
    res = dict(job=job, source=str(src), errors=errors, online=online if job['eps'] == 0. else None, cue=cue, seconds=time.monotonic()-begin,
               addresses=final['addresses'] if done else None, final_ids=final['ids'] if done else None,
               last_cleavage=last_cleavage, accepted_states_checked=sum(a['internal_states_checked'] for a in audits))
    return res, samples


@functools.lru_cache(maxsize=1)
def chemistry():
    return json.loads((STUDIES/'fresh-regulatory-pilot'/'protocol.json').read_text())['config']['chemistry']


# ---------------------------------------------------------------- readouts
@functools.lru_cache(maxsize=None)
def network(n):
    c = chemistry(); return RegulatoryNetwork(np.eye(n), **{k: c[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})


def profiles(conc, threshold=PRIMARY):
    """conc: (3, n) N, G, F concentrations -> +1 N-high, -1 G-high, 0 intermediate (RegulatoryNetwork.classify, unchanged)."""
    y = np.asarray(conc, float); return network(y.shape[1]).classify(y.ravel(), threshold).astype(int)


def onset(samples, threshold=PRIMARY):
    """First time both profiles coexist continuously for SUSTAIN units (fresh_regulatory_assays.formation rule)."""
    start = None
    for s in samples:
        p = profiles(s['concentrations'], threshold)
        if (p == 1).any() and (p == -1).any():
            start = s['time'] if start is None else start
            if s['time']-start >= SUSTAIN-1e-12:
                return start
        else:
            start = None
    return None


def describe(res, samples):
    """Final profiles by lineage address (all thresholds), N count, both groups, onset, SD(log N)."""
    f = samples[-1]; conc = np.asarray(f['concentrations']); addr = res['addresses']
    out = dict(addresses=addr, final_concentrations=conc.tolist())
    for lo, hi in THRESHOLDS:
        p = profiles(conc, (lo, hi)); out[f'{lo:g}/{hi:g}'] = p.tolist()
    p = np.array(out[f'{PRIMARY[0]:g}/{PRIMARY[1]:g}'])
    out.update(n_count=int((p == 1).sum()), g_count=int((p == -1).sum()), both=bool((p == 1).sum() >= 2 and (p == -1).sum() >= 2),
               onset=onset(samples), log_N_sd=float(np.std(np.log(conc[0]))))
    return out


def lineage_bias(p, addresses):
    """(N-high share among lineage-0 descendants) - (N-high share among lineage-1 descendants)."""
    p = np.asarray(p); a = np.array([x[0] for x in addresses])
    return float((p[a == '0'] == 1).mean()-(p[a == '1'] == 1).mean())


def changed(p, base):
    return int((np.asarray(p) != np.asarray(base)).sum())


def tables(D, clock, method='BDF'):
    """Per history: delta, bias, N count per arm; sign effect; eps*."""
    P = f'{PRIMARY[0]:g}/{PRIMARY[1]:g}'; out = {}
    for h in HISTORIES:
        base = D[(h, clock, 0., 1, method)]; T = dict(delta={}, bias={}, n={}, both={})
        for e, s in arms():
            d = D[(h, clock, e, s, method)]; k = f'{e:g}{"+" if s > 0 else "-"}'
            T['delta'][k] = changed(d[P], base[P]); T['bias'][k] = lineage_bias(d[P], d['addresses']); T['n'][k] = d['n_count']; T['both'][k] = d['both']
        T['sign_effect'] = {f'{e:g}': T['bias'][f'{e:g}+']-T['bias'][f'{e:g}-'] for e in EPSILONS[1:]}
        star = [e for e in EPSILONS[1:] if max(T['delta'][f'{e:g}+'], T['delta'][f'{e:g}-']) >= LINES['changed']]
        T['eps_star'] = star[0] if star else None
        out[h] = T
    return out


def items_one(T):
    L = LINES; H = HISTORIES; k = lambda e, s: f'{e:g}{"+" if s > 0 else "-"}'
    E1 = all(T[h]['delta'][k(L['eps_tiny'], s)] == 0 for h in H for s in SIDES)
    E2 = all(all(T[h]['both'].values()) for h in H)
    E3 = sum(T[h]['sign_effect'][f"{L['eps_cue']:g}"] >= L['sign_effect'] for h in H) >= 2
    E4 = all(T[h]['bias'][k(L['eps_cue'], 1)] > 0 and T[h]['bias'][k(L['eps_cue'], -1)] < 0 for h in H)
    E5 = all(T[h]['eps_star'] is None or T[h]['eps_star'] >= L['eps_star'] for h in H)
    def mono(h, s):
        seq = [0]+[T[h]['delta'][k(e, s)] for e in EPSILONS[1:]]; return all(a <= b for a, b in zip(seq, seq[1:]))
    E6 = sum(mono(h, 1) and mono(h, -1) for h in H) >= 2
    E7 = all(L['n_low'] <= T[h]['n'][kk] <= L['n_high'] for h in H for kk in T[h]['n'] if float(kk[:-1]) <= L['eps_small'])
    E8 = sum(max(abs(T[h]['n'][k(L['eps_large'], s)]-T[h]['n'][k(0., 1)]) for s in SIDES) >= L['n_shift'] for h in H) >= 2
    return dict(E1=E1, E2=E2, E3=E3, E4=E4, E5=E5, E6=E6, E7=E7, E8=E8)


def items(D):
    """An item holds only if it holds on both clocks; disagreement is recorded as unresolved."""
    a, b = items_one(tables(D, 'fine')), items_one(tables(D, 'refined'))
    return {k: bool(a[k] and b[k]) for k in a}, {k: a[k] != b[k] for k in a}, a, b


def brier(outcomes, forecasts=FORECASTS):
    return float(np.mean([(forecasts[k]-float(outcomes[k]))**2 for k in forecasts]))


# ---------------------------------------------------------------- checks
def sample_log_difference(a, b):
    """Max |log| difference of concentrations over matched samples of two replays of the same arm."""
    worst = 0.
    for x, y in zip(a, b):
        assert x['ids'] == y['ids'] and abs(x['time']-y['time']) < 1e-12
        worst = max(worst, R.logerr(np.asarray(x['concentrations']), np.asarray(y['concentrations'])))
    return worst


def gates(results, D, S, full=True):
    L = LIMITS; g = {}
    g['numerics'] = all(r['errors'][k] < L[k] for r in results for k in ('budget', 'event', 'birth', 'volume', 'impulse'))
    on = [r['online'] for r in results if r['online'] is not None and r['job']['method'] == 'BDF']
    g['online'] = bool(on) and max(on) < L['online']
    g['cue_exact'] = all(r['cue'] is not None and r['cue']['epsilon'] == r['job']['eps'] and r['cue']['side'] == r['job']['side'] for r in results)
    sol = []; same = True
    for r in results:
        j = r['job']
        if j['method'] != 'Radau':
            continue
        t = (j['history'], j['clock'], j['eps'], j['side'])
        sol.append(sample_log_difference(S[t+('BDF',)], S[t+('Radau',)]))
        same &= all(D[t+('BDF',)][f'{lo:g}/{hi:g}'] == D[t+('Radau',)][f'{lo:g}/{hi:g}'] for lo, hi in THRESHOLDS)
    g['solver_log'] = bool(sol) and max(sol) < L['solver_log']; g['solver_profiles'] = bool(sol) and same
    g['addresses'] = all(len(set(d['addresses'])) == len(d['addresses']) == 32 for d in D.values())
    values = dict(numerics={k: max(r['errors'][k] for r in results) for k in ('budget', 'event', 'birth', 'volume', 'impulse')}, online=max(on) if on else None,
                  solver_log=max(sol) if sol else None)
    if full:
        g['complete'] = sorted(key(r['job']) for r in results) == sorted(key(j) for j in jobs())
    return {k: bool(v) for k, v in g.items()}, values


# ---------------------------------------------------------------- assembly
def run_job(job, out):
    resource.setrlimit(resource.RLIMIT_AS, (8*2**30, 8*2**30)); folder = Path(out)/'jobs'/key(job); folder.mkdir(parents=True)
    try:
        res, samples = replay(job)
        write_json(folder/'samples.json', samples); res['samples_sha256'] = hashlib.sha256((folder/'samples.json').read_bytes()).hexdigest()
        write_json(folder/'result.json', res)
        return res
    except Exception:
        write_json(folder/'failure.json', dict(job=job, error=traceback.format_exc())); raise


def execute(js, out, workers):
    results, failures = [], []
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context('fork')) as ex:
        futs = {ex.submit(run_job, j, str(out)): j for j in sorted(js, key=lambda j: j['method'] != 'Radau')}
        for f in as_completed(futs):
            try:
                results.append(f.result())
            except Exception as e:                  # preserved, not rescued
                failures.append(dict(job=futs[f], error=repr(e)))
    return results, failures


def collect(out, results):
    D, S = {}, {}
    for r in results:
        j = r['job']; t = (j['history'], j['clock'], j['eps'], j['side'], j['method'])
        S[t] = json.loads((Path(out)/'jobs'/key(j)/'samples.json').read_text()); D[t] = describe(r, S[t])
    return D, S


def assess(out, results, failures):
    res = dict(version='entry-cue-v1', failures=failures)
    D, S = collect(out, results); g, v = gates(results, D, S); g['no_failed_job'] = not failures
    res.update(gates=g, gate_values=v)
    if g['complete']:
        it, unresolved, fine, refined = items(D)
        agreed = {k: it[k] for k in it if not unresolved[k]}
        res.update(items={k: None if unresolved[k] else v for k, v in it.items()},
                   unresolved=unresolved, items_fine=fine, items_refined=refined,
                   brier=brier(agreed, {k: FORECASTS[k] for k in agreed}) if agreed else None,
                   tables={clock: {str(h): t for h, t in tables(D, clock).items()} for clock in CLOCKS},
                   describe={key(dict(history=t[0], clock=t[1], eps=t[2], side=t[3], method=t[4])): d for t, d in D.items()})
    res['qualified'] = bool(g.get('complete')) and all(g.values())
    return res


def input_paths():
    files = []
    for h in HISTORIES:
        for c in CLOCKS:
            files += [source(h, c)/n for n in ('history.json', 'events.json', 'mechanical-events.json', 'native-geometry.npz')]
    return files+[STUDIES/'fresh-regulatory-pilot'/'protocol.json']


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


FEASIBILITY = [dict(history=h, clock='fine', eps=e, side=1, method='BDF') for h in HISTORIES for e in (0., .3)]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'feasibility', 'run'), required=True); ap.add_argument('--output'); ap.add_argument('--workers', type=int, default=4)
    a = ap.parse_args(argv); started = time.time()
    if a.mode == 'smoke':
        out = [replay(dict(history=h, clock='fine', eps=.1, side=-1, method='BDF'), epochs=2)[0] for h in HISTORIES]
        print(json.dumps(dict(histories=len(out), cue=[r['cue']['receiving_child'] for r in out], errors=[r['errors'] for r in out], seconds=round(time.time()-started, 1))))
        return None
    if a.mode == 'feasibility':
        with tempfile.TemporaryDirectory() as d:
            results, fail = execute(FEASIBILITY, d, a.workers)
            v = dict(numerics={k: max(r['errors'][k] for r in results) for k in ('budget', 'event', 'birth', 'volume', 'impulse')},
                     online=max(r['online'] for r in results if r['online'] is not None), seconds={key(r['job']): r['seconds'] for r in results})
        print(json.dumps(dict(values=v, limits=LIMITS, failures=fail, wall=time.time()-started), indent=1, default=str))
        return None
    if not PROTOCOL.exists():
        raise SystemExit('not registered')
    proto = json.loads(PROTOCOL.read_text())
    if set(proto['input_sha256']) != {str(q) for q in input_paths()} or any(sha(k) != v for k, v in proto['input_sha256'].items()):
        raise SystemExit('inputs differ from registration')
    out = Path(a.output); out.mkdir(parents=True, exist_ok=False)
    results, failures = execute(jobs(), out, a.workers)
    results.sort(key=lambda r: [key(j) for j in jobs()].index(key(r['job'])))
    write_json(out/'results.json', results)
    result = assess(out, results, failures)
    result.update(wall_seconds=time.time()-started, python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform(), protocol_sha256=sha(PROTOCOL))
    write_json(out/'result.json', result)
    return result


if __name__ == '__main__':
    main()
