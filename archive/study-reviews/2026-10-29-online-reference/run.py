"""Independent native-knot reference check; old inputs/failed audit are read-only."""
from pathlib import Path
import argparse
import hashlib
import importlib.util
import json
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[3]
OLD = REPO / 'archive/study-reviews/2026-10-28-online-regulation'
SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/online-regulation')
DEST = SOURCE / 'native-knot-reference'
SPEC = importlib.util.spec_from_file_location('original_online_audit', OLD / 'review.py')
AUDIT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)
read = lambda path: json.loads(Path(path).read_text())
now = lambda: datetime.now(timezone.utc).isoformat()


def write(path, value):
    path = Path(path)
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(value, indent=2) + '\n')
    temp.replace(path)


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


class IntervalGeometry:
    """One fixed slope, including the left-limit derivative at its right endpoint."""
    def __init__(self, geo, index):
        self.lo, self.hi = geo.t[index:index+2]
        self.v0, self.v1 = geo.v[index:index+2]
        self.g0, self.g1 = geo.g[index:index+2]
        self.width = self.hi - self.lo
        assert self.width > 0
        self.dv = (self.v1 - self.v0) / self.width

    def sample(self, t):
        eps = 8*np.finfo(float).eps*max(1., abs(self.lo), abs(self.hi))
        if not self.lo-eps <= t <= self.hi+eps:
            raise ValueError('Geometry extrapolation beyond endpoint roundoff')
        weight = min(1., max(0., (t-self.lo)/self.width))
        return ((1-weight)*self.v0+weight*self.v1,
                (1-weight)*self.g0+weight*self.g1, self.dv)


def integrate_interval(geo, state, q, u, c, method, rtol, atol):
    rhs, jac = AUDIT.equations(geo, q, u, c)
    sol = solve_ivp(rhs, (geo.lo, geo.hi), state, method=method, jac=jac,
                    rtol=rtol, atol=atol, max_step=.01875)
    assert sol.success, sol.message
    assert np.isfinite(sol.y).all() and np.all(sol.y[:-3] > 0)
    assert sol.t[-1] == geo.hi
    return sol.y[:, -1], (sol.nfev, sol.njev, sol.nlu)


def event_transfer(event):
    before, after = event['ids_before'], event['ids_after']
    children = event['children']
    volumes = np.array(event['volumes_after'])
    child_v = volumes[[after.index(ch) for ch in children]]
    fraction = child_v[0] / child_v.sum()
    transfer = np.zeros((len(after), len(before)))
    for j, cell in enumerate(before):
        if cell == event['parent']:
            transfer[after.index(children[0]), j] = fraction
            transfer[after.index(children[1]), j] = 1-fraction
        else:
            transfer[after.index(cell), j] = 1
    return transfer


def prepare():
    assert not DEST.exists(), 'Never overwrite a prior reference attempt'
    p, summary, old_review = (read(SOURCE/'protocol.json'), read(SOURCE/'summary.json'), read(OLD/'review.json'))
    expected = {**p['source_sha256'], **p['input_sha256']}
    expected.update({f['path']: f['sha256'] for r in summary['results'] for f in r['files'].values()})
    expected.update({r['reference_file']: r['reference_sha256'] for r in old_review['results']})
    expected.update({str(SOURCE/'protocol.json'): old_review['protocol_sha256'],
                     str(SOURCE/'summary.json'): old_review['summary_sha256'],
                     str(OLD/'review.py'): old_review['review_source_sha256']})
    launch = read(REPO/'docs/online_regulation_launch.json')
    expected[str(SOURCE/'preflight.json')] = launch['preflight_sha256']
    assert read(SOURCE/'preflight.json')['passed']
    for path, digest in expected.items():
        assert sha(path) == digest, path
    for path in (OLD/'review.json', OLD/'diagnostics.json', Path(__file__),
                 REPO/'docs/online_reference_check.md', REPO/'tests/test_online_reference_knots.py'):
        expected[str(path)] = sha(path)
    DEST.mkdir()
    (DEST/'sources').mkdir()
    for path in (Path(__file__), OLD/'review.py', REPO/'docs/online_reference_check.md',
                 REPO/'tests/test_online_reference_knots.py'):
        (DEST/'sources'/path.name).write_bytes(path.read_bytes())
    write(DEST/'protocol.json', dict(created_utc=now(), original_protocol=p,
          source=str(SOURCE), previous_review=str(OLD/'review.json'), pinned_sha256=expected,
          tolerances={'original': [1e-9, 1e-11], 'tighter': [1e-10, 1e-12]},
          workers=8, methods=['Radau', 'BDF'], limits=p['config']['limits'],
          source_sha256=sha(__file__), design='docs/online_reference_check.md'))
    write(DEST/'status.json', dict(state='prepared', prepared_utc=now()))
    print(json.dumps(dict(state='prepared', pinned_files=len(expected), root=str(DEST))), flush=True)


def solve_job(args):
    clock, start, tolerance = args
    p = read(DEST/'protocol.json'); old = p['original_protocol']; c = old['chemistry']
    rtol, atol = p['tolerances'][tolerance]
    j = ('near_uniform', 'patterned').index(start)
    folder = DEST / f'{clock}_{start}_{tolerance}'
    folder.mkdir()
    begin = time.monotonic()
    try:
        with np.load(SOURCE/clock/'native-geometry.npz') as z:
            arrays = dict(z)
        geos = [AUDIT.NativeGeometry(arrays, i) for i in range(17)]
        history = read(SOURCE/clock/'history.json')
        events = read(SOURCE/clock/'events.json')
        mechanics = read(SOURCE/clock/'mechanical-events.json')
        assert len(history) == 161 and len(events) == len(mechanics) == 16
        transfers = [event_transfer(e) for e in mechanics]
        for i, (e, m, transfer) in enumerate(zip(events, mechanics, transfers)):
            assert e['parent'] == m['parent'] and e['time'] == m['time']
            assert e['ids_before'] == geos[i].ids and e['ids_after'] == geos[i+1].ids
            np.testing.assert_array_equal(transfer, e['transfer'])
        with np.load(old['formation']) as z:
            initial = z['Radau'][0 if j == 0 else -1].copy()
        records = [dict(time=r['elapsed'], ids=r['ids'],
                        one=np.array(r['paths']['1']['concentrations'])[j],
                        two=np.array(r['paths']['2']['concentrations'])[j]) for r in history]
        for e in events:
            for side in ('before', 'after'):
                v = np.array(e['volumes_'+side]); scale = np.stack((v, v, c['eta']*v))
                records.append(dict(time=e['time']-history[0]['time'], ids=e['ids_'+side],
                               one=np.array(e['paths']['1'][side])[j]/scale,
                               two=np.array(e['paths']['2'][side])[j]/scale))
        results = []
        for method in p['methods']:
            state = np.r_[initial, 0., 0., 0.]
            q = c['eta']*geos[0].v[0]; u = (1-c['theta'])*q
            initial_q = float(initial.reshape(3,-1)[2] @ (c['eta']*geos[0].v[0]))
            budget_error = event_error = birth_error = volume_adjustment = 0.
            native = {}; samples = []; stats = np.zeros(3, dtype=np.int64)
            completed = 0
            for epoch, geo in enumerate(geos):
                states = np.empty((len(geo.t), len(state)))
                states[0] = state
                for k in range(len(geo.t)-1):
                    interval = IntervalGeometry(geo, k)
                    state, cost = integrate_interval(interval, state, q, u, c, method, rtol, atol)
                    stats += cost; states[k+1] = state; completed += 1
                    if completed % 500 == 0:
                        write(folder/'progress.json', dict(clock=clock, start=start, tolerance=tolerance,
                              method=method, completed_intervals=completed, elapsed=float(geo.t[k+1]),
                              seconds=time.monotonic()-begin, updated_utc=now()))
                n = len(geo.ids)
                ligand = np.sum(states[:, 2*n:3*n] * (c['eta']*geo.v), axis=1)
                production, bulk, uptake = states[:, -3:].T
                residual = abs(ligand-initial_q-production+bulk+uptake)
                denominator = np.maximum(1., np.maximum(initial_q, np.maximum(abs(production), abs(bulk)+abs(uptake))))
                budget_error = max(budget_error, float((residual/denominator).max()))
                native[f'times_{epoch}'] = geo.t
                native[f'ids_{epoch}'] = geo.ids
                native[f'states_{epoch}'] = states
                for record in records:
                    if record['ids'] != geo.ids:
                        continue
                    ix = int(np.argmin(abs(geo.t-record['time'])))
                    assert abs(geo.t[ix]-record['time']) < 1e-9
                    samples.append(dict(time=record['time'], ids=geo.ids,
                                        concentrations=states[ix, :3*n].reshape(3,n).tolist(),
                                        budget=states[ix, -3:].tolist()))
                if epoch < len(events):
                    transfer = transfers[epoch]; new_v = geos[epoch+1].v[0]
                    assert abs(geo.t[-1]-geos[epoch+1].t[0]) < 1e-10
                    old_scale = np.stack((geo.v[-1], geo.v[-1], c['eta']*geo.v[-1]))
                    new_scale = np.stack((new_v, new_v, c['eta']*new_v))
                    amounts = state[:3*n].reshape(3,n)*old_scale
                    new_amounts = amounts @ transfer.T
                    next_conc = new_amounts / new_scale
                    event_error = max(event_error, float((abs(new_amounts.sum(1)-amounts.sum(1)) /
                                                          np.maximum(1., abs(amounts.sum(1)))).max()))
                    birth_error = max(birth_error, AUDIT.error(next_conc, (amounts/old_scale) @ (transfer>0).T))
                    volume_adjustment = max(volume_adjustment, float(abs(transfer@geo.v[-1]/new_v-1).max()))
                    for name, capacity in (('q', q), ('u', u)):
                        np.testing.assert_allclose(capacity, events[epoch][name+'_before'], rtol=0, atol=1e-13)
                        new_capacity = transfer@capacity
                        np.testing.assert_allclose(new_capacity, events[epoch][name+'_after'], rtol=0, atol=1e-13)
                        event_error = max(event_error, float(abs(new_capacity.sum()-capacity.sum())/max(1.,abs(capacity.sum()))))
                    q, u = transfer@q, transfer@u
                    state = np.r_[next_conc.ravel(), state[-3:]]
            assert len(samples) == len(records) == 193
            native_file = folder / f'{method}.npz'
            np.savez_compressed(native_file, **native)
            write(folder/f'{method}.json', samples)
            old_samples = read(SOURCE/clock/f'independent-{start}.json')[method]
            assert all(a['time'] == b['time'] and a['ids'] == b['ids'] for a,b in zip(samples, old_samples))
            old_error = max(AUDIT.error(np.array(a['concentrations']), np.array(b['concentrations']))
                            for a,b in zip(samples, old_samples))
            comparisons = {}
            for key in ('one', 'two'):
                comparisons[key] = max(AUDIT.error(np.array(s['concentrations']), r[key]) for s in samples
                                       for r in records if s['time'] == r['time'] and s['ids'] == r['ids'])
            lim = p['limits']
            checks = dict(native_reference=comparisons['two'] < lim['chemical_log'],
                          budget=budget_error < lim['continuous_budget'],
                          event=event_error < lim['event_budget'], birth=birth_error < lim['birth_log'],
                          volume_adjustment=volume_adjustment < lim['event_volume_adjustment'])
            results.append(dict(method=method, checks=checks, passed=all(checks.values()),
                                online_log=comparisons, old_reference_log=old_error, budget_error=budget_error,
                                event_error=event_error, birth_log=birth_error, volume_adjustment=volume_adjustment,
                                stats=dict(nfev=int(stats[0]), njev=int(stats[1]), nlu=int(stats[2]), intervals=completed),
                                native_file=str(native_file), native_sha256=sha(native_file),
                                samples_sha256=sha(folder/f'{method}.json')))
        out = dict(clock=clock, start=start, tolerance=tolerance, results=results,
                   seconds=time.monotonic()-begin, completed_utc=now())
        write(folder/'result.json', out)
        return out
    except Exception:
        write(folder/'failure.json', dict(time_utc=now(), traceback=traceback.format_exc()))
        raise


def native_difference(a, b):
    maximum = 0.
    with np.load(a) as x, np.load(b) as y:
        for epoch in range(17):
            np.testing.assert_array_equal(x[f'times_{epoch}'], y[f'times_{epoch}'])
            np.testing.assert_array_equal(x[f'ids_{epoch}'], y[f'ids_{epoch}'])
            maximum = max(maximum, AUDIT.error(x[f'states_{epoch}'][:, :-3], y[f'states_{epoch}'][:, :-3]))
    return maximum


def assess():
    p = read(DEST/'protocol.json'); old_review = read(OLD/'review.json'); lim = p['limits']
    for path, digest in p['pinned_sha256'].items():
        assert sha(path) == digest, path
    cases = []; profiles = []
    c = p['original_protocol']['chemistry']
    x = brentq(lambda z: c['alpha']/(1+(z*z/(c['K']**2*(1+z*z)))**2)-z, 1e-12, c['alpha'])
    gs = x/(1+x*x); xm = c['alpha']/(1+(2*c['K'])**-4)
    def labels(values, low, high):
        N,G,_ = values
        return np.where((N>high*xm)&(G<gs), 1, np.where((N<low*xm)&(G>gs), -1, 0))
    for clock in ('fine', 'refined'):
        history = read(SOURCE/clock/'history.json'); mechanical = read(SOURCE/clock/'mechanical-events.json')
        family = {ch:e['parent'] for e in mechanical for ch in e['children']}
        mother_ix = [history[0]['ids'].index(family[ch]) for ch in history[-1]['ids']]
        for j,start in enumerate(('near_uniform', 'patterned')):
            for tolerance in p['tolerances']:
                folder = DEST/f'{clock}_{start}_{tolerance}'; result = read(folder/'result.json')
                for r in result['results']:
                    assert sha(r['native_file']) == r['native_sha256']
                    assert sha(folder/f"{r['method']}.json") == r['samples_sha256']
                error = native_difference(folder/'Radau.npz', folder/'BDF.npz')
                result['solver_log_all_native'] = error
                result['passed'] = all(r['passed'] for r in result['results']) and error < lim['solver_log']
                cases.append(result)
                for method in p['methods']:
                    samples = read(folder/f'{method}.json')
                    initial = np.array(next(s for s in samples if s['time']==0)['concentrations'])
                    final = np.array(next(s for s in samples if s['time']==12)['concentrations'])
                    online = np.array(history[-1]['paths']['2']['concentrations'])[j]
                    thresholds = {}
                    for low,high in ((.15,.85),(.2,.8),(.25,.75)):
                        initial_labels = labels(initial,low,high)[mother_ix]; final_labels = labels(final,low,high)
                        thresholds[f'{low:g}/{high:g}'] = dict(N_high=int((final_labels==1).sum()),
                              G_high=int((final_labels==-1).sum()), intermediate=int((final_labels==0).sum()),
                              retained_resolved=int(((initial_labels!=0)&(initial_labels==final_labels)).sum()),
                              resolved_maternal=int((initial_labels!=0).sum()),
                              online_labels_equal=bool(np.array_equal(final_labels,labels(online,low,high))))
                    profiles.append(dict(clock=clock,start=start,tolerance=tolerance,method=method,profiles=thresholds))
    refinement = []
    for clock in ('fine','refined'):
        for start in ('near_uniform','patterned'):
            for method in p['methods']:
                error = native_difference(DEST/f'{clock}_{start}_original'/f'{method}.npz',
                                          DEST/f'{clock}_{start}_tighter'/f'{method}.npz')
                refinement.append(dict(clock=clock,start=start,method=method,max_log=error,passed=error<lim['solver_log']))
    carried_checks = all(v for r in old_review['results'] for k,v in r['checks'].items() if k not in ('solvers','native_reference','budget'))
    carried_checks = carried_checks and all(r['passed'] for r in old_review['source_clock']) and read(SOURCE/'summary.json')['passed']
    carried_checks = carried_checks and read(SOURCE/'preflight.json')['passed']
    out = dict(passed=carried_checks and all(r['passed'] for r in cases+refinement), cases=cases,
               refinement=refinement, profiles=profiles, original_nonreference_checks_passed=carried_checks,
               original_failed_audit_unchanged=True, new_histories=0, independent_histories=[1101],
               assessed_utc=now(), protocol_sha256=sha(DEST/'protocol.json'), source_sha256=sha(__file__))
    write(DEST/'assessment.json', out)
    write(REPO/'docs/online_reference_check_assessment.json', out)
    lines = ['# Native-geometry reference assessment', '',
             f"The separately registered reference check **{'passes' if out['passed'] else 'fails'}** its gates.",
             'The original failed audit is retained unchanged. No GPU trajectories were rerun.', '',
             '| Clock | Preparation | Tolerance | Radau/BDF, all native boundaries | Max online half-step error | Max ligand budget residual | Result |',
             '| --- | --- | --- | ---: | ---: | ---: | --- |']
    for r in cases:
        lines.append(f"| {r['clock']} | {r['start']} | {r['tolerance']} | {r['solver_log_all_native']:.6g} | "
                     f"{max(x['online_log']['two'] for x in r['results']):.6g} | "
                     f"{max(x['budget_error'] for x in r['results']):.6g} | {'Pass' if r['passed'] else 'Fail'} |")
    lines += ['', f"Maximum tolerance-refinement discrepancy: {max(r['max_log'] for r in refinement):.6g}, against 1e-5.",
              'Each solver-agreement gate also uses 1e-5; online agreement uses 0.001 and ligand accounting 1e-8.', '',
              'This checks one reused history over physical time 258–270, with geometry feeding the regulatory circuit.',
              'It does not test regulatory feedback to mechanics, new zygotes, physical transport accuracy or autonomous identity.', '',
              '[Registered check](online_reference_check.md) · [Complete results](online_reference_check_assessment.json).', '']
    (REPO/'docs/online_reference_check_assessment.md').write_text('\n'.join(lines))
    write(DEST/'status.json', dict(state='complete_reviewed', passed=out['passed'], assessed_utc=out['assessed_utc']))
    return out


def run():
    p = read(DEST/'protocol.json')
    for path,digest in p['pinned_sha256'].items():
        assert sha(path) == digest,path
    started = time.monotonic(); results = []
    write(DEST/'status.json', dict(state='running', started_utc=now(), jobs=8, workers=p['workers']))
    jobs = [(clock,start,tol) for clock in ('fine','refined') for start in ('near_uniform','patterned') for tol in p['tolerances']]
    try:
        with ProcessPoolExecutor(p['workers']) as pool:
            futures = [pool.submit(solve_job, job) for job in jobs]
            for future in as_completed(futures):
                r = future.result(); results.append(r)
                print(json.dumps(dict(completed=len(results), clock=r['clock'], start=r['start'],
                                      tolerance=r['tolerance'], seconds=r['seconds'])), flush=True)
                write(DEST/'status.json', dict(state='running', completed=len(results), jobs=8,
                                              seconds=time.monotonic()-started, updated_utc=now()))
        out = assess()
        write(DEST/'runtime.json', dict(seconds=time.monotonic()-started, finished_utc=now()))
        print(json.dumps(dict(passed=out['passed'], seconds=time.monotonic()-started)), flush=True)
    except Exception:
        write(DEST/'failure.json', dict(failed_utc=now(), traceback=traceback.format_exc()))
        write(DEST/'status.json', dict(state='execution_failed', failed_utc=now()))
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('stage', choices=['prepare','run','assess'])
    args = parser.parse_args()
    {'prepare':prepare, 'run':run, 'assess':assess}[args.stage]()
