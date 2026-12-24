"""Replay one tracked pair with finite pocket inventories and reversible junction flow."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
MECHANICS = HERE.parent / '2026-12-03-junction-opening'
DRAINAGE = HERE.parent / '2026-12-02-e2-drainage'
sys.path.insert(0, str(MECHANICS))
from simulate import Case, ReceivingPocket, current_physics, run

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
RAW = BASE / 'blastocyst-junction-opening-replay-v1'
PRIMARY = '1.8'
WINDOWS = ((5, 30), (30, 60), (60, 65))
TIMES = (0, 2.5, 5, 30, 60, 65)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def measurements():
    previous = json.loads((DRAINAGE / 'predictions.json').read_text())
    extra = json.loads((DRAINAGE / 'extra_images.json').read_text())
    if previous['times'] != list(TIMES[:-1]) or extra['forecast'] != digest(DRAINAGE / 'predictions.json'):
        raise ValueError('Unexpected e2 time axis or source measurements')
    final = next(image for image in extra['images'] if image['time'] == 65)
    return {k: np.array(rows + [final['readouts'][k]['tissue']['volumes']])
            for k, rows in previous['measurements'].items()}


def observed_rates(volumes):
    return np.diff(volumes[2:], axis=0) / np.diff(TIMES[2:])[:, None]


def supply_rate(track, supply):
    if supply == 'closed':
        return 0.
    start, end = (0, 2) if supply == 'pre_event' else (2, 3)
    return float((track[end] - track[start]).sum() / (TIMES[end] - TIMES[start]))


def crossover(minute, difference):
    # Start with A larger. The last sample at which B is not larger brackets
    # the reversal that persists to the end, even if the transient recrosses.
    if difference[0] >= 0:
        raise ValueError('Cannot score a reversal unless A starts larger')
    if difference[-1] <= 0:
        return None
    i = np.flatnonzero(difference <= 0)[-1]
    return float(minute[i] - difference[i] * (minute[i+1]-minute[i]) / (difference[i+1]-difference[i]))


def score(minute, a, b, low, high):
    columns = np.column_stack([np.interp(TIMES[2:], minute, v) for v in (a, b)])
    rates = np.diff(columns, axis=0) / np.diff(TIMES[2:])[:, None]
    passed = (rates >= low) & (rates <= high)
    crossing = crossover(minute, b - a)
    joint = bool(passed[0].all() and crossing is not None and 5 < crossing <= 30
                 and columns[1, 0] >= .25)
    follow = bool(passed[1].all() and columns[2, 0] >= .25 and columns[2, 1] > columns[2, 0])
    return dict(volumes_pL=columns.tolist(), rates_pL_min=rates.tolist(),
                rates_in_band=passed.tolist(), cross_min=crossing, event_pass=joint, follow_pass=follow)


def simulate(task):
    output, wall, stiffness, supply, threshold, n, method = task
    tracks = measurements()
    track = tracks[threshold]
    a0, b0 = track[2]
    k = stiffness * 50 / a0
    rate = supply_rate(track, supply)
    receiver = ReceivingPocket(b0, k, rate)
    trace = run((Case(wall), n, method), inventory=a0, receiver=receiver, duration_s=3600)
    seconds = trace['seconds']
    minute = 5 + seconds / 60
    a, b = trace['donor_pL'], trace['neighbor_pL']
    error = np.max(abs(a + b + trace['stored_pL'] - a0 - b0 - rate * seconds / 60))
    if not all(np.isfinite(v).all() for v in trace.values()) or min(a.min(), b.min()) < 0 or error >= 1e-6:
        raise ArithmeticError('Nonfinite trajectory, negative pocket volume or water budget failure')
    rates = np.stack([observed_rates(v) for v in tracks.values()])
    result = score(minute, a, b, rates.min(axis=0), rates.max(axis=0))
    result.update(wall=wall, stiffness_ratio=stiffness, supply=supply, threshold=threshold,
                  n=n, method=method, receiver=asdict(receiver), donor_start_pL=float(a0),
                  water_error_pL=float(error), contact_error_pL=trace['water_residual_pL'])
    result['rate_error_vs_same_threshold'] = (np.array(result['rates_pL_min']) - observed_rates(track)).tolist()
    result['delivered_pL'] = np.interp(TIMES[2:], minute, trace['delivered_pL']).tolist()
    result['stored_pL'] = np.interp(TIMES[2:], minute, trace['stored_pL']).tolist()
    name = f'{wall}-k{stiffness:g}-{supply}-t{threshold}-n{n}-{method}.npz'
    np.savez_compressed(output / name, **trace)
    result.update(trace=name, trace_sha256=digest(output / name))
    return result


def qualify(rows, out):
    tolerance = dict(rate_pL_min=.005, crossover_min=.1, water_pL=1e-6)
    primary = [r for r in rows if r['threshold'] == PRIMARY]
    audits = []
    for ref in (r for r in primary if r['n'] == 192 and r['method'] == 'BDF'):
        same = [r for r in primary if all(r[k] == ref[k] for k in ('wall','supply','stiffness_ratio'))]
        assert len(same) == 3
        for r in same:
            if r is ref:
                continue
            err = float(np.max(abs(np.array(r['rates_pL_min']) - ref['rates_pL_min'])))
            t, t0 = r['cross_min'], ref['cross_min']
            crossing_error = None if t is None or t0 is None else abs(t-t0)
            timing_ok = (t is None and t0 is None) or (crossing_error is not None and crossing_error < .1)
            decisions = all(r[k] == ref[k] for k in ('event_pass', 'follow_pass', 'rates_in_band'))
            audits.append(dict(trace=r['trace'], rate_error=err, crossover_error=crossing_error,
                               passed=bool(timing_ok and decisions and err < tolerance['rate_pL_min'])))
    archive_name = 'finite_peel_23_96_0.25.json'
    saved = RAW / archive_name
    old_hash = json.loads((MECHANICS / 'audit.json').read_text())['files'][archive_name]
    assert digest(saved) == old_hash
    old = json.loads(saved.read_text())['trace']
    ref = next(r for r in primary if r['wall']=='peel' and r['supply']=='closed'
               and r['stiffness_ratio']==0 and r['n']==96)
    with np.load(out / ref['trace']) as current:
        index = np.rint(60*np.array(old['minute'])).astype(int)
        archive_error = max(float(np.max(abs(current[new][index]-old[key])))
                            for new,key in [('delivered_pL','exported_pL'),('stored_pL','stored_pL')])
    # Closed rigid pair under zero receiver stiffness has an independent exact solution.
    track = measurements()[PRIMARY]
    a0, b0 = track[2]
    p = current_physics()
    case = Case('rigid')
    resistance = (12*p.viscosity*np.log(p.rim/p.inner)/(p.angle*case.gap**3)
                  + 12*p.viscosity/case.outlet**3)
    exact = a0 * -np.expm1(-case.load*24*60/(1000*resistance*a0))
    rigid = run((case,96,'BDF'), inventory=a0, receiver=ReceivingPocket(b0,0.))
    rigid_error = float(abs(rigid['delivered_pL'][1500]-exact))
    return dict(tolerances=tolerance, comparisons=audits, archived_trace_error_pL=archive_error,
                rigid_error_pL=rigid_error, maximum_water_error_pL=max(r['water_error_pL'] for r in rows),
                passed=all(a['passed'] for a in audits) and archive_error < 1e-6 and rigid_error < 1e-10)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('output', type=Path)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    protocol = HERE / 'protocol.md'
    if digest(protocol) != 'e49e18211d49494ec97c1e8048f57ad5fc83203952714ea315cdac69ecebda64':
        raise ValueError('Unexpected protocol')
    tracks = measurements()
    supplies = ('closed','pre_event','event_budget')
    scenarios = [('peel', k, s) for k in (1., .25, 0.) for s in supplies]
    scenarios.extend((wall, 1., s) for wall in ('rigid','thicken') for s in supplies[:2])
    jobs = [(args.output, w,k,s,PRIMARY,n,m) for w,k,s in scenarios
            for n,m in ((96,'BDF'),(192,'BDF'),(192,'Radau'))]
    jobs.extend((args.output,'peel',1.,s,t,96,'BDF') for s in supplies for t in ('1.5','2.1'))
    args.output.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(args.workers) as pool:
        rows = list(pool.map(simulate, jobs))
    audit = qualify(rows, args.output)
    rates = np.stack([observed_rates(v) for v in tracks.values()])
    track = tracks[PRIMARY]
    minute = np.arange(3601)/60 + 5
    baselines = {}
    for name, slope in [('persistence',np.zeros(2)), ('pre_event_linear',(track[2]-track[0])/5)]:
        a,b = np.maximum(track[2] + (minute[:,None]-5)*slope, 0).T
        baselines[name] = score(minute,a,b,rates.min(axis=0),rates.max(axis=0))
    records = dict(protocol_sha256=digest(protocol), solver_sha256=digest(MECHANICS/'simulate.py'),
                   runner_sha256=digest(Path(__file__)),
                   data_sha256={p:digest(DRAINAGE/p) for p in ('predictions.json','extra_images.json')},
                   times_min=TIMES, intervals_min=WINDOWS,
                   observations_pL={t:v.tolist() for t,v in tracks.items()},
                   rate_bands_pL_min=[rates.min(axis=0).tolist(),rates.max(axis=0).tolist()],
                   baselines=baselines, scenarios=rows, audit=audit)
    (args.output/'results.json').write_text(json.dumps(records,indent=2,allow_nan=False)+'\n')
    print(f'{len(rows)} runs, {len(audit["comparisons"])} numerical comparisons, audit passed={audit["passed"]}')
    if not audit['passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
