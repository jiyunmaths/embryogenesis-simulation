"""Describe prior qualified ligand histories; no new integration or root search."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.communication_identity import sha, write


def concatenate(case, field):
    ts, values = [], []
    for phase in range(5):
        t = case[f'phase{phase}_times']
        v = case[f'phase{phase}_'+field]
        sl = slice(None) if phase == 0 else slice(1, None)
        ts.append(t[sl]); values.append(v[sl])
    return np.concatenate(ts), np.concatenate(values)


def exposure(times, signal, threshold):
    """Sample-bracket descriptors, without claiming exact crossing times."""
    t, s = np.asarray(times), np.asarray(signal)
    widths = np.diff(t)
    below = s < threshold
    return dict(minimum=float(s.min()), minimum_sample_time=float(t[np.argmin(s)]),
        first_below_sample_time=float(t[np.flatnonzero(below)[0]]) if below.any() else None,
        below_samples=int(below.sum()),
        sampled_both_endpoints_below_duration=float(widths[below[:-1]&below[1:]].sum()),
        sampled_any_endpoint_below_duration=float(widths[below[:-1]|below[1:]].sum()),
        linear_trapezoid_deficit=float(np.trapezoid(np.maximum(threshold-s, 0.), t)))


def classify(x, B):
    g, n = np.asarray(x)[..., 0]/B[0], np.asarray(x)[..., 1]/B[1]
    return np.where((n >= .8)&(g <= .1), 0,
        np.where((g >= .8)&(n <= .1), 1, np.where((g >= .25)&(n >= .25), 2, 3)))


def describe(cfg, output):
    output = Path(output); output.mkdir(parents=True, exist_ok=False)
    parent = Path(cfg['references']['endogenous']['root'])
    previous = json.loads((parent/'result.json').read_text())
    previous_audit = json.loads((parent/'independent_audit.json').read_text())
    if not (previous['complete'] and previous['numerical_pass'] and previous_audit['qualified']):
        raise ValueError('Only complete independently qualified parent data may be described')
    with np.load(parent/'initial.npz', allow_pickle=False) as data:
        initial = dict(data)
    folds_path = Path(cfg['references']['state_map']['root'])/'folds.json'
    folds = json.loads(folds_path.read_text())['roots']
    fold = max(folds, key=lambda x: x['state'][0])['signal']
    p = cfg['parameters']
    B = np.array([(p['vsg1']+p['vsg2'])/p['kdg'], (p['vsn1']+p['vsn2'])/p['kdn']])
    records, traces, hashes = [], {}, {'initial.npz': sha(parent/'initial.npz'),
        'result.json': sha(parent/'result.json'), 'independent_audit.json': sha(parent/'independent_audit.json')}
    for ci in range(2):
      for solver in cfg['causal']['solvers']:
       for pi in range(cfg['causal']['populations']):
        stem = f'c{ci}-{pi:02d}-local-undivided-{solver}'
        shared_stem = stem.replace('-local-', '-shared-')
        with np.load(parent/'cases'/(stem+'.npz'), allow_pickle=False) as data:
            case = dict(data)
        with np.load(parent/'cases'/(shared_stem+'.npz'), allow_pickle=False) as data:
            shared = {k: data[k] for k in data.files if k.endswith('_times') or k.endswith('_signal')}
        times, physical = concatenate(case, 'state')
        shared_times, shared_signal = concatenate(shared, 'signal')
        if not np.array_equal(times, shared_times): raise ValueError('Mismatched saved donor clocks')
        n = cfg['causal']['cells']; V = case['phase0_capacities']
        F = physical[:, 4*n:5*n]; mean = F@V/V.sum()
        x = physical[:, :4*n].reshape(len(times), n, 4)
        codes = classify(x, B)
        stable = initial['stable_codes'][ci, pi]
        late_codes = np.stack([classify(case[f'w{w}_GN'], B) for w in (1, 2, 3)])
        hashes['cases/'+stem+'.npz'] = sha(parent/'cases'/(stem+'.npz'))
        hashes['cases/'+shared_stem+'.npz'] = sha(parent/'cases'/(shared_stem+'.npz'))
        traces[stem+'_F'] = F; traces[stem+'_mean'] = mean
        traces[stem+'_GN'] = x[:, :, :2]; traces[stem+'_shared_signal'] = shared_signal
        for ancestor in np.flatnonzero((stable == 0)|(stable == 1)):
            band = int(stable[ancestor]); leave = codes[:, ancestor] != band
            records.append(dict(source_clock=ci, solver=solver, preparation=pi,
                ancestor=int(ancestor), source_band=band,
                retained_registered_windows=bool((late_codes[:, ancestor] == band).all()),
                final_instantaneous_band=int(codes[-1, ancestor]),
                first_sample_departure=float(times[np.flatnonzero(leave)[0]]) if leave.any() else None,
                own_fold_exposure=exposure(times, F[:, ancestor], fold),
                own_floor_exposure=exposure(times, F[:, ancestor], cfg['causal']['signal_floor']),
                cohort_mean_fold_exposure=exposure(times, mean, fold),
                shared_fold_exposure=exposure(times, shared_signal[:, ancestor], fold)))
    traces['times'] = times
    np.savez_compressed(output/'arrays.npz', **traces)
    groups = []
    for ci in range(2):
      for solver in cfg['causal']['solvers']:
       for band in (0, 1):
        group = [r for r in records if r['source_clock'] == ci and r['solver'] == solver and r['source_band'] == band]
        groups.append(dict(source_clock=ci, solver=solver, band=band, origins=len(group),
            retained=sum(r['retained_registered_windows'] for r in group),
            sampled_fold_crossings=sum(r['own_fold_exposure']['below_samples'] > 0 for r in group),
            sampled_fold_crossing_and_retained=sum(r['own_fold_exposure']['below_samples'] > 0 and r['retained_registered_windows'] for r in group)))
    result = dict(version='communication-identity-prior-diagnostics-v1', qualified_parent=True,
        g_fold=fold, signal_floor=cfg['causal']['signal_floor'], records=records, groups=groups,
        parent_hashes=hashes, fold_source_sha256=sha(folds_path), arrays_sha256=sha(output/'arrays.npz'),
        new_integrations=0, new_root_searches=0,
        interpretation='Post hoc descriptors of previously inspected data. Sample brackets are not exact crossing times or rigorous duration bounds. Fold crossing is not equivalent to lasting switching. No new causal or biological claim.')
    write(output/'result.json', result)
    return result
