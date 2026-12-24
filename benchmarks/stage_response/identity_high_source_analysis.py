"""Produce predeclared descriptive high-source readouts from saved trajectories.

A fixed-input fold is a reference; this code never asserts a population fold.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import root
from embryo import identity_mode_ramp as M
from embryo.reporting import write_json

ROOT = Path(__file__).resolve().parents[2]
FOLD = 0.0662813505
N = 16


def analyze_one(path, parent, branch):
    context, arm, profile, solver = path.stem.split('-')
    assert profile == 'uniform'
    with np.load(path) as data:
        t, y = data['times'], data['state']
    F = y[:,4*N] if context == 'shared' else y[:,4*N:5*N].mean(axis=1)
    cells = y[:,:4*N].reshape(-1,N,4).mean(axis=1)
    initial = F[0]
    above = np.flatnonzero(F > FOLD)
    bracket = None
    if len(above):
        i = int(above[0])
        if i > 0 and F[i-1] <= FOLD:
            bracket = {'times':[float(t[i-1]),float(t[i])], 'ligand':[float(F[i-1]),float(F[i])]}
            model, _ = M.make_model(parent,'shared',1)
            available = [r for r in branch['rows'] if r['F'] <= FOLD]
            if not available:
                bracket['prior_fixed_input_root'] = {'nearby':False, 'status':'inconclusive_empty_branch'}
            else:
                prior = min(available, key=lambda r: abs(r['F'] - F[i-1]))
                try:
                    result = root(lambda x: model.cell.rhs(x,F[i-1]), np.array(prior['cell']),
                                  jac=lambda x: model.cell.jacobian(x,F[i-1]), tol=1e-11)
                    finite = np.isfinite(result.x).all()
                    residual = float(np.max(np.abs(model.cell.rhs(result.x,F[i-1])))) if finite else None
                    distance = float(np.max(np.abs((cells[i-1]-result.x)/model.cell.upper_bounds))) if finite else None
                    physical = bool(finite and np.all(result.x >= 0) and np.all(result.x <= model.cell.upper_bounds))
                    nearby = bool(result.success and physical and residual <= 1e-10 and distance <= .02)
                    bracket['prior_fixed_input_root'] = {'success':bool(result.success), 'residual':residual,
                        'physical':physical, 'normalized_distance':distance, 'nearby':nearby,
                        'status':'nearby' if nearby else 'inconclusive_root_or_distance'}
                except (ValueError, FloatingPointError, RuntimeError):
                    bracket['prior_fixed_input_root'] = {'nearby':False, 'status':'inconclusive_root_error'}
    return {'context':context,'arm':arm,'solver':solver,'signal_initial':float(initial),
            'signal_min':float(F.min()),'signal_max':float(F.max()),
            'signal_max_change_over_initial':float((F.max()-initial)/initial),
            'signal_at_landmarks':{str(k):float(F[np.where(t==k)[0][0]]) for k in (0,100,200,300,400)},
            'cell_at_landmarks':{str(k):cells[np.where(t==k)[0][0]].tolist() for k in (0,100,200,300,400)},
            'first_sampled_above_fixed_input_fold':bracket}


def analyze_modes(folder):
    out=[]
    for path in sorted((folder/'modes').glob('*.npz')):
        with np.load(path) as d:
            times, eig, gain = d['times'], d['instantaneous'], d['gain']
        positive=np.flatnonzero(eig > 0)
        out.append({'mode':path.stem,'max_instantaneous_real':float(eig.max()),
                    'first_sampled_positive':float(times[positive[0]]) if len(positive) else None,
                    'max_gain':float(gain.max()),'max_gain_time':float(times[gain.argmax()])})
    return out


def main(folder):
    folder=Path(folder)
    result=json.loads((folder/'result.json').read_text())
    if result['case_count'] != 48 or result['mode_count'] != 40:
        raise ValueError('refuse to treat incomplete study as full results')
    parent=json.loads((ROOT/'docs/fresh_identity_protocol.json').read_text())
    branch=json.loads((folder/'equilibrium_branch.json').read_text())
    cases=[analyze_one(folder/'cases'/f'{c}-{a}-uniform-{s}.npz',parent,branch)
           for c in ('shared','ring') for a in ('baseline','ramp') for s in ('Radau','BDF')]
    paired=[]
    for context in ('shared','ring'):
        for arm in ('baseline','ramp'):
            ca = next(x for x in cases if x['context']==context and x['arm']==arm and x['solver']=='Radau')
            cb = next(x for x in cases if x['context']==context and x['arm']==arm and x['solver']=='BDF')
            paths=[folder/'cases'/f'{context}-{arm}-uniform-{sol}.npz' for sol in ('Radau','BDF')]
            arrays=[]
            for path in paths:
                with np.load(path) as d:
                    y=d['state']
                    arrays.append(y[:,4*N] if context=='shared' else y[:,4*N:5*N].mean(axis=1))
            discrepancy=float(np.max(np.abs(arrays[0]-arrays[1])))
            margins = [float(np.min(np.abs(x-FOLD))) for x in arrays]
            crossings=[x['first_sampled_above_fixed_input_fold'] for x in (ca,cb)]
            if min(margins) <= 5*discrepancy:
                status='unresolved_solver_disagreement_at_threshold'
            elif all(crossings) and crossings[0]['times']==crossings[1]['times']:
                status='bracketed_by_both_solvers_same_sample_interval'
            elif all(crossings):
                status='unresolved_solver_bracket_disagreement'
            elif not any(crossings) and all(float(x.max()) < FOLD for x in arrays):
                status='no_sampled_exceedance_both_solvers'
            else:
                status='unresolved_solver_bracket_disagreement'
            paired.append({'context':context,'arm':arm,'classification':status,
                           'maximum_sampled_signal_disagreement':discrepancy,
                           'minimum_threshold_margins':margins,
                           'solver_time_brackets':[x['times'] if x else None for x in crossings]})
    out={'scope':'Descriptive sampled time series, fixed-input fold reference only; no population fold or biological identity inference.',
         'sample_interval':2.0,'fold_reference':FOLD,'producer_numeric_gates_passed':result['decision']['passed'],
         'uniform_cases':cases,'paired_fold_brackets':paired,'modes':analyze_modes(folder)}
    dest=folder/'readouts.json'
    if dest.exists(): raise FileExistsError(dest)
    write_json(dest,out,sort_keys=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True)
    main(p.parse_args().output)
