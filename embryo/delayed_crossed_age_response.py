"""Frozen cross-age transfer, 24-unit wait, then a six-unit equal-dose challenge."""
import argparse
import fcntl
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from .attribute_persistence import rhs
from .feedback_endpoint_bistability import chemical_jacobian
from .crossed_age_response import effects, checked_source
from .equal_amount_state_response import amount_pulse, waveform, rms
from .qualify_development_gpu import read, write, pin, digest, verify

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/delayed-crossed-age-response')
WAIT = 24.
TIMES = np.arange(41)*.15
WAIT_TIMES = np.arange(161)*.15
METHODS = {'dop': 'DOP853', 'radau': 'Radau'}


def endpoint(path, times):
    path, times = np.asarray(path), np.asarray(times)
    if path.shape != (161, 2, 16) or not np.isfinite(path).all() or np.any(path <= 0):
        raise ValueError('Invalid full-tissue waiting trajectory')
    np.testing.assert_allclose(times, WAIT_TIMES, rtol=0, atol=1e-12)
    return path[-1].copy()


def safe_initials(endpoints, volumes, cell, dose):
    """Keep one common absolute dose; never silently resize an unsafe pulse."""
    out, fractions = {}, {}
    for method, u in endpoints.items():
        u = np.asarray(u)
        if not np.isfinite(dose) or not 0 < dose <= .1*u[0, cell]*volumes[cell]:
            raise ValueError('Original common dose exceeds the post-wait 10% bound')
        fractions[method] = float(dose/(u[0, cell]*volumes[cell]))
        out[method] = {}
        for sign, label in [(0, 'control'), (-1, 'minus'), (1, 'plus')]:
            initial, delivered = amount_pulse(u, volumes, cell, sign*dose)
            out[method][label] = dict(sign=sign, initial=initial.tolist(), delivered=delivered)
    return out, fractions


def common_dose(contexts):
    """One dose across all ages/states/solvers, with margin below the 10% bound."""
    original = {c['dose'] for c in contexts}
    if len(original) != 1:
        raise ValueError('Unmatched historical doses')
    minimum = min(np.array(u)[0,c['cell']]*c['volumes'][c['cell']]
                  for c in contexts for u in c['challenge_initial'].values())
    if not np.isfinite(minimum) or minimum <= 0:
        raise ValueError('Nonpositive post-wait amount')
    return min(original.pop(), .09*minimum), float(minimum)


def solve(initial, delta, method):
    initial, delta = np.asarray(initial), np.asarray(delta)
    jac = lambda t, y: chemical_jacobian(y.reshape(initial.shape), delta, 2., .02, .55)
    sol = solve_ivp(rhs(delta, 2., .02, .55), (0., 6.), initial.ravel(), method=method,
        t_eval=TIMES, rtol=1e-12, atol=1e-14, **({'jac': jac} if method == 'Radau' else {}))
    if not sol.success or not np.isfinite(sol.y).all() or np.any(sol.y <= 0):
        raise FloatingPointError('Challenge solver failure')
    return sol.y.T.reshape(41, *initial.shape)


def prepare(root):
    if root.exists():
        raise FileExistsError(root)
    af = Path('docs/crossed_age_response_assessment.json')
    mf = Path('docs/moving_crossed_age_response_assessment.json')
    a, m = read(af), read(mf)
    if not a['scoped_crossed_age_response_accepted'] or not m['scoped_moving_crossed_age_response_accepted']:
        raise ValueError('Missing prerequisite acceptance')
    for accepted in [a, m]:
        if digest(accepted['review_path']) != accepted['review_sha256'] or digest(Path(accepted['root'])/'protocol.json') != accepted['protocol_sha256']:
            raise ValueError('Acceptance drift')
    base = Path(a['root'])
    parent, review = read(base/'protocol.json'), read(a['review_path'])
    verify(parent)
    checked_source(base/'summary.json', review)
    inputs = [af, mf, Path(a['review_path']), Path(m['review_path']), base/'protocol.json',
        Path(m['root'])/'protocol.json', base/'summary.json', Path('docs/delayed_crossed_age_response.md'),
        Path('docs/delayed_crossed_age_response_dose_amendment.json')]
    contexts = []
    for c in parent['contexts']:
        if c['position'] != 'high':
            continue
        source = base/c['key']/'paths.npz'
        checked_source(source, review)
        inputs.append(source)
        with np.load(source) as z:
            initial = next(t['initial'] for t in c['trials'] if t['sign'] == 0)
            ends = {}
            for method in METHODS:
                np.testing.assert_array_equal(z['control_'+method][0], initial)
                ends[method] = endpoint(z['control_'+method], z['times'])
        err = float(abs(np.log(ends['dop']/ends['radau'])).max())
        if err > 1e-5:
            raise FloatingPointError('Inherited waiting error')
        contexts.append(dict(c, relaxation_source=str(source.resolve()),
            transfer_initial=initial, challenge_initial={k:v.tolist() for k,v in ends.items()},
            inherited_endpoint_log_error=err,
            challenge_time=c['environment_age']+WAIT, challenge_end_time=c['environment_age']+WAIT+6.))
    if len(contexts) != 24 or len({c['key'] for c in contexts}) != 24:
        raise ValueError('Incomplete factorial design')
    dose_plan=[]
    for seed in [1101,1102,1103]:
        selected=[c for c in contexts if c['history']==seed]
        dose,minimum=common_dose(selected)
        dose_plan.append(dict(history=seed,original_dose=selected[0]['dose'],dose=dose,minimum_post_wait_amount=minimum))
        for c in selected:
            c['original_dose']=c['dose'];c['dose']=dose
            c['trials'],c['post_wait_dose_fractions']=safe_initials(
                {k:np.array(v) for k,v in c['challenge_initial'].items()},c['volumes'],c['cell'],dose)
            c['immediate_trials'],_=safe_initials(
                {m:np.array(c['transfer_initial']) for m in METHODS},c['volumes'],c['cell'],dose)
    immediate = [x for x in read(base/'summary.json')['comparisons'] if x['position']=='high' and x['window']==6.]
    if len(immediate) != 54:
        raise ValueError('Missing immediate comparisons')
    p = dict(contexts=contexts, delay=WAIT, challenge_duration=6., times=TIMES.tolist(),
        independent_histories=3, histories=[1101,1102,1103], recipient_position='high',
        new_trajectories=120, new_delayed_trajectories=72, new_matched_immediate_pulses=48,
        reused_wait_trajectories=24, reused_immediate_control_prefixes=24,
        comparisons=54, classifications=108, primary_cross_age_comparisons=12,
        historical_immediate_comparisons=immediate, dose_plan=dose_plan,
        dose_policy='One per-history Q=min(original Q, 9% of the smallest post-wait target amount across all preparations and both solvers); matched immediate pulses recomputed',
        solver_log_limit=1e-5, solver_waveform_limit=1e-5, effect_floor=.01,
        source_sha256=pin([*map(Path,parent['source_sha256']), Path(__file__),
                          Path('tests/test_delayed_crossed_age_response.py')]), input_sha256=pin(set(inputs)))
    root.mkdir(parents=True)
    write(root/'protocol.json',p)
    write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))


def separation(a, b, cell):
    log = np.log(a/b)
    return dict(target_log_rms=np.sqrt(np.mean(log[:,:,cell]**2,axis=1)).tolist(),
                neighbor_log_rms=np.sqrt(np.mean(np.delete(log,cell,axis=2)**2,axis=(1,2))).tolist())


def assess(p, data):
    comparisons, retention = [], []
    for seed in p['histories']:
        contexts = [c for c in p['contexts'] if c['history']==seed]
        for sign, label in [(-1,'minus'),(1,'plus')]:
            waves={m:{} for m in METHODS};immediate={m:{} for m in METHODS};error=0.
            for c in contexts:
                key=(c['environment_age'],c['state_age'],c['state']);z=data[c['key']]
                for method in METHODS:
                    waves[method][key]=waveform(z[label+'_'+method],z['control_'+method],c['volumes'][c['cell']],c['cell'],sign*c['dose'])
                    immediate[method][key]=waveform(z['immediate_'+label+'_'+method],z['immediate_control_'+method],c['volumes'][c['cell']],c['cell'],sign*c['dose'])
                    np.testing.assert_allclose(waves[method][key][0],[sign,0],rtol=0,atol=1e-9)
                    np.testing.assert_allclose(immediate[method][key][0],[sign,0],rtol=0,atol=1e-9)
                error=max(error,float(abs(waves['dop'][key]-waves['radau'][key]).max()))
            if not np.isfinite(error) or error>p['solver_waveform_limit']:
                raise FloatingPointError('Inherited-plus-challenge normalized solver error')
            immediate_error=max(float(abs(immediate['dop'][k]-immediate['radau'][k]).max()) for k in immediate['dop'])
            if not np.isfinite(immediate_error) or immediate_error>p['solver_waveform_limit']:
                raise FloatingPointError('Matched immediate normalized solver error')
            es={m:effects(w) for m,w in waves.items()};old={m:effects(w) for m,w in immediate.items()}
            for name in es['dop']:
                threshold=max(p['effect_floor'],5*rms(es['dop'][name]-es['radau'][name],TIMES))
                values={m:rms(es[m][name],TIMES) for m in METHODS}
                if (values['dop']>threshold)!=(values['radau']>threshold):
                    raise FloatingPointError('Delayed classification disagreement')
                immediate_threshold=max(p['effect_floor'],5*rms(old['dop'][name]-old['radau'][name],TIMES))
                prior={m:rms(old[m][name],TIMES) for m in METHODS}
                if (prior['dop']>immediate_threshold)!=(prior['radau']>immediate_threshold):
                    raise FloatingPointError('Matched immediate classification disagreement')
                comparisons.append(dict(history=seed,position='high',sign=sign,window=6.,effect=name,
                    distances=values,threshold=threshold,resolved=values['dop']>threshold,
                    solver_waveform_max=error,immediate_distances=prior,
                    immediate_threshold=immediate_threshold,immediate_solver_waveform_max=immediate_error,
                    immediate_resolved=prior['dop']>immediate_threshold,
                    delay_waveform_change_rms={m:rms(es[m][name]-old[m][name],TIMES) for m in METHODS},
                    primary=name in ['state_separation_env18_state78','state_separation_env78_state18']))
        for env in [18,78]:
            for age in [18,78]:
                pair=[next(c for c in contexts if (c['environment_age'],c['state_age'],c['state'])==(env,age,state)) for state in ['low','high']]
                info={}
                for method in METHODS:
                    with np.load(pair[0]['relaxation_source']) as a,np.load(pair[1]['relaxation_source']) as b:
                        waiting=separation(a['control_'+method],b['control_'+method],pair[0]['cell'])
                    continued=separation(data[pair[0]['key']]['control_'+method],data[pair[1]['key']]['control_'+method],pair[0]['cell'])
                    info[method]=dict(wait=waiting,challenge=continued)
                retention.append(dict(history=seed,environment_age=env,state_age=age,
                    wait_times=WAIT_TIMES.tolist(),challenge_times_after_transfer=(WAIT+TIMES).tolist(),
                    separation=info,interpretation='Descriptive target and unweighted neighbor log distances; no equilibrium or identity classification'))
    return comparisons,retention


def run(root):
    p=read(root/'protocol.json')
    with (root/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        s=read(root/'status.json')
        if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):
            raise ValueError('Not prepared')
        verify(p);began=time.monotonic();data={};results=[]
        common=dict(protocol_sha256=digest(root/'protocol.json'),total=24)
        try:
            for c in p['contexts']:
                write(root/'status.json',dict(common,state='running',completed=len(results),current=c['key']))
                folder=root/c['key'];folder.mkdir();payload=dict(times=TIMES,elapsed_after_transfer=WAIT+TIMES);trials=[]
                for label in ['control','minus','plus']:
                    for method,solver in METHODS.items():
                        initial=np.array(c['trials'][method][label]['initial'])
                        payload[label+'_'+method]=solve(initial,np.array(c['delta']),solver)
                        if label=='control':
                            with np.load(c['relaxation_source']) as z:
                                payload['immediate_'+label+'_'+method]=z['control_'+method][:41].copy()
                        else:
                            initial=np.array(c['immediate_trials'][method][label]['initial'])
                            payload['immediate_'+label+'_'+method]=solve(initial,np.array(c['delta']),solver)
                    error=float(abs(np.log(payload[label+'_dop']/payload[label+'_radau'])).max())
                    if error>p['solver_log_limit']:
                        raise FloatingPointError('Full inherited chemical solver discrepancy')
                    immediate_error=float(abs(np.log(payload['immediate_'+label+'_dop']/payload['immediate_'+label+'_radau'])).max())
                    if immediate_error>p['solver_log_limit']:
                        raise FloatingPointError('Matched immediate chemical solver discrepancy')
                    trials.append(dict(label=label,solver_log_error=error,immediate_solver_log_error=immediate_error))
                np.savez_compressed(folder/'paths.npz',**payload);data[c['key']]=payload
                r=dict(context=c,trials=trials,paths_sha256=digest(folder/'paths.npz'))
                write(folder/'result.json',r);results.append(r);print(c['key'],'PASS',flush=True)
            comparisons,retention=assess(p,data);verify(p)
            write(root/'summary.json',dict(results=results,comparisons=comparisons,retention=retention,seconds=time.monotonic()-began))
            write(root/'status.json',dict(common,state='completed_pending_review',completed=24,new_trajectories=120,seconds=time.monotonic()-began))
        except Exception as error:
            write(root/'status.json',dict(common,state='failed',completed=len(results),error=repr(error)))
            raise


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['prepare','run'])
    parser.add_argument('--root',type=Path,default=ROOT)
    args=parser.parse_args();globals()[args.action](args.root)
