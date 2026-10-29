"""Moving crossed-age wait/challenge, reusing accepted six-unit wait prefixes."""
import argparse
import fcntl
import os
import time
import types
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import torch

from . import moving_crossed_age_response as prior
from . import delayed_crossed_age_response as frozen
from .checkpoint_io import SinglePassOptimizedGpu, WRITER
from .moving_equal_amount_response import add_amount, delivered_amount, moving_waveform, rms
from .qualify_development_gpu import read, write, pin, digest, verify

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-delayed-crossed-age-response')
WAIT = 24.
PREFIX = 6.
TIMES = np.arange(41)*.15
old = prior.old


def chemistry(path):
    with np.load(path) as z:
        return np.stack((z['activator'], z['inhibitor'])), z['chemical_correction'].copy()


def save_once(path, data):
    if path.exists():
        if read(path) != data:
            raise ValueError('Registered record drift: '+str(path))
    else:
        write(path, data)


def grid(history, origin, duration):
    times = np.arange(round(duration/.15)+1)*.15
    if len(history) != len(times):
        raise ValueError('Incomplete observation grid')
    np.testing.assert_allclose([h['elapsed'] for h in history], times, rtol=0, atol=1e-10)
    np.testing.assert_allclose([h['time'] for h in history], origin+times, rtol=0, atol=1e-10)


def stitch(prefix, tail, environment_age):
    grid(prefix, environment_age, PREFIX)
    grid(tail, environment_age+PREFIX, WAIT-PREFIX)
    if prefix[-1]['ids'] != tail[0]['ids'] or prefix[-1]['parents'] != tail[0]['parents']:
        raise ValueError('Wait junction lineage changed')
    np.testing.assert_array_equal(prefix[-1]['chemistry'], tail[0]['chemistry'])
    for name in ['volumes', 'delta', 'polarity', 'centers']:
        np.testing.assert_allclose(prefix[-1][name], tail[0][name], rtol=0, atol=1e-12)
    result = prefix + [dict(h, elapsed=h['elapsed']+PREFIX) for h in tail[1:]]
    grid(result, environment_age, WAIT)
    return result


def prepare(root):
    if root.exists():
        raise FileExistsError(root)
    inputs = [Path('docs/moving_delayed_crossed_age_response.md')]
    accepted = {}
    for name in ['moving_crossed_age_response', 'delayed_crossed_age_response']:
        file = Path('docs')/(name+'_assessment.json')
        a = read(file)
        if not a['scoped_'+name+'_accepted'] or digest(a['review_path']) != a['review_sha256']:
            raise ValueError('Prerequisite acceptance drift')
        pf = Path(a['root'])/'protocol.json'
        if digest(pf) != a['protocol_sha256']:
            raise ValueError('Prerequisite protocol drift')
        accepted[name] = a
        inputs.extend([file, pf, Path(a['review_path'])])
    a = accepted['moving_crossed_age_response']; base = Path(a['root'])
    parent = read(base/'protocol.json'); review = read(a['review_path'])
    for path, expected in parent['source_sha256'].items():
        if digest(path) != expected:
            raise ValueError('Accepted numerical source changed: '+path)
    if prior.q.provenance() != parent['backend_provenance']:
        raise ValueError('Accepted backend changed')
    f = accepted['delayed_crossed_age_response']; fp = read(Path(f['root'])/'protocol.json')
    fr = read(f['review_path']); jobs = []
    for j in parent['jobs']:
        if j['sign'] != 0:
            continue
        folder = base/j['key']
        for name in ['result.json', 'history.json', 'chemistry.npz', 'final.npz']:
            path = folder/name
            prior.frozen.checked_source(path, review)
            inputs.append(path)
        prior.timing.check_pinned(Path(j['source']), parent['input_sha256'])
        inputs.append(Path(j['source']))
        r = read(folder/'result.json'); h = read(folder/'history.json')
        if r['job'] != j or not r['passed']:
            raise ValueError('Accepted wait prefix mismatch')
        prior.check_grid(h, j['origin'])
        u, e = chemistry(folder/'final.npz')
        np.testing.assert_array_equal(u, h[-1]['chemistry'])
        jobs.append(dict(j, key=j['key'].replace('_control_', '_wait_'),
            source=str((folder/'final.npz').resolve()), source_sha256=digest(folder/'final.npz'),
            initial=u.tolist(), initial_correction=e.tolist(), origin=j['origin']+PREFIX,
            stage='wait', horizon=WAIT-PREFIX, prefix_folder=str(folder.resolve()),
            immediate_template=j, dose=None, pulse_amount=0., delivered=np.zeros_like(u).tolist()))
    if len(jobs) != 24 or any(j['environment_age'] == j['state_age'] for j in jobs):
        raise ValueError('Expected 24 crossed-age wait tails')
    contexts = [c for c in fp['contexts'] if c['environment_age'] != c['state_age']]
    for c in contexts:
        # The accepted frozen protocol pins the original, solver-specific waits.
        prior.timing.check_pinned(Path(c['relaxation_source']), fp['input_sha256'])
        inputs.append(Path(c['relaxation_source']))
        path = Path(f['root'])/c['key']/'paths.npz'
        prior.frozen.checked_source(path, fr)
        inputs.append(path)
    p = {k:parent[k] for k in ['physical_limits', 'prefix_limits', 'prefix_steps',
        'gpu_uuid', 'homologous_limits', 'interval', 'restart_steps',
        'waveform_max_error', 'backend_provenance', 'effect_floor', 'solver_waveform_limit']}
    p.update(jobs=jobs, histories=[1101,1102,1103], independent_histories=3,
        wait=WAIT, reused_prefix=PREFIX, challenge_duration=6., new_paths=144,
        new_wait_tails=24, new_delayed_paths=72, new_immediate_pulses=48,
        reused_immediate_controls=24, primary_delayed_comparisons=12,
        immediate_comparisons=12, frozen_contexts=contexts, frozen_dose_plan=fp['dose_plan'],
        dose_policy='min(accepted frozen dose, 9% of minimum moving post-wait and transfer activator amount across four preparations and both clocks); fixed before challenges',
        restart_elapsed_by_stage=dict(wait=[9.], delayed=[3.], immediate=[3.]),
        mechanical_branch='polarity', recipient_position='high', writer=WRITER, compression=1,
        source_sha256=pin([*Path('embryo').glob('*.py'), *Path('embryo').glob('*.cu'),
                          Path('tests/test_moving_delayed_crossed_age_response.py')]),
        input_sha256=pin(set(inputs)))
    root.mkdir(parents=True)
    write(root/'protocol.json', p)
    write(root/'status.json', dict(state='prepared', protocol_sha256=digest(root/'protocol.json')))


def start(j):
    if digest(j['source']) != j['source_sha256']:
        raise ValueError('Checkpoint drift')
    if j['stage'] == 'immediate':
        sim = prior.timing.start(j)
    else:
        sim = SinglePassOptimizedGpu.restore(j['source'])
        if sim.time != j['origin'] or sim.config.dt != j['dt']:
            raise ValueError('Continuation clock mismatch')
        if j['stage'] == 'wait':
            np.testing.assert_array_equal(torch.stack((sim.activator, sim.inhibitor)).cpu().numpy(), j['initial'])
            np.testing.assert_array_equal(sim.chemical_correction.cpu().numpy(), j['initial_correction'])
        for name, value in [('activator',j['initial'][0]), ('inhibitor',j['initial'][1]),
                            ('chemical_correction',j['initial_correction'])]:
            getattr(sim, name).copy_(torch.tensor(value, dtype=torch.float64, device=sim.device))
    if sim.withdrawal['final_scale'] != 1. or sim.host.divisions or len(sim.ids) != 16:
        raise ValueError('Unexpected mechanics/lineage state')
    sim.config.steps = old.elapsed_steps(j['origin']+j['horizon'], j['dt'])
    sim.config.validate()
    return sim


def adapted_source(horizon):
    if horizon not in [18., 6.]:
        raise ValueError('Unregistered horizon')
    source = prior.timing.adapted_source()
    if source.count('len(history)!=161') != 1:
        raise ValueError('Runner changed')
    return source.replace('len(history)!=161', f'len(history)!={round(horizon/.15)+1}')


def run_path(root, j, p):
    prefix = types.FunctionType(old.q.prefix.__code__,
        dict(old.q.prefix.__globals__, WithdrawalGpu=SinglePassOptimizedGpu))
    adapter = types.SimpleNamespace(prefix=prefix, WithdrawalGpu=SinglePassOptimizedGpu,
                                    DevelopmentGpu=old.q.DevelopmentGpu)
    ns = dict(old.run_path.__globals__, start=start, DURATION=j['horizon'], q=adapter)
    exec(compile(adapted_source(j['horizon']), '<moving-delayed-crossed-age>', 'exec'), ns)
    local = dict(p, restart_elapsed=p['restart_elapsed_by_stage'][j['stage']])
    return ns['run_path'](root, j, local)


def completed_path(root, j):
    folder = root/j['key']
    if (folder/'failure.json').exists():
        raise ValueError('Recorded numerical failure requires review')
    if not (folder/'result.json').exists():
        return False
    r = read(folder/'result.json')
    if (not r['passed'] or r['job'] != j or r['protocol_sha256'] != digest(root/'protocol.json')
            or abs(r['final_time']-j['origin']-j['horizon']) > 1e-10):
        raise ValueError('Completed job identity drift')
    for path, expected in r['evidence_sha256'].items():
        if digest(path) != expected:
            raise ValueError('Completed evidence drift')
    grid(read(folder/'history.json'), j['origin'], j['horizon'])
    return True


def waiting_history(root, j):
    return stitch(read(Path(j['prefix_folder'])/'history.json'),
                  read(root/j['key']/'history.json'), j['environment_age'])


def pair_gate(root, jobs, p):
    if len(jobs) != 2 or [j['level'] for j in jobs] != ['fine','refined']:
        raise ValueError('Expected paired clocks')
    hs = []
    for j in jobs:
        h = read(root/j['key']/'history.json'); grid(h, j['origin'], j['horizon'])
        hs.append(waiting_history(root, j) if j['stage']=='wait' else h)
    errors, missing = old.homologous_errors(*hs)
    passed = not missing and all(np.isfinite(v) and v <= p['homologous_limits'][k] for k,v in errors.items())
    report = dict(cases=[j['key'] for j in jobs], errors=errors, missing=missing, passed=passed,
                  full_elapsed_horizon=WAIT if jobs[0]['stage']=='wait' else 6.)
    write(root/(jobs[0]['key']+'-comparison.json'), report)
    if not passed:
        raise FloatingPointError('Full-window timestep gate failed')
    return report


def calibrated_dose(cap, amounts):
    amounts = np.asarray(amounts)
    if not np.isfinite(amounts).all() or np.any(amounts <= 0) or not np.isfinite(cap) or cap <= 0:
        raise ValueError('Invalid dose calibration')
    return float(min(cap, .09*amounts.min()))


def pulse(u, e, cell, v, dose, sign):
    if sign not in [-1,0,1] or not np.isfinite(dose) or not 0 < dose <= .1*u[0,cell]*v[cell]:
        raise ValueError('Unsafe challenge dose')
    initial, correction = add_amount(u,e,cell,sign*dose,v[cell]) if sign else (u.copy(),e.copy())
    actual = delivered_amount(u,e,initial,correction,v)
    expected = np.zeros_like(actual); expected[0,cell] = sign*dose
    if abs(actual-expected).max() > 1e-10*dose:
        raise ValueError('Delivered amount mismatch')
    return initial, correction, actual


def challenge_jobs(root, p, seed):
    waits = [j for j in p['jobs'] if j['seed']==seed]
    amounts, endpoints, pins = [], {}, {}
    for j in waits:
        if not completed_path(root, j):
            raise ValueError('Wait incomplete')
        folder = root/j['key']; source = folder/'final.npz'
        u,e = chemistry(source); h = read(folder/'history.json')[-1]
        v = np.array(h['volumes']); cell = j['cell']
        np.testing.assert_array_equal(u,h['chemistry'])
        if h['time'] != j['environment_age']+WAIT or h['ids'][cell] != j['cell_id']:
            raise ValueError('Wrong waiting endpoint')
        endpoints[j['key']] = (source,u,e,v)
        start = read(Path(j['prefix_folder'])/'history.json')[0]
        amounts.extend([u[0,cell]*v[cell], start['chemistry'][0][cell]*start['volumes'][cell]])
        for f in [source,folder/'history.json',folder/'result.json']:
            pins[str(f.resolve())] = digest(f)
    cap = next(x['dose'] for x in p['frozen_dose_plan'] if x['history']==seed)
    dose = calibrated_dose(cap, amounts)
    dose_record = dict(history=seed, dose=dose, frozen_dose_cap=cap, limiting_amount=min(amounts),
                       sampled_amounts=amounts, waiting_evidence_sha256=pins)
    save_once(root/f'h{seed}-dose.json', dose_record)
    jobs = []
    for stage, signs in [('delayed',[0,-1,1]), ('immediate',[-1,1])]:
        # Keep each coarse/refined pair adjacent.
        for env,age in [(18,78),(78,18)]:
            for state in ['low','high']:
                for sign in signs:
                    for j in [j for j in waits if (j['environment_age'],j['state_age'],j['state'])==(env,age,state)]:
                        source,u,e,v = endpoints[j['key']]
                        template = j
                        if stage == 'immediate':
                            template = j['immediate_template']; source = Path(template['source'])
                            u,e = np.array(template['initial']), np.array(template['initial_correction'])
                            v = np.array(read(Path(j['prefix_folder'])/'history.json')[0]['volumes'])
                        initial,cor,actual = pulse(u,e,j['cell'],v,dose,sign)
                        label = {0:'control',-1:'minus',1:'plus'}[sign]
                        key = f"h{seed}_env{env}_state{age}_{state}_{stage}_{label}_{j['level']}"
                        jobs.append(dict(template,key=key,stage=stage,horizon=6.,source=str(source.resolve()),
                            source_sha256=digest(source),origin=float(env+(WAIT if stage=='delayed' else 0)),
                            initial=initial.tolist(),initial_correction=cor.tolist(),dose=dose,
                            sign=sign,pulse_amount=sign*dose,delivered=actual.tolist(),
                            wait_key=j['key'],prefix_folder=j['prefix_folder']))
    if len(jobs) != 40:
        raise ValueError('Incomplete challenge manifest')
    save_once(root/f'h{seed}-challenges.json',dict(dose_sha256=digest(root/f'h{seed}-dose.json'),jobs=jobs))
    return jobs


def frozen_reference(root, p, seed, dose):
    """Matched-dose, full frozen wait counterfactual; distinct from local solver checks."""
    folder = root/f'h{seed}-frozen-reference'; record = folder/'result.json'
    if record.exists():
        r = read(record)
        if r['dose'] != dose or r['protocol_sha256'] != digest(root/'protocol.json'):
            raise ValueError('Frozen reference identity drift')
        for path, expected in r['evidence_sha256'].items():
            if digest(path) != expected: raise ValueError('Frozen reference evidence drift')
        return r
    folder.mkdir(exist_ok=True); waves = {}; pins = {}; max_log=0.; max_wave=0.
    for c in [c for c in p['frozen_contexts'] if c['history']==seed]:
        data = {}; cell=c['cell']; v=c['volumes'][cell]
        for stage in ['immediate','delayed']:
            for method, solver in frozen.METHODS.items():
                u=np.array(c['transfer_initial'] if stage=='immediate' else c['challenge_initial'][method])
                for sign,label in [(0,'control'),(-1,'minus'),(1,'plus')]:
                    start=u.copy();start[0,cell]+=sign*dose/v
                    data[f'{stage}_{label}_{method}']=frozen.solve(start,c['delta'],solver)
            for label in ['control','minus','plus']:
                max_log=max(max_log,float(abs(np.log(data[f'{stage}_{label}_dop']/data[f'{stage}_{label}_radau'])).max()))
            for sign,label in [(-1,'minus'),(1,'plus')]:
                for method in frozen.METHODS:
                    w=(data[f'{stage}_{label}_{method}'][:,:,cell]-data[f'{stage}_control_{method}'][:,:,cell])*v/dose
                    waves[stage,c['environment_age'],c['state_age'],c['state'],sign,method]=w
                max_wave=max(max_wave,float(abs(waves[stage,c['environment_age'],c['state_age'],c['state'],sign,'dop']-
                                               waves[stage,c['environment_age'],c['state_age'],c['state'],sign,'radau']).max()))
        file=folder/(c['key']+'.npz');np.savez_compressed(file,times=TIMES,**data);pins[str(file.resolve())]=digest(file)
    if max_log>1e-5 or max_wave>p['solver_waveform_limit']:
        raise FloatingPointError('Matched frozen reference solver error')
    records=[]
    for stage in ['immediate','delayed']:
        for env,age in [(18,78),(78,18)]:
            for sign in [-1,1]:
                effects={m:waves[stage,env,age,'high',sign,m]-waves[stage,env,age,'low',sign,m] for m in frozen.METHODS}
                report=prior.classify_effect(effects['dop'],effects['radau'],p['effect_floor'])
                records.append(dict(stage=stage,environment_age=env,state_age=age,sign=sign,
                    distances=dict(dop=report['distances']['fine'],radau=report['distances']['refined']),
                    threshold=report['threshold'],resolved=report['resolved']))
    r=dict(history=seed,dose=dose,protocol_sha256=digest(root/'protocol.json'),comparisons=records,
           max_log_error=max_log,max_waveform_error=max_wave,evidence_sha256=pins)
    write(record,r);return r


def load_wave(root, j, control):
    folder=root/j['key']; hp=read(folder/'history.json');hc=read(control/'history.json')[:41]
    grid(hp,j['origin'],6.);grid(hc,j['origin'],6.)
    if any(x['ids']!=y['ids'] or x['parents']!=y['parents'] for x,y in zip(hp,hc)):
        raise ValueError('Pulse/control correspondence')
    with np.load(folder/'chemistry.npz') as z,np.load(control/'chemistry.npz') as zc:
        np.testing.assert_allclose(z['times'],TIMES,rtol=0,atol=1e-10)
        np.testing.assert_allclose(zc['times'][:41],TIMES,rtol=0,atol=1e-10)
        a,b=z['moving'],zc['moving'][:41]
        np.testing.assert_array_equal(a,[h['chemistry'] for h in hp])
        np.testing.assert_array_equal(b,[h['chemistry'] for h in hc])
        v,vc=np.array([h['volumes'] for h in hp]),np.array([h['volumes'] for h in hc])
        wave=moving_waveform(a,b,v,vc,j['cell'],j['pulse_amount'])
        np.testing.assert_allclose(wave[0],[j['sign'],0.],rtol=0,atol=1e-9)
        # Same starting geometry within each pulse/control pair, frozen locally.
        cell=j['cell']; delta=np.array(hp[0]['delta'])
        np.testing.assert_allclose(delta,hc[0]['delta'],rtol=0,atol=1e-12)
        pr=old.frozen_solve(np.array(hp[0]['chemistry']),delta,cell,0.,1.,TIMES,'Radau')
        cr=old.frozen_solve(np.array(hc[0]['chemistry']),delta,cell,0.,1.,TIMES,'Radau')
        err=float(abs(((pr[:,:,cell]-cr[:,:,cell])-(z['frozen'][:,:,cell]-zc['frozen'][:41,:,cell]))*v[0,cell]/j['dose']).max())
    return wave,err


def assess(root, p, seed, jobs):
    reference=read(root/f'h{seed}-frozen-reference'/'result.json')
    records=[];waves={};max_solver=0.
    for j in jobs:
        if j['sign']==0:continue
        if j['stage']=='immediate':control=Path(j['prefix_folder'])
        else:
            c=next(x for x in jobs if x['sign']==0 and
                (x['environment_age'],x['state_age'],x['state'],x['level'])==
                (j['environment_age'],j['state_age'],j['state'],j['level']))
            control=root/c['key']
        wave,err=load_wave(root,j,control);max_solver=max(max_solver,err)
        waves[j['stage'],j['environment_age'],j['state_age'],j['state'],j['sign'],j['level']]=wave
    if not np.isfinite(max_solver) or max_solver>p['solver_waveform_limit']:
        raise FloatingPointError('Local frozen normalized response solver gate')
    for stage in ['immediate','delayed']:
        for env,age in [(18,78),(78,18)]:
            for sign in [-1,1]:
                error=max(float(abs(waves[stage,env,age,state,sign,'fine']-waves[stage,env,age,state,sign,'refined']).max()) for state in ['low','high'])
                if not np.isfinite(error) or error>p['waveform_max_error']:
                    raise FloatingPointError('Normalized response timestep gate')
                effects={l:waves[stage,env,age,'high',sign,l]-waves[stage,env,age,'low',sign,l] for l,_ in old.LEVELS}
                r=prior.classify_effect(effects['fine'],effects['refined'],p['effect_floor'])
                f=next(x for x in reference['comparisons'] if (x['stage'],x['environment_age'],x['state_age'],x['sign'])==(stage,env,age,sign))
                records.append(dict(history=seed,stage=stage,environment_age=env,state_age=age,sign=sign,
                    **r,waveform_clock_max=error,local_frozen_solver_waveform_max=max_solver,
                    full_frozen_reference=f,primary=stage=='delayed'))
    retention=[]
    for env,age in [(18,78),(78,18)]:
        for level,_ in old.LEVELS:
            js=[next(j for j in p['jobs'] if (j['seed'],j['environment_age'],j['state_age'],j['state'],j['level'])==(seed,env,age,state)) for state in ['low','high']]
            hs=[waiting_history(root,j) for j in js]
            sep=frozen.separation(np.array([h['chemistry'] for h in hs[0]]),np.array([h['chemistry'] for h in hs[1]]),js[0]['cell'])
            retention.append(dict(environment_age=env,state_age=age,level=level,times=(np.arange(161)*.15).tolist(),**sep))
    write(root/f'h{seed}-responses.json',records)
    write(root/f'h{seed}-waiting-separation.json',retention)
    return records


def run(root, resume=False):
    p=read(root/'protocol.json')
    with (root/'run.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        previous=read(root/'status.json')
        if previous['state'] not in (['prepared','running','interrupted'] if resume else ['prepared']) or previous['protocol_sha256']!=digest(root/'protocol.json'):
            raise ValueError('Ineligible launch/resume; numerical failures require review')
        verify(p)
        if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or prior.q.provenance()!=p['backend_provenance']:
            raise ValueError('GPU/backend drift')
        torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False
        stamp=datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%fZ');began=time.monotonic();done=0
        (root/'attempts').mkdir(exist_ok=True)
        write(root/'attempts'/(stamp+'.json'),dict(previous_status=previous,resume=resume,pid=os.getpid()))
        common=dict(protocol_sha256=digest(root/'protocol.json'),total=144,attempt=stamp)
        def batch_run(batch):
            nonlocal done
            for j in batch:
                save_once(root/(j['key']+'-registered.json'),j)
                write(root/'status.json',dict(common,state='running',completed=done,current=j['key'],stage=j['stage'],seconds=time.monotonic()-began))
                if not (resume and completed_path(root,j)):
                    folder=root/j['key']
                    if folder.exists():
                        if not resume:raise ValueError('Existing path on fresh launch')
                        if (folder/'failure.json').exists():raise ValueError('Numerical failure requires review')
                        archive=root/'interrupted'/stamp;archive.mkdir(parents=True,exist_ok=True)
                        folder.rename(archive/j['key'])
                    run_path(root,j,p)
                done+=1;print(j['key'],'PASS',flush=True)
            pair_gate(root,batch,p)
        try:
            # All wait endpoints precede dose registration and all new challenges.
            for i in range(0,len(p['jobs']),2):batch_run(p['jobs'][i:i+2])
            manifests={}
            for seed in p['histories']:
                manifests[seed]=challenge_jobs(root,p,seed)
                frozen_reference(root,p,seed,read(root/f'h{seed}-dose.json')['dose'])
            all_records=[]
            for seed,jobs in manifests.items():
                for i in range(0,len(jobs),2):batch_run(jobs[i:i+2])
                all_records.extend(assess(root,p,seed,jobs))
            if done!=144 or len(all_records)!=24:raise ValueError('Incomplete experiment')
            write(root/'responses.json',all_records);verify(p)
            write(root/'status.json',dict(common,state='completed_pending_review',completed=done,seconds=time.monotonic()-began))
        except BaseException as error:
            state='interrupted' if isinstance(error,KeyboardInterrupt) else 'failed'
            write(root/'status.json',dict(common,state=state,completed=done,error=repr(error),seconds=time.monotonic()-began))
            raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run','resume'])
    parser.add_argument('--root',type=Path,default=ROOT);args=parser.parse_args()
    if args.action=='prepare':prepare(args.root)
    else:run(args.root,resume=args.action=='resume')
