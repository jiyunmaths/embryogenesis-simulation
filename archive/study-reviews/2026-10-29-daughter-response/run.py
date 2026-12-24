"""Registered daughter-response screen and matched no-division controls."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import gc
import importlib.util
import json
from multiprocessing import get_context
import tempfile
import time
import traceback

import numpy as np
import torch

from embryo import regulatory_response as assay
from embryo.regulatory_checkpoint import CheckpointRegulatoryGpu
from embryo.output_paths import study_output

REPO = Path(__file__).resolve().parents[3]
CONFIG = REPO/'docs/daughter_response_config.json'


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module


BASE = load('response_mechanics', Path(__file__).parents[1]/'2026-10-29-regulatory-mechanics/run.py')
AUDIT = load('response_amount_audit', Path(__file__).parents[1]/'2026-10-29-regulatory-mechanics/audit.py')
CHECK = load('response_checkpoint_checks', Path(__file__).parents[1]/'2026-10-29-regulatory-checkpoint/run.py')
read, write, sha, now, logerr = BASE.read, BASE.write, BASE.sha, BASE.now, BASE.logerr
VARIANTS = ('Radau_original', 'BDF_original', 'Radau_tighter', 'BDF_tighter')


def skeleton():
    c = read(CONFIG); parent = read(Path(c['parent'])/'protocol.json')
    jobs = []
    for branch in ('control', 'combined'):
        for clock in ('fine', 'refined'):
            old = next(j for j in parent['jobs'] if j['branch'] == branch and j['clock'] == clock
                       and 'patterned' in j['names'])
            jobs.append(dict(old, key=f'no_division_{branch}_{clock}', group=f'no_division_{branch}',
                             names=['patterned'], indices=[1]))
    return dict(config=c, original=parent['original'], chemistry=parent['chemistry'],
                physical_limits=parent['physical_limits'], chemistry_limits=parent['chemistry_limits'],
                pair_limits=parent['pair_limits'], jobs=jobs)


def prepare():
    p = skeleton(); c = p['config']; root = Path(c['root']); source = Path(c['checkpoint_root'])
    assert root.resolve() == study_output('daughter-response')
    assert not root.exists(), 'Existing attempts must be retained'
    accepted = read(source/'assessment.json'); previous = read(source/'protocol.json')
    assert accepted['complete'] and accepted['passed'] and read(source/'status.json')['passed']
    assert accepted['protocol_sha256'] == sha(source/'protocol.json')
    CHECK.verify(previous)
    pins = dict(previous['pinned_sha256']); snapshots = {}
    for r in accepted['results']:
        j = r['job']; endpoint = r['roundtrips'][-1]
        assert endpoint['elapsed'] == 12 and endpoint['roundtrip_passed']
        f = Path(endpoint['file']); assert sha(f) == endpoint['sha256']
        batch = j['names'].index('patterned')
        snapshot = assay.export_checkpoint(f, batch, p['original']['mother_ids'])
        assert snapshot['time'] == 270 and len(snapshot['ids']) == 32
        snapshots[f"{j['branch']}_{j['clock']}"] = snapshot
        pins[str(f)] = endpoint['sha256']
    selected = assay.select_families(snapshots['control_refined'])
    for s in snapshots.values():
        for name in selected: assay.indices(s, selected, name)
    extras = [CONFIG, REPO/'docs/daughter_response.md', Path(__file__),
              REPO/'embryo/regulatory_response.py', REPO/'tests/test_regulatory_response.py',
              REPO/'tests/test_daughter_response_workflow.py',
              source/'assessment.json', source/'protocol.json', source/'status.json']
    # Pin every actually imported package source and the reused reference modules.
    for module in list(sys.modules.values()):
        f = getattr(module, '__file__', None)
        if f and str(Path(f).resolve()).startswith(str(REPO/'embryo')): extras.append(Path(f))
    extras += [Path(BASE.__file__), Path(AUDIT.__file__), Path(CHECK.__file__), Path(AUDIT.REF.__file__)]
    for f in set(extras): pins[str(f.resolve())] = sha(f)
    p.update(selected=selected, pinned_sha256=pins, independent_histories=[1101], new_histories=0,
             created_utc=now(), daughter_snapshots=list(snapshots))
    root.mkdir(); (root/'sources').mkdir(); (root/'snapshots').mkdir(); (root/'pairs').mkdir()
    for f in extras[:5]: (root/'sources'/f.name).write_bytes(f.read_bytes())
    for key, s in snapshots.items():
        file = root/'snapshots'/f'daughters_{key}.json'; write(file, s); pins[str(file)] = sha(file)
    write(root/'protocol.json', p)
    write(root/'status.json', dict(state='prepared', selected=selected, updated_utc=now()))
    print(json.dumps(dict(root=str(root), selected=selected, pins=len(pins))), flush=True)


def case_key(branch, clock, recipient, state, pulse):
    return f'{branch}_{clock}__{recipient}__{state}__{pulse}'


def frozen_task(args):
    root, stage, branch, clock, recipient, state, pulse = args
    root = Path(root); p = read(root/'protocol.json'); c = p['config']['frozen']
    snapshot = read(root/'snapshots'/f'{stage}_{branch}_{clock}.json')
    target, donor = assay.indices(snapshot, p['selected'], recipient)
    key = case_key(branch, clock, recipient, state, pulse); folder = root/stage
    begin = time.monotonic(); arrays = {}; records = {}
    try:
        for name in VARIANTS:
            method, tol = name.split('_')
            r = assay.solve(snapshot, target, donor, state, pulse, c, method, tol)
            arrays['times'] = r['times']; arrays[name] = r['concentrations']
            arrays[name+'_budgets'] = r['budgets']; records[name] = r['metadata']
        comparisons = [(a, b) for a, b in (('Radau_original','BDF_original'),
            ('Radau_tighter','BDF_tighter'),('Radau_original','Radau_tighter'),('BDF_original','BDF_tighter'))]
        error = max(logerr(arrays[a], arrays[b]) for a, b in comparisons)
        file = folder/f'{key}.npz'; np.savez_compressed(file, **arrays)
        result = dict(key=key, stage=stage, branch=branch, clock=clock, recipient=recipient,
            state=state, pulse=pulse, target=target, donor=donor, passed=error<c['limits']['solver_log'],
            solver_tolerance_log=error, results=records, file=str(file), sha256=sha(file),
            snapshot_sha256=sha(root/'snapshots'/f'{stage}_{branch}_{clock}.json'), seconds=time.monotonic()-begin)
        write(folder/f'{key}.json', result)
        assert result['passed'], result
        return result
    except Exception:
        write(folder/f'{key}_failure.json', dict(error=traceback.format_exc(), updated_utc=now())); raise


def evaluate_frozen(root, p, stage, records):
    c = p['config']['frozen']; folder = root/stage; data = {}; lookup = {}
    assert len(records)==72, 'Incomplete registered case set'
    for r in records:
        assert r['passed'] and sha(r['file']) == r['sha256']
        key = (r['branch'], r['clock'], r['recipient'], r['state'], r['pulse'])
        with np.load(r['file']) as z: data[key] = {n:z[n] for n in z.files}
        lookup[key] = r
    assert len(lookup)==72, 'Duplicate registered cases'
    time_grid = next(iter(data.values()))['times']; response_rows = []; effects = []
    numerical_max = max(r['solver_tolerance_log'] for r in records); clock_max = 0.
    categorical_equal = True
    for branch in ('control', 'combined'):
        snapshots = {clock:read(root/'snapshots'/f'{stage}_{branch}_{clock}.json') for clock in ('fine','refined')}
        orders = {clock:sorted(range(len(s['ids'])), key=lambda i:tuple(s['ancestry'][i])) for clock,s in snapshots.items()}
        assert [snapshots['fine']['ancestry'][i] for i in orders['fine']] == [snapshots['refined']['ancestry'][i] for i in orders['refined']]
        for recipient in ('N_high', 'G_high'):
            for pulse in (-1, 0, 1):
                for clock in ('fine', 'refined'):
                    a, b = data[branch,clock,recipient,'native',pulse], data[branch,clock,recipient,'sham',pulse]
                    for name in a: assert np.array_equal(a[name],b[name]), ('sham',branch,clock,recipient,pulse,name)
                for state in ('native','sham','crossed'):
                    for name in VARIANTS:
                        x=data[branch,'fine',recipient,state,pulse][name][...,orders['fine']]
                        y=data[branch,'refined',recipient,state,pulse][name][...,orders['refined']]
                        clock_max=max(clock_max,logerr(x,y))
                    reference=lookup[branch,'refined',recipient,state,pulse]['results']['Radau_tighter']['profiles']
                    for clock in ('fine','refined'):
                        for result in lookup[branch,clock,recipient,state,pulse]['results'].values():
                            for threshold, labels in result['profiles'].items():
                                categorical_equal &= [labels[i] for i in orders[clock]] == [reference[threshold][i] for i in orders['refined']]
                if pulse == 0: continue
                state_effects = {}; uncertainty = 0.
                for clock in ('fine','refined'):
                    target = lookup[branch,clock,recipient,'native',pulse]['target']; scores = {}
                    for state in ('native','crossed'):
                        score = {}
                        for name in VARIANTS:
                            r = assay.response(data[branch,clock,recipient,state,pulse][name],
                                data[branch,clock,recipient,state,0][name],target,time_grid,c['early_window'])
                            score[name] = r['score']
                            response_rows.append(dict(branch=branch,clock=clock,recipient=recipient,state=state,
                                                      pulse=pulse,variant=name,**r))
                        scores[state] = score
                    differences = {name:scores['crossed'][name]-scores['native'][name] for name in VARIANTS}
                    state_effects[clock] = differences['Radau_tighter']
                    uncertainty = max(uncertainty, max(abs(v-differences['Radau_tighter']) for v in differences.values()))
                effects.append(dict(branch=branch,recipient=recipient,pulse=pulse,
                    **assay.resolved_effect(state_effects['fine'],state_effects['refined'],uncertainty,c)))
    out=dict(stage=stage,complete=True,passed=clock_max<c['limits']['source_clock_log'],cases=len(records),
        adaptive_integrations=len(records)*4,solver_tolerance_log=numerical_max,source_clock_log=clock_max,
        categorical_agreement=bool(categorical_equal),native_shams_exact=True,selected=p['selected'],
        independent_histories=[1101],new_histories=0,effects=effects,responses=response_rows,
        records=records,updated_utc=now())
    write(folder/'assessment.json',out);write(REPO/'docs'/f'daughter_response_{stage}_assessment.json',out)
    lines=[f'# {stage.capitalize()} frozen response screen','',
        f"Completed {len(records)}/72 cases; numerical checks {'pass' if out['passed'] else 'fail'}.",
        f"Maximum solver/tolerance log discrepancy: {numerical_max:.6g}; source-clock: {clock_max:.6g}.",
        f"Native-copy shams exact. Categorical agreement: {categorical_equal}.",
        'One reused history; donor states and recipient contexts are nested observations.','',
        '| Mechanics | Recipient family class | Pulse | Crossed minus native response | Resolution bound | Resolved |',
        '| --- | --- | ---: | ---: | ---: | --- |']
    for e in effects:lines.append(f"| {e['branch']} | {e['recipient']} | {e['pulse']} | {e['refined']:.6g} | {e['resolution_bound']:.6g} | {e['resolved']} |")
    lines+=['','Daughter-only results await the matched no-division comparison; a resolved response difference is not autonomous identity.',
            '[Registered design](daughter_response.md).','']
    (REPO/'docs'/f'daughter_response_{stage}_assessment.md').write_text('\n'.join(lines))
    assert out['passed'], ('source-clock response sensitivity',clock_max)
    return out


def frozen_stage(root,p,stage):
    (root/stage).mkdir(); tasks=[(str(root),stage,b,c,r,s,pulse) for b in ('control','combined')
        for c in ('fine','refined') for r in ('N_high','G_high')
        for s in ('native','sham','crossed') for pulse in (-1,0,1)]
    records=[];begin=time.monotonic()
    with ProcessPoolExecutor(max_workers=p['config']['workers'],mp_context=get_context('spawn')) as pool:
        futures=[pool.submit(frozen_task,t) for t in tasks]
        for future in as_completed(futures):
            records.append(future.result())
            write(root/'status.json',dict(state='frozen_response',stage=stage,completed=len(records),total=len(tasks),
                seconds=time.monotonic()-begin,updated_utc=now()))
            print(stage,'frozen',len(records),'/',len(tasks),flush=True)
    return evaluate_frozen(root,p,stage,records)


def make_no_division(p,job,original_spatial=False):
    sim=CheckpointRegulatoryGpu.from_inheritance(p['original']['sources'][job['clock']]['initial.npz'])
    sim.attach_regulation(BASE.initial(p,[1]),p['chemistry']);sim.attach_feedback(job['feedback'],original_spatial=original_spatial)
    assay.suppress_divisions(sim)
    return sim


def preflight_job(p,job,folder):
    a=make_no_division(p,job);b=make_no_division(p,job,True);maxima={}
    for step in range(9):
        if step:a.step();b.step()
        a.audit();b.audit()
        for k,v in BASE.prefix_error(a,b).items():maxima[k]=max(maxima.get(k,0.),v)
    del b;gc.collect();torch.cuda.empty_cache()
    path=folder/'restart.npz';a.checkpoint(path);b=CheckpointRegulatoryGpu.restore(path);CHECK.exact(a,b)
    for _ in range(16):a.step();b.step();a.audit();b.audit();CHECK.exact(a,b)
    assert len(a.ids)==16 and not a.host.divisions and np.isinf(a.host.due).all()
    del a,b;gc.collect();torch.cuda.empty_cache()
    return dict(passed=True,original_force_errors=maxima,exact_restart_steps=16)


def live(root,p,job):
    folder=root/job['key'];folder.mkdir();sim=make_no_division(p,job);begin=time.monotonic()
    c=p['config'];steps=round(c['duration']/sim.config.dt);every=round(c['interval']/sim.config.dt)
    initial_ids=sim.ids.copy();offset=len(sim.event_audits);history=[];substep=0.;last=0.
    sim.checkpoint(folder/'initial.npz')
    try:
        for step in range(steps+1):
            if step:sim.step()
            sim.audit();assert sim.dilution_amount_error<=p['physical_limits']['dilution_amount_error_max']
            assert np.array_equal(sim.ids,initial_ids) and not sim.host.divisions
            assert np.isinf(sim.host.due).all() and len(sim.event_audits)==offset and not sim.regulatory.events
            if step%every==0:
                row=BASE.observe(sim,p,job);row['ancestry']=[list(x) for x in row['ancestry']];history.append(row)
                substep=max(substep,logerr(row['paths']['1']['concentrations'],row['paths']['2']['concentrations']))
            seconds=time.monotonic()-begin
            if seconds-last>=30 or step==steps:
                status=dict(state='no_division_gpu',job=job['key'],elapsed=step*sim.config.dt,duration=c['duration'],
                            seconds=seconds,cells=len(sim.ids),updated_utc=now())
                write(root/'status.json',status);write(folder/'progress.json',status);write(folder/'history.json',history)
                print(job['key'],round(step*sim.config.dt,5),'/',c['duration'],flush=True);last=seconds
        BASE.save_native(folder,sim,c['origin']);write(folder/'events.json',[]);write(folder/'mechanical-events.json',[])
        sim.checkpoint(folder/'endpoint.npz')
        budget=sim.regulatory.max_budget_error
        # The sixteen diagnostic steps do not enter saved scientific histories.
        restored=CheckpointRegulatoryGpu.restore(folder/'endpoint.npz');CHECK.exact(sim,restored)
        for _ in range(16):sim.step();restored.step();sim.audit();restored.audit();CHECK.exact(sim,restored)
        del restored
        snapshot=assay.export_checkpoint(folder/'endpoint.npz',0,p['original']['mother_ids'])
        write(root/'snapshots'/f"mothers_{job['branch']}_{job['clock']}.json",snapshot)
        checks=dict(full_half=substep<p['chemistry_limits']['chemical_log'],budget=budget<p['chemistry_limits']['online_budget'],
                    no_division=True,exact_endpoint_restart=True)
        out=dict(job=job,passed=all(checks.values()),checks=checks,substep_log=substep,budget_error=budget,
                 seconds=time.monotonic()-begin,files={n:sha(folder/n) for n in ('history.json','events.json',
                 'mechanical-events.json','native-geometry.npz','initial.npz','endpoint.npz')})
        write(folder/'result.json',out);assert out['passed'],out;return out
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),updated_utc=now()))
        write(folder/'history.json',history);raise
    finally:
        del sim;gc.collect();torch.cuda.empty_cache()


def paired_controls(root,p,jobs):
    a,b=jobs;ha=read(root/a['key']/'history.json');hb=read(root/b['key']/'history.json')
    convert=lambda h:[dict(r,chemistry=r['paths']['2']['concentrations'][0]) for r in h]
    errors,missing=BASE.compare_histories(convert(ha),convert(hb),p['original']['mother_ids'])
    errors['event_time_max']=0.
    with np.load(root/a['key']/'endpoint.npz') as x,np.load(root/b['key']/'endpoint.npz') as y:
        assert np.array_equal(x['ids'],y['ids'])
        xp,xc,yp,yc=x['phi'],x['phase_carry'],y['phi'],y['phase_carry']
        errors['effective_phase_max']=max(float(abs(xp[i].astype(float)+xc[i]-yp[i].astype(float)-yc[i]).max()) for i in range(len(xp)))
    errors['axis_ratio']=max(abs(x['axis_ratio']/y['axis_ratio']-1) for x,y in zip(ha,hb))
    errors['moran']=max(abs(x['organization'][0]['moran']-y['organization'][0]['moran']) for x,y in zip(ha,hb))
    checks={k:errors[k]<=v for k,v in p['pair_limits'].items()}
    checks.update(axis_ratio=errors['axis_ratio']<.01,moran=errors['moran']<.005,complete=len(ha)==len(hb)==161,no_missing=not missing)
    result=dict(passed=all(checks.values()),checks=checks,errors=errors)
    write(root/'pairs'/f"{a['group']}.json",result);assert result['passed'],result
    reference=AUDIT.review_group(root,p,jobs);assert reference['passed'],reference
    return dict(passed=True,pair=result,reference=reference)


def final_report(root,p,daughters,mothers,controls,seconds):
    c=p['config']['frozen'];comparisons=[]
    def lookup(stage,branch,recipient,pulse,clock):
        return {r['variant']:r['score'] for r in stage['responses'] if r['branch']==branch and
                r['recipient']==recipient and r['pulse']==pulse and r['clock']==clock and r['state']=='native'}
    for branch in ('control','combined'):
        for recipient in ('N_high','G_high'):
            for pulse in (-1,1):
                values={};err=0.
                for clock in ('fine','refined'):
                    d=lookup(daughters,branch,recipient,pulse,clock);m=lookup(mothers,branch,recipient,pulse,clock)
                    diff={k:d[k]-m[k] for k in VARIANTS};values[clock]=diff['Radau_tighter']
                    err=max(err,max(abs(v-diff['Radau_tighter']) for v in diff.values()))
                comparisons.append(dict(branch=branch,recipient=recipient,pulse=pulse,
                    **assay.resolved_effect(values['fine'],values['refined'],err,c)))
    out=dict(passed=True,complete=True,independent_histories=[1101],new_histories=0,selected=p['selected'],
             daughters=str(root/'daughters/assessment.json'),mothers=str(root/'mothers/assessment.json'),
             no_division_controls=controls,native_daughter_minus_mother=comparisons,
             seconds=seconds,protocol_sha256=sha(root/'protocol.json'),updated_utc=now())
    write(root/'assessment.json',out);write(REPO/'docs/daughter_response_assessment.json',out)
    lines=['# Daughter-response experiment','',
        'The daughter screen and matched no-division control screen are complete and pass their registered numerical gates.',
        'One reused history (1101); cells, branches, source clocks and interventions are nested observations.','',
        '[Daughter response effects](daughter_response_daughters_assessment.md) · [Mother control effects](daughter_response_mothers_assessment.md)',
        '', 'Native daughter-minus-mother responses compare different developmental environments; they are not an isolated effect of division.',
        'These finite-window differences do not establish autonomous memory or biological cell identity.',
        '', '[Full results](daughter_response_assessment.json) · [Protocol](daughter_response.md)', '']
    (REPO/'docs/daughter_response_assessment.md').write_text('\n'.join(lines))
    return out


def pipeline(root,p):
    lock=(root/'run.lock').open('w');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    assert read(root/'status.json')['state']=='prepared','Do not overwrite a previous run'
    BASE.verify(p);torch.set_num_threads(1);begin=time.monotonic()
    try:
        daughters=frozen_stage(root,p,'daughters');controls=[]
        for branch in ('control','combined'):
            jobs=[j for j in p['jobs'] if j['branch']==branch]
            for job in jobs:
                write(root/'status.json',dict(state='gpu_preflight',job=job['key'],updated_utc=now()))
                with tempfile.TemporaryDirectory(prefix='daughter-preflight-') as tmp:
                    probe=preflight_job(p,job,Path(tmp))
                write(root/f"{job['key']}_preflight.json",probe)
                live(root,p,job)
            controls.append(paired_controls(root,p,jobs))
        mothers=frozen_stage(root,p,'mothers')
        BASE.verify(p)
        final_report(root,p,daughters,mothers,controls,time.monotonic()-begin)
        write(root/'status.json',dict(state='complete',passed=True,seconds=time.monotonic()-begin,updated_utc=now()))
    except Exception:
        write(root/'failure.json',dict(error=traceback.format_exc(),updated_utc=now()))
        write(root/'status.json',dict(state='failed',updated_utc=now()));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['prepare','run','smoke']);args=parser.parse_args()
    if args.stage=='prepare':prepare()
    elif args.stage=='smoke':
        torch.set_num_threads(1);p=skeleton()
        with tempfile.TemporaryDirectory(prefix='daughter-smoke-') as tmp:
            print(json.dumps(preflight_job(p,p['jobs'][-1],Path(tmp))))
    else:
        root=Path(read(CONFIG)['root']);pipeline(root,read(root/'protocol.json'))
