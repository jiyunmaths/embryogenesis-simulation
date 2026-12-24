"""Sparse staggered cleavage during profile formation, with exact source replay."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from copy import deepcopy
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
OLD=HERE.with_name('2026-11-03-post-pattern-division')
spec=importlib.util.spec_from_file_location('accepted_post_pattern',OLD/'run.py')
C=importlib.util.module_from_spec(spec);spec.loader.exec_module(C)
R=C.R
EXPERIMENT=json.loads((HERE/'experiment.json').read_text())
HISTORY=EXPERIMENT['history']
SOURCE=Path(EXPERIMENT['source'])
ROOT=Path(EXPERIMENT['root'])
BASE=ROOT/'no_division'
BRANCHES=('no_division','division')
from embryo.post_pattern_assays import comparable_signature,retention,no_division_comparison
from embryo.formation_division_assays import select_mothers,formation_overlap,pair_overlap
ORIGIN=EXPERIMENT['origin']
END=EXPERIMENT['end']
DURATION=END-ORIGIN
DUE=tuple(EXPERIMENT['due'])


def write(file,value):
    from embryo.post_pattern_assays import np
    def convert(x):
        if isinstance(x,np.generic):return convert(x.item())
        if isinstance(x,dict):return {k:convert(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)):return [convert(v) for v in x]
        return x
    file=Path(file);tmp=file.with_suffix(file.suffix+'.tmp')
    tmp.write_text(json.dumps(convert(value),indent=2,allow_nan=False)+'\n');tmp.replace(file)


def initial_state(signature):return comparable_signature(signature)


def signature(sim):
    import numpy as np
    from embryo.regulatory_checkpoint import ARRAYS,PATH_ARRAYS
    arrays={k:getattr(sim,k).cpu().numpy() for k in
            ('phi','phase_carry','target','activator','inhibitor','polarity','chemical_correction','rounding','quality')}
    arrays.update({k:getattr(sim.host,k) for k in ('ids','parents','due','fate')})
    arrays.update({k:getattr(sim.regulatory,k).cpu().numpy() for k in ARRAYS})
    for name in PATH_ARRAYS:
        for parts,value in getattr(sim.regulatory,name).items():arrays[f'{name}_{parts}']=value.cpu().numpy()
    post=dict(sim.post_spec);post.pop('source');post.pop('source_sha256')
    out=dict(time=sim.time,arrays={k:dict(shape=list(v.shape),dtype=str(v.dtype),sha256=hashlib.sha256(v.tobytes()).hexdigest()) for k,v in arrays.items()},
        addresses=sim.addresses,fresh_spec=sim.fresh_spec,feedback_spec=sim.feedback_spec,post_spec=post,
        random_states={k:getattr(sim.host,k).bit_generator.state for k in ('rng','fate_rng','signal_rng')})
    return json.loads(json.dumps(out))


def inventory():
    old=R.read(SOURCE/'protocol.json');jobs=[]
    for branch in BRANCHES:
        for source in old['jobs']:
            j=deepcopy(source);j.update(branch=branch,key=f'h1202_{branch}_{source["clock"]}',
                source=str(SOURCE/source['key']),event_count=31+(2 if branch=='division' else 0),
                final_cells=34 if branch=='division' else 32,observation_count=161)
            j['mechanical_config']['max_cells']=34;jobs.append(j)
    refs=C.C.C.reference_jobs(jobs)
    for ref in refs:
        job=next(j for j in jobs if j['key']==ref['source'])
        ref.update(event_count=job['event_count'],observation_count=161)
    return jobs,refs


def source_inputs():
    accepted=R.read(SOURCE.parent/'assessment.json');assert accepted['complete'] and accepted['aggregate_accepted']
    report=SOURCE/'review.json';assert R.sha(report)==accepted['branches']['material']['sha256']
    audit=R.read(report);assert audit['aggregate_accepted']
    # Aggregate source acceptance does not qualify individual-cell claims.
    histories={clock:R.read(SOURCE/f'h1202_material_{clock}/history.json') for clock in ('fine','refined')}
    assert all(R.read(SOURCE/f'h1202_material_{clock}/result.json')['formation']['0.2/0.8']['first_sustained_onset']
        ==EXPERIMENT['baseline_primary_onset'] for clock in histories)
    import numpy as np
    np.testing.assert_allclose(np.array(DUE)-EXPERIMENT['baseline_primary_onset'],
        EXPERIMENT['due_offsets'],rtol=0,atol=1e-14)
    selected=select_mothers(histories)
    files=[SOURCE.parent/'assessment.json',SOURCE/'protocol.json',report]
    for clock in histories:
        folder=SOURCE/f'h1202_material_{clock}'
        for name in ('active-generation-4.npz','final.npz','history.json','events.json','mechanical-events.json','native-geometry.npz','endpoint-occupied.npz','result.json'):
            f=folder/name;assert R.sha(f)==audit['pinned_sha256'][str(f)];files.append(f)
    return selected,files


def prepare():
    if ROOT.exists():raise FileExistsError('Preserve earlier attempts: '+str(ROOT))
    selected,inputs=source_inputs();preflight=R.read(HERE/'preflight.json');assert preflight['passed']
    assert selected==preflight['selection'];R.verify(dict(pinned_sha256=preflight['source_hashes']))
    jobs,refs=inventory();config=deepcopy(R.read(SOURCE/'protocol.json')['config'])
    config.update(root=str(ROOT),origin=ORIGIN,duration=DURATION,end=END,interval=.15,checkpoint_interval=1.5,workers=2,
        branches={b:dict(cg=.25,ca=.35,chi=0.) for b in BRANCHES},selection=selected,
        due=dict(zip([x['address'] for x in selected],DUE)),cleavage_deadline=EXPERIMENT['cleavage_deadline'],
        baseline_primary_onset=EXPERIMENT['baseline_primary_onset'],due_offsets=EXPERIMENT['due_offsets'],
        source_cell_specific_claims_qualified=R.read(SOURCE/'review.json')['cell_specific_claims_qualified'])
    files=inputs+list(HERE.glob('*.py'))+[HERE/'preflight.json',HERE/'tests.log',
        HERE/'experiment.json',REPO/'docs/formation_division_history1202.md',REPO/'tests/test_formation_division_replication.py',
        REPO/'embryo/formation_schedule_gpu.py',REPO/'embryo/formation_division_assays.py',
        REPO/'embryo/post_pattern_gpu.py',REPO/'embryo/formation_division_gpu.py']
    pins=dict(preflight['source_hashes']);pins.update({str(f):R.sha(f) for f in files})
    p=dict(created_utc=R.now(),config=config,jobs=jobs,references=refs,independent_histories=[HISTORY],new_histories=0,
        source_branch='material',baseline=str(BASE),scope='Two unresolved nonsister mothers; sparse cleavage during formation',
        source_preparations=2,source_preparation_required=True,fail_closed=True,next_history_queued=False,
        force_equations_changed=False,pinned_sha256=pins)
    R.verify(p);ROOT.mkdir();(ROOT/'sources').mkdir();(ROOT/'validation').mkdir()
    for f in files:
        if f.parent==HERE or f in (REPO/'docs/formation_division_history1202.md',HERE/'experiment.json'):(ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    write(ROOT/'protocol.json',p)
    for branch in BRANCHES:
        root=ROOT/branch;root.mkdir();(root/'pairs').mkdir();(root/'references').mkdir()
        write(root/'protocol.json',dict(p,jobs=[j for j in jobs if j['branch']==branch]))
        write(root/'references/protocol.json',dict(chemistry=config['chemistry'],limits=config['limits'],jobs=[j for j in refs if j['branch']==branch]))
    write(ROOT/'status.json',dict(state='prepared',completed_source_preparations=0,total_source_preparations=2,
        completed_paths=0,total_paths=4,completed_references=0,total_references=16,
        protocol_sha256=R.sha(ROOT/'protocol.json'),updated_utc=R.now()))
    print(dict(prepared=str(ROOT),source_preparations=2,paths=4,references=16,selection=selected,pins=len(pins)),flush=True)


def source_worker(clock):
    import gc,numpy as np,torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import observe,event_gate,save_native
    torch.set_num_threads(1);p=R.read(ROOT/'protocol.json');R.verify(p);c=p['config']
    assert os.environ['CUDA_VISIBLE_DEVICES']==c['gpu_uuid']
    src=SOURCE/f'h1202_material_{clock}';folder=ROOT/'sources'/clock;folder.mkdir()
    sim=FreshRegulatoryGpu.restore(src/'active-generation-4.npz');origin=sim.time
    original=R.read(src/'history.json');history=[r for r in original if r['time']<=sim.time+1e-12]
    maximum=R.read(src/'result.json')['max_volume_error'];minimum=R.read(src/'result.json')['min_radius']
    count=len(sim.event_audits);every=round(c['interval']/sim.config.dt)
    begin=time.monotonic();last=0.;steps=round((ORIGIN-origin)/sim.config.dt)
    try:
        for k in range(steps+1):
            if k:sim.step()
            q=sim.audit();maximum=max(maximum,q['max_volume_error']);minimum=min(minimum,q['min_radius'])
            if q['dilution_amount_error']>2e-14:raise FloatingPointError('Source dilution budget failed')
            while count<len(sim.event_audits):event_gate(sim.event_audits[count]);count+=1
            if sim.step_number%every==0:
                row=observe(sim,c['chemistry']);expected=next(r for r in original if r['time']==row['time'])
                assert row==expected,'Original observation replay differs at '+str(sim.time)
                if row['time']>history[-1]['time']:history.append(row)
            elapsed=time.monotonic()-begin
            if elapsed-last>=30 or k==steps:
                progress=dict(state='source_reconstruction',clock=clock,time=sim.time,origin=origin,end=ORIGIN,
                    cells=len(sim.ids),seconds=elapsed,step=k,total_steps=steps,updated_utc=R.now())
                write(folder/'progress.json',progress);print('source',clock,round(sim.time,6),len(sim.ids),flush=True);last=elapsed
        assert abs(sim.time-ORIGIN)<1e-12 and len(sim.ids)==32 and count==31 and not sim.host.divisions
        assert len(history)==109
        # Compare all retained and reconstructed native geometry, without
        # interpolating or reducing the equality requirement.
        with np.load(src/'native-geometry.npz') as native:
            for i,epoch in enumerate(sim.native_epochs):
                length=len(epoch)
                np.testing.assert_array_equal(np.array([x[0] for x in epoch]),native[f'times_{i}'][:length])
                np.testing.assert_array_equal(epoch[0][1],native[f'ids_{i}'])
                np.testing.assert_array_equal(np.array([x[2] for x in epoch]),native[f'volumes_{i}'][:length])
                np.testing.assert_array_equal(np.array([x[3] for x in epoch]),native[f'graphs_{i}'][:length])
        def normalized(x):return json.loads(json.dumps(x))
        assert normalized(sim.event_audits)==R.read(src/'mechanical-events.json')
        assert normalized(sim.regulatory.events)==R.read(src/'events.json')
        sim.checkpoint(folder/'final.npz');save_native(folder,sim);write(folder/'history.json',history)
        write(folder/'result.json',dict(passed=True,clock=clock,time=sim.time,observation_replay_exact=True,native_replay_exact=True,
            events_exact=True,max_volume_error=maximum,min_radius=minimum,
            substep_log=R.read(src/'result.json')['substep_log'],seconds=time.monotonic()-begin,
            files={name:R.sha(folder/name) for name in ('final.npz','native-geometry.npz','history.json')}))
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),time=sim.time,updated_utc=R.now()))
        sim.checkpoint(folder/'failure.npz');raise
    finally:del sim;gc.collect();torch.cuda.empty_cache()


def validate_sources():
    import gc,numpy as np,torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.formation_schedule_gpu import ScheduledFormationGpu as FormationDivisionGpu
    from embryo.fresh_regulatory_assays import exact_state
    torch.set_num_threads(1);p=R.read(ROOT/'protocol.json');R.verify(p);selected=[r['address'] for r in p['config']['selection']]
    signatures={};probes=[];pins={}
    for clock in ('fine','refined'):
        folder=ROOT/'sources'/clock;r=R.read(folder/'result.json');assert r['passed']
        for name,digest in r['files'].items():assert R.sha(folder/name)==digest;pins[str(folder/name)]=digest
        pins[str(folder/'result.json')]=R.sha(folder/'result.json')
        source=folder/'final.npz';a=FreshRegulatoryGpu.restore(source);a.host.due[:]=np.inf
        b=FormationDivisionGpu.from_fresh(source,'no_division',selected,origin=ORIGIN,due=DUE)
        exact_state(a,b,full_native=True)
        for _ in range(8):a.step();b.step();exact_state(a,b)
        del a,b;gc.collect();torch.cuda.empty_cache()
        for branch in BRANCHES:
            sim=FormationDivisionGpu.from_fresh(source,branch,selected,origin=ORIGIN,due=DUE);key=f'h1202_{branch}_{clock}';signatures[key]=signature(sim)
            if branch=='division':assert initial_state(signatures[key])==initial_state(signatures[f'h1202_no_division_{clock}'])
            else:probes.append(probe(sim,ROOT/'validation'/(clock+'.npz'),p['config']['limits']))
            del sim;gc.collect();torch.cuda.empty_cache()
    write(ROOT/'source-validation.json',dict(passed=True,signatures=signatures,probes=probes,pinned_sha256=pins,
        original_continuation_exact=True,checked_utc=R.now()))

def probe(sim,path,limits):
    import gc,copy,torch
    from embryo.formation_schedule_gpu import ScheduledFormationGpu as FormationDivisionGpu
    from embryo.fresh_regulatory_assays import exact_state,prefix_errors
    start=time.monotonic();sim.checkpoint(path);a=copy.deepcopy(sim);b=FormationDivisionGpu.restore(path)
    exact_state(a,b,full_native=True);assert a.post_spec==b.post_spec
    for _ in range(8):a.step();b.step();exact_state(a,b)
    del a,b;gc.collect();torch.cuda.empty_cache()
    a=FormationDivisionGpu.restore(path);b=FormationDivisionGpu.restore(path);b.original_spatial=True
    errors=dict.fromkeys(('phase','effective_phase','polarity','regulation'),0.)
    for k in range(9):
        if k:a.step();b.step()
        for name,value in prefix_errors(a,b).items():errors[name]=max(errors[name],value)
    del a,b;gc.collect();torch.cuda.empty_cache()
    out=dict(time=sim.time,cells=len(sim.ids),active=len(sim.host.divisions),restart_exact=True,
        original_force_errors=errors,passed=max(errors.values())<limits['prefix'],
        checkpoint=str(path),checkpoint_sha256=R.sha(path),seconds=time.monotonic()-start)
    write(path.with_suffix('.json'),out)
    if not out['passed']:raise FloatingPointError('Actual-state prefix failed: '+str(out))
    return out


def gpu_worker(branch,key):
    import gc,numpy as np,torch
    from embryo.formation_schedule_gpu import ScheduledFormationGpu as FormationDivisionGpu
    from embryo.fresh_regulatory_assays import observe,event_gate,save_native,formation,inheritance
    torch.set_num_threads(1);p=R.read(ROOT/branch/'protocol.json');R.verify(p);c=p['config'];limits=c['limits']
    assert os.environ['CUDA_VISIBLE_DEVICES']==c['gpu_uuid']
    job=next(j for j in p['jobs'] if j['key']==key);src=Path(job['source']);folder=ROOT/branch/key;folder.mkdir()
    selected=[s['address'] for s in c['selection']];sim=FormationDivisionGpu.from_fresh(ROOT/'sources'/job['clock']/'final.npz',branch,selected,origin=ORIGIN,due=DUE)
    start=time.monotonic();last=0.;probes=[];names=set();visited={32};history=R.read(ROOT/'sources'/job['clock']/'history.json');history.pop()
    old=R.read(ROOT/'sources'/job['clock']/'result.json');maximum=old['max_volume_error'];minimum=old['min_radius'];substep=old['substep_log'];count=31
    every=round(c['interval']/sim.config.dt);steps=round(c['duration']/sim.config.dt);checkpoint_every=round(c['checkpoint_interval']/sim.config.dt)
    def add_probe(name):
        probes.append(probe(sim,folder/(name+'.npz'),limits));names.add(name)
    try:
        sig=signature(sim);write(folder/'initial-signature.json',sig)
        expected=R.read(ROOT/'source-validation.json')['signatures'][key];assert sig==expected
        if branch=='division':assert initial_state(sig)==initial_state(R.read(BASE/f'h1202_no_division_{job["clock"]}/initial-signature.json'))
        add_probe('initial')
        for k in range(steps+1):
            if k:sim.step()
            quality=sim.audit();maximum=max(maximum,quality['max_volume_error']);minimum=min(minimum,quality['min_radius'])
            if quality['dilution_amount_error']>2e-14 or abs(float(sim.target.sum())/sim.host.initial_volume-1)>2e-14:
                raise FloatingPointError('Retained mechanics/legacy amount budget failed')
            while count<len(sim.event_audits):
                event_gate(sim.event_audits[count])
                e=sim.regulatory.events[count]
                for side in ('before','after'):
                    substep=max(substep,R.logerr(np.array(e['paths']['1'][side]),np.array(e['paths']['2'][side])))
                if substep>=limits['chemistry_substep_log']:raise FloatingPointError('Birth substep comparison failed')
                count+=1
            visited.add(len(sim.ids))
            if branch=='division':
                if sim.host.divisions and sim.time>=DUE[0]+.3-1e-12 and 'active-first' not in names:add_probe('active-first')
                if sim.host.divisions and sim.time>=DUE[1]+.3-1e-12 and 'active-second' not in names:add_probe('active-second')
                if len(sim.ids)>32 and 'count'+str(len(sim.ids)) not in names:add_probe('count'+str(len(sim.ids)))
                if sim.time>=c['cleavage_deadline'] and count!=33:raise FloatingPointError('Registered cleavage deadline missed; preserve without extension')
            if k%every==0:
                row=observe(sim,c['chemistry']);history.append(row)
                substep=max(substep,R.logerr(np.array(row['paths']['1']['concentrations']),np.array(row['paths']['2']['concentrations'])))
                if substep>=limits['chemistry_substep_log']:raise FloatingPointError('Chemical substep comparison failed')
            if k and k%checkpoint_every==0 and k!=steps:sim.checkpoint(folder/'latest.npz')
            elapsed=time.monotonic()-start
            if elapsed-last>=30 or k==steps:
                progress=dict(state='gpu_running',job=key,clock=job['clock'],time=sim.time,origin=ORIGIN,end=END,
                    cells=len(sim.ids),completed_new_divisions=count-31,active_divisions=len(sim.host.divisions),
                    seconds=elapsed,step=k,total_steps=steps,updated_utc=R.now())
                write(folder/'progress.json',progress);write(ROOT/branch/'status.json',progress)
                write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
                print(key,'time',round(sim.time,6),'cells',len(sim.ids),flush=True);last=elapsed
        assert count==job['event_count'] and len(sim.ids)==job['final_cells'] and not sim.host.divisions
        add_probe('final');required={'initial','final'}|({'active-first','active-second','count34'} if branch=='division' else set())
        if 33 in visited:required.add('count33')
        assert names==required
        save_native(folder,sim);np.savez_compressed(folder/'endpoint-occupied.npz',occupied=sim.occupied.cpu().numpy())
        write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
        write(folder/'lineage.json',sim.host.lineage)
        checks=dict(substep=substep<limits['chemistry_substep_log'],budget=sim.regulatory.max_budget_error<1e-10,
            event=sim.regulatory.max_event_error<limits['event_budget'],birth=sim.regulatory.max_birth_log<limits['birth_log'],
            volume=sim.regulatory.max_volume_adjustment<limits['event_volume_adjustment'])
        files=['history.json','events.json','mechanical-events.json','lineage.json','native-geometry.npz','initial.npz','final.npz','endpoint-occupied.npz','initial-signature.json']
        result=dict(job=job,passed=all(checks.values()),checks=checks,substep_log=substep,max_volume_error=maximum,min_radius=minimum,
            probes=probes,required_probes=sorted(required),visited_counts=sorted(visited),formation=formation(history,sim.event_audits),
            inheritance=inheritance(history,sim.regulatory.events,c['chemistry']),late_retention=retention(history,sim.regulatory.events,c['chemistry'],c['selection'],origin=ORIGIN),
            formation_overlap=formation_overlap(history,sim.event_audits),
            seconds=time.monotonic()-start,files={name:R.sha(folder/name) for name in files})
        write(folder/'result.json',result)
        if not result['passed']:raise FloatingPointError('Completed online gates failed')
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),time=sim.time,updated_utc=R.now()))
        write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
        sim.checkpoint(folder/'failure.npz');save_native(folder,sim);raise
    finally:del sim;gc.collect();torch.cuda.empty_cache()


def original_control_comparison():
    import gc,numpy as np,torch
    from embryo.formation_schedule_gpu import ScheduledFormationGpu as FormationDivisionGpu
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import exact_state
    checks={}
    for clock in ('fine','refined'):
        src=SOURCE/f'h1202_material_{clock}';folder=BASE/f'h1202_no_division_{clock}'
        original=R.read(src/'history.json');current=R.read(folder/'history.json')
        assert len(original)==len(current)==161
        for a,b in zip(original,current):
            a,b=dict(a),dict(b);a.pop('due');b.pop('due');assert a==b
        a=FreshRegulatoryGpu.restore(src/'final.npz');b=FormationDivisionGpu.restore(folder/'final.npz')
        a.host.due=b.host.due.copy();exact_state(a,b,full_native=True)
        with np.load(src/'endpoint-occupied.npz') as x,np.load(folder/'endpoint-occupied.npz') as y:
            np.testing.assert_array_equal(x['occupied'],y['occupied'])
        checks[clock]=dict(observations_exact=True,complete_state_exact=True,native_exact=True,
            endpoint_field_exact=True,normalized_fields=['due'],source_final_sha256=R.sha(src/'final.npz'),
            continuation_final_sha256=R.sha(folder/'final.npz'))
        del a,b;gc.collect();torch.cuda.empty_cache()
    write(BASE/'original-reproduction.json',dict(passed=True,clocks=checks,checked_utc=R.now()))


def run():
    with (ROOT/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);p=R.read(ROOT/'protocol.json');R.verify(p)
        assert R.read(ROOT/'status.json')['state']=='prepared'
        start=time.monotonic();prepared=[];done=[];refs=[];audited=[]
        def status(state,**extra):write(ROOT/'status.json',dict(state=state,
            completed_source_preparations=len(prepared),total_source_preparations=2,
            completed_paths=len(done),total_paths=4,completed_references=len(refs),total_references=16,
            reviewed_branches=list(audited),independent_histories=[HISTORY],new_histories=0,
            seconds=time.monotonic()-start,updated_utc=R.now(),**extra))
        def child(action,branch=None,key=None):
            cmd=[sys.executable,'-u',str(HERE/'run.py'),action]
            if branch:cmd+=['--branch',branch]
            if key:cmd+=['--key',key]
            env=dict(os.environ)
            if action not in ('gpu','source','validate-source','compare-original'):env['CUDA_VISIBLE_DEVICES']=''
            subprocess.run(cmd,cwd=REPO,env=env,check=True)
        try:
            for clock in ('fine','refined'):
                status('source_reconstruction',clock=clock,progress_file=str(ROOT/'sources'/clock/'progress.json'))
                child('source',key=clock);prepared.append(clock)
            status('actual_source_validation');child('validate-source')
            assert R.read(ROOT/'source-validation.json')['passed']
            for b in BRANCHES:
                for j in [x for x in p['jobs'] if x['branch']==b]:
                    status('gpu_running',branch=b,job=j['key'],progress_file=str(ROOT/b/j['key']/'progress.json'))
                    child('gpu',b,j['key']);done.append(j['key'])
                status('cpu_reference',branch=b)
                with ThreadPoolExecutor(2) as pool:
                    futures={pool.submit(child,'reference',b,j['key']):j for j in p['references'] if j['branch']==b}
                    for f in as_completed(futures):f.result();refs.append(futures[f]['key']);status('cpu_reference',branch=b)
                if b=='no_division':status('original_control_comparison');child('compare-original')
                status('saved_data_review',branch=b);child('review',b)
                assert R.read(ROOT/b/'review.json')['aggregate_accepted'];audited.append(b)
            reports={b:dict(file=str(ROOT/b/'review.json'),sha256=R.sha(ROOT/b/'review.json')) for b in BRANCHES}
            science=R.read(ROOT/'division/review.json')['formation_during_division']
            R.verify(p);R.verify(R.read(ROOT/'source-validation.json'))
            write(ROOT/'assessment.json',dict(complete=True,aggregate_accepted=True,independent_histories=[HISTORY],new_histories=0,
                branches=reports,completed_source_preparations=2,completed_gpu_paths=4,completed_cpu_references=16,
                source_validation_sha256=R.sha(ROOT/'source-validation.json'),
                original_reproduction_sha256=R.sha(BASE/'original-reproduction.json'),
                formation_during_division=science['pair_overlap'],protocol_sha256=R.sha(ROOT/'protocol.json'),
                biological_identity_established=False,completed_utc=R.now(),next_history_queued=False))
            status('complete_reviewed',passed=True,next_history_queued=False)
        except Exception:status('failed',passed=False,error=traceback.format_exc());raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run','gpu','reference','review','source','validate-source','compare-original'])
    parser.add_argument('--branch',choices=BRANCHES);parser.add_argument('--key');args=parser.parse_args()
    if args.action=='prepare':prepare()
    elif args.action=='run':run()
    elif args.action=='gpu':gpu_worker(args.branch,args.key)
    elif args.action=='source':source_worker(args.key)
    elif args.action=='validate-source':validate_sources()
    elif args.action=='compare-original':original_control_comparison()
    elif args.action=='reference':
        from worker import solve
        solve(args.branch,args.key)
    else:
        from review import review
        review(args.branch)
