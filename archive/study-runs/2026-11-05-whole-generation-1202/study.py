"""One independent-background wave with immutable matched control reuse."""
import argparse
from concurrent.futures import ThreadPoolExecutor,as_completed
from copy import deepcopy
import fcntl
import gc
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback
from run import (R,ROOT,BASE,HERE,REPO,ENTRY,DUE,ORIGIN,END,HISTORY,SOURCE,EXPERIMENT,
                 ADDRESSES,BRANCHES,inventory,signature,initial_state,write)

CAPACITY=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-formation-h1203-memory-recovery')
SOURCE_REVIEW=REPO/'archive/study-reviews/2026-11-04-formation-division-1202/review.json'
CAPACITY_REVIEW=REPO/'archive/study-reviews/2026-11-05-whole-generation-completion/review.json'


def source_inputs():
    parent=R.read(ENTRY.parent/'assessment.json');control=R.read(BASE/'review.json');review=R.read(SOURCE_REVIEW)
    assert parent['complete'] and parent['aggregate_accepted'] and parent['independent_histories']==[HISTORY]
    assert review['complete'] and review['aggregate_accepted'] and review['history']==HISTORY
    assert R.sha(SOURCE_REVIEW.with_suffix('.py'))==review['script_sha256']
    assert R.sha(ENTRY.parent/'assessment.json')==review['assessment_sha256']
    assert R.sha(BASE/'review.json')==parent['branches']['no_division']['sha256']
    assert control['aggregate_accepted'] and not control['cell_specific_claims_qualified']
    R.verify(control)
    source_validation=R.read(ENTRY.parent/'source-validation.json');assert source_validation['passed']
    assert R.sha(ENTRY.parent/'source-validation.json')==parent['source_validation_sha256']
    assert R.read(BASE/'original-reproduction.json')['passed']
    files=[ENTRY.parent/'assessment.json',ENTRY.parent/'source-validation.json',SOURCE_REVIEW,SOURCE_REVIEW.with_suffix('.py'),
           BASE/'review.json',BASE/'original-reproduction.json',SOURCE/'protocol.json',SOURCE/'review.json']
    for clock in ('fine','refined'):
        h=R.read(ENTRY/clock/'history.json');row=h[-1]
        assert row['time']==ORIGIN and sorted(row['addresses'])==ADDRESSES and not row['dividing_ids']
        assert all(all(v==0 for v in labels) for labels in row['profiles'].values())
        result=R.read(ENTRY/clock/'result.json');assert result['passed']
        for name in ('final.npz','native-geometry.npz','history.json'):
            f=ENTRY/clock/name;assert R.sha(f)==result['files'][name]==source_validation['pinned_sha256'][str(f)]
            files.append(f)
        files.extend([ENTRY/clock/'result.json',BASE/f'h{HISTORY}_no_division_{clock}/initial-signature.json'])
    capacity=R.read(CAPACITY/'assessment.json');qualification=R.read(CAPACITY/'qualification.json');capacity_review=R.read(CAPACITY_REVIEW)
    assert capacity['complete'] and capacity['aggregate_accepted'] and qualification['passed'] and not qualification['scientific_evidence']
    assert R.sha(CAPACITY/'qualification.json')==capacity['qualification_sha256']
    assert capacity_review['complete'] and capacity_review['aggregate_accepted']
    assert R.sha(CAPACITY/'assessment.json')==capacity_review['assessment_sha256']
    qprotocol=R.read(CAPACITY/'protocol.json')
    for name in ('proliferation_memory_gpu.py','proliferation_memory_validation.py','proliferation_gpu.py'):
        file=REPO/'embryo'/name;assert R.sha(file)==qprotocol['pinned_sha256'][str(file)];files.append(file)
    for name in ('active_checkpoint_probe','final_checkpoint_probe'):
        probe=qualification[name];assert probe['passed'] and probe['restart_exact'] and probe['serial_validation']
        assert max(probe['original_force_errors'].values())<1e-5
    assert qualification['final_cells']==64 and len(qualification['actual_births'])==8
    files.extend([CAPACITY/'protocol.json',CAPACITY/'assessment.json',CAPACITY/'qualification.json',CAPACITY_REVIEW,
        REPO/'tests/test_proliferation.py',REPO/'tests/test_proliferation_memory.py'])
    pins=dict(control['pinned_sha256'])
    pins.update({str(f.resolve()):R.sha(f) for f in files})
    return pins


def prepare():
    if ROOT.exists():raise FileExistsError('Preserve existing attempt: '+str(ROOT))
    pins=source_inputs();jobs,refs=inventory();config=deepcopy(R.read(SOURCE/'protocol.json')['config'])
    config.update(root=str(ROOT),origin=ORIGIN,end=END,duration=END-ORIGIN,interval=.15,checkpoint_interval=1.5,workers=2,
        branches={b:dict(cg=.25,ca=.35,chi=0.) for b in BRANCHES},
        selection=[dict(address=a,source_label=0) for a in ADDRESSES],due=DUE,
        schedule_seed=EXPERIMENT['schedule_seed'],cleavage_deadline=EXPERIMENT['cleavage_deadline'],
        source_cell_specific_claims_qualified=False)
    previous=R.read(CAPACITY/'protocol.json')['config']
    for key in ('chemistry','limits','clocks','gpu_uuid','interval','duration'):assert config[key]==previous[key],key
    capacity_jobs=R.read(CAPACITY/'protocol.json')['jobs']
    for job in jobs:
        old=next(j for j in capacity_jobs if j['clock']==job['clock'] and j['branch']==job['branch'])
        expected=dict(old['mechanical_config'],seed=HISTORY)
        assert job['mechanical_config']==expected,'Cross-history physics changed'
    # Preserve inherited mechanical laws; only max_cells and seed distinguish
    # this wave's job inventory from the accepted material source.
    deps=set(HERE.glob('*.py'))|{HERE/'experiment.json',HERE/'tests.log',REPO/'docs/whole_generation_history1202.md',
        REPO/'tests/test_whole_generation_replication.py'}
    for name,module in list(sys.modules.items()):
        f=getattr(module,'__file__',None)
        if f and Path(f).is_file() and Path(f).resolve().is_relative_to(REPO):deps.add(Path(f).resolve())
    deps.update(REPO.joinpath('embryo').glob('*.cu'))
    for name in ('proliferation_memory_gpu.py','proliferation_memory_validation.py','proliferation_assays.py',
        'fresh_regulatory_assays.py','fresh_regulatory_gpu.py','regulatory_checkpoint.py','reference_streaming.py',
        'post_pattern_assays.py','proliferation_gpu.py','formation_division_assays.py'):
        deps.add(REPO/'embryo'/name)
    pins.update({str(f.resolve()):R.sha(f) for f in deps})
    p=dict(config=config,jobs=jobs,references=refs,pinned_sha256=pins,created_utc=R.now(),baseline=str(BASE),
        independent_histories=[HISTORY],comparison_histories=[1203,HISTORY],new_histories=0,
        new_gpu_paths=2,reused_gpu_paths=2,new_cpu_references=8,reused_cpu_references=8,
        scope='Whole 32-to-64 wave in independent existing history; unchanged schedule and material feedback',
        source_cell_specific_claims_qualified=False,memory_backend='whole-generation-regulatory-memory-v2',
        capacity_reused_from=str(CAPACITY),control_metadata_normalization=['post_spec.selected','post_spec.division_due'],
        actual_source_validation_required=True,force_equations_changed=False,fail_closed=True,next_history_queued=False)
    R.verify(p);ROOT.mkdir();(ROOT/'sources').mkdir();(ROOT/'validation').mkdir();(ROOT/'division').mkdir()
    (ROOT/'division/pairs').mkdir();(ROOT/'division/references').mkdir()
    for f in deps:
        if f.parent==HERE or f==REPO/'docs/whole_generation_history1202.md':(ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    write(ROOT/'protocol.json',p)
    write(ROOT/'division/protocol.json',dict(p,jobs=[j for j in jobs if j['branch']=='division']))
    write(ROOT/'division/references/protocol.json',dict(chemistry=config['chemistry'],limits=config['limits'],jobs=[j for j in refs if j['branch']=='division']))
    write(ROOT/'status.json',dict(state='prepared',completed_paths=2,total_paths=4,completed_references=8,total_references=16,
        completed_new_paths=0,total_new_paths=2,completed_new_references=0,total_new_references=8,reused_controls=True,
        independent_histories=[HISTORY],new_histories=0,updated_utc=R.now(),protocol_sha256=R.sha(ROOT/'protocol.json')))
    print(dict(prepared=str(ROOT),pins=len(pins),new_paths=2,reused_paths=2,source_cellwise_qualified=False),flush=True)


def validate_sources():
    import numpy as np
    import torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.proliferation_gpu import ProliferationGpu as Legacy
    from embryo.proliferation_memory_gpu import MemoryProliferationGpu as Safe
    from embryo.proliferation_memory_validation import fingerprint,validate_checkpoint
    from embryo.fresh_regulatory_assays import exact_state,observe
    torch.set_num_threads(1);p=R.read(ROOT/'protocol.json');R.verify(p);limits=p['config']['limits'];begin=time.monotonic()
    assert os.environ['CUDA_VISIBLE_DEVICES']==p['config']['gpu_uuid']
    signatures={};probes=[];prefixes=[];pins={}
    for clock in ('fine','refined'):
        source=ENTRY/clock/'final.npz';a=FreshRegulatoryGpu.restore(source)
        assert observe(a,p['config']['chemistry'])==R.read(ENTRY/clock/'history.json')[-1]
        a.host.due[:]=np.inf;b=Safe.from_fresh(source,'no_division',ADDRESSES,origin=ORIGIN,due=DUE)
        exact_state(a,b,full_native=True)
        for _ in range(8):a.step();b.step();exact_state(a,b)
        del a,b;gc.collect();torch.cuda.empty_cache()
        baseline=Legacy.from_fresh(source,'division',ADDRESSES,origin=ORIGIN,due=DUE);expected=[]
        for k in range(9):
            if k:baseline.step()
            expected.append(fingerprint(baseline))
        del baseline;gc.collect();torch.cuda.empty_cache()
        sim=Safe.from_fresh(source,'division',ADDRESSES,origin=ORIGIN,due=DUE)
        for k in range(9):
            if k:sim.step()
            assert fingerprint(sim)==expected[k],(clock,k,'Original/memory prefix differs')
        del sim;gc.collect();torch.cuda.empty_cache()
        for branch in BRANCHES:
            sim=Safe.from_fresh(source,branch,ADDRESSES,origin=ORIGIN,due=DUE);key=f'h{HISTORY}_{branch}_{clock}'
            signatures[key]=signature(sim)
            assert initial_state(signatures[key])==initial_state(R.read(BASE/f'h{HISTORY}_no_division_{clock}/initial-signature.json'))
            if branch=='division':
                checkpoint=ROOT/'validation'/(clock+'.npz');sim.checkpoint(checkpoint);write(checkpoint.with_suffix('.live.json'),fingerprint(sim))
            del sim;gc.collect();torch.cuda.empty_cache()
        probes.append(validate_checkpoint(checkpoint,limits))
        prefixes.append(dict(clock=clock,original_fresh_no_division_exact_steps=8,full_native_exact=True,legacy_memory_fingerprint_exact_steps=8,
            control_initial_physics_exact=True,normalised_inactive_control_metadata=['post_spec.selected','post_spec.division_due']))
        for f in (source,checkpoint,checkpoint.with_suffix('.live.json'),checkpoint.with_suffix('.json')):pins[str(f)]=R.sha(f)
        progress=dict(state='actual_source_validation',completed_clocks=[r['clock'] for r in prefixes],seconds=time.monotonic()-begin,updated_utc=R.now())
        write(ROOT/'validation/progress.json',progress);print(progress,flush=True)
    write(ROOT/'source-validation.json',dict(passed=True,signatures=signatures,probes=probes,prefixes=prefixes,
        original_continuation_exact=True,pinned_sha256=pins,checked_utc=R.now(),seconds=time.monotonic()-begin,
        source_cell_specific_claims_qualified=False,capacity_reused_from=str(CAPACITY)))


def run():
    with (ROOT/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);p=R.read(ROOT/'protocol.json');R.verify(p)
        assert R.read(ROOT/'status.json')['state']=='prepared';start=time.monotonic();done=[];refs=[]
        def status(state,**extra):write(ROOT/'status.json',dict(state=state,completed_paths=2+len(done),total_paths=4,
            completed_references=8+len(refs),total_references=16,completed_new_paths=len(done),total_new_paths=2,
            completed_new_references=len(refs),total_new_references=8,reused_controls=True,independent_histories=[HISTORY],new_histories=0,
            seconds=time.monotonic()-start,updated_utc=R.now(),**extra))
        def child(action,key=None):
            cmd=[sys.executable,'-u',str(HERE/'study.py'),'validate-source'] if action=='validate-source' else [sys.executable,'-u',str(HERE/'run.py'),action,'--branch','division']
            if key:cmd+=['--key',key]
            env=dict(os.environ)
            if action not in ('gpu','validate-source'):env['CUDA_VISIBLE_DEVICES']=''
            subprocess.run(cmd,cwd=REPO,env=env,check=True)
        try:
            status('actual_source_validation',progress_file=str(ROOT/'validation/progress.json'));child('validate-source')
            assert R.read(ROOT/'source-validation.json')['passed']
            for job in [j for j in p['jobs'] if j['branch']=='division']:
                status('gpu_running',branch='division',job=job['key'],progress_file=str(ROOT/'division'/job['key']/'progress.json'))
                child('gpu',job['key']);done.append(job['key'])
            status('cpu_reference',branch='division')
            with ThreadPoolExecutor(2) as pool:
                futures={pool.submit(child,'reference',j['key']):j for j in p['references'] if j['branch']=='division'}
                for f in as_completed(futures):f.result();refs.append(futures[f]['key']);status('cpu_reference',branch='division')
            status('saved_data_review',branch='division');child('review')
            a=R.read(ROOT/'division/review.json');assert a['aggregate_accepted'];R.verify(p);R.verify(R.read(BASE/'review.json'))
            write(ROOT/'assessment.json',dict(complete=True,aggregate_accepted=True,independent_histories=[HISTORY],new_histories=0,
                new_gpu_paths=2,reused_gpu_paths=2,completed_gpu_paths=4,new_cpu_references=8,reused_cpu_references=8,completed_cpu_references=16,
                branches={b:dict(file=str(f),sha256=R.sha(f)) for b,f in [('no_division',BASE/'review.json'),('division',ROOT/'division/review.json')]},
                source_validation_sha256=R.sha(ROOT/'source-validation.json'),original_reproduction_sha256=R.sha(BASE/'original-reproduction.json'),
                formation_during_division=a['formation_during_division']['pair_overlap'],protocol_sha256=R.sha(ROOT/'protocol.json'),
                completed_utc=R.now(),source_cell_specific_claims_qualified=False,biological_identity_established=False,next_history_queued=False))
            status('complete_reviewed',passed=True,next_history_queued=False)
        except Exception:status('failed',passed=False,error=traceback.format_exc());raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','validate-source','run']);args=parser.parse_args()
    if args.action=='prepare':prepare()
    elif args.action=='validate-source':validate_sources()
    else:run()
