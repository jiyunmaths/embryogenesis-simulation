"""Resume the registered comparison, with an explicit arithmetic transition."""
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

from run import (R,ROOT,BASE,ON_ROOT,ON_BASE,HERE,REPO,ENTRY,DUE,ORIGIN,END,HISTORY,
                 EXPERIMENT,BRANCHES,inventory,signature,write)

STOPPED=Path(EXPERIMENT['resume_of'])
FINE=f'h{HISTORY}_no_division_fine'
REFINED=f'h{HISTORY}_no_division_refined'


def prepare():
    if ROOT.exists():raise FileExistsError(ROOT)
    parent=R.read(STOPPED/'protocol.json');R.verify(parent)
    stop=R.read(STOPPED/'termination.json');assert stop['state']=='terminated_by_user'
    assert stop['latest_checkpoint']['time']==20.7 and stop['latest_checkpoint']['active_divisions']==0
    benchmark=Path(EXPERIMENT['speed_benchmark']);accepted=R.read(benchmark/'assessment.json')
    assert accepted['engineering_screen_passed'] and not accepted['full_development_qualified']
    assert accepted['report_sha256']==R.sha(benchmark/'report.json')
    assert R.read(benchmark/'feedback-off/report.json')['passed']
    bp=R.read(benchmark/'protocol.json')
    for file,digest in bp['source_sha256'].items():assert R.sha(file)==digest,file
    prior=R.read(STOPPED/'source-validation.json');assert prior['passed']
    finefolder=STOPPED/'no_division'/FINE;fine=R.read(finefolder/'result.json');assert fine['passed']
    for name,digest in fine['files'].items():assert R.sha(finefolder/name)==digest,name
    for probe in fine['probes']:
        assert probe['passed'] and probe['restart_exact']
        assert R.sha(probe['checkpoint'])==probe['checkpoint_sha256']
    jobs,refs=inventory();assert jobs==parent['jobs'] and refs==parent['references']
    pins=dict(parent['pinned_sha256'])
    inputs=[STOPPED/'protocol.json',STOPPED/'termination.json',STOPPED/'source-validation.json',
        STOPPED/'no_division'/REFINED/'latest.npz',STOPPED/'no_division'/REFINED/'history.json',
        STOPPED/'no_division'/REFINED/'initial-signature.json',STOPPED/'no_division'/REFINED/'initial.npz',
        STOPPED/'no_division'/REFINED/'initial.live.json',STOPPED/'no_division'/REFINED/'intervention.json',
        finefolder/'result.json',benchmark/'assessment.json',benchmark/'report.json',benchmark/'protocol.json',
        benchmark/'feedback-off/report.json',benchmark/'feedback-off/protocol.json',
        REPO/'docs/division_feedback_optimized_resume.md',REPO/'tests/test_division_feedback_optimized_resume.py']
    inputs.extend(finefolder/name for name in fine['files'])
    inputs.extend(HERE.glob('*.py'));inputs.extend([HERE/'experiment.json',HERE/'tests.log'])
    speed=REPO/'archive/benchmarks/2026-11-06-development-speed'
    inputs.extend([speed/'candidate.py',speed/'kernels.cu',*speed.glob('kernels-*.so')])
    pins.update({str(p.resolve()):R.sha(p) for p in inputs})
    p=deepcopy(parent);p.update(pinned_sha256=pins,created_utc=R.now(),resumption_of=str(STOPPED),
        baseline=str(BASE),memory_backend='benchmark-development-rank2-batched-projection-v1',
        arithmetic_transition_explicit=True,force_equations_changed=False,
        completed_off_paths_reused=1,remaining_gpu_paths=3,cpu_reference_pipelining=True,
        backend_schedule={FINE:[dict(until=24.,backend='whole-generation-regulatory-memory-v2')],
            REFINED:[dict(until=20.7,backend='whole-generation-regulatory-memory-v2'),
                     dict(until=24.,backend='benchmark-development-rank2-batched-projection-v1')],
            'division_both_clocks':[dict(until=16.2,backend='whole-generation-regulatory-memory-v2'),
                     dict(until=24.,backend='benchmark-development-rank2-batched-projection-v1')]},
        benchmark_assessment_sha256=R.sha(benchmark/'assessment.json'),
        prefix_extrema_reporting='Conservative passing-screen bounds for resumed prefix; no invented measured extrema',
        overlap_limit=parent['config']['limits']['prefix'])
    p['config']['root']=str(ROOT)
    R.verify(p);ROOT.mkdir();(ROOT/'sources').mkdir();(ROOT/'validation').mkdir()
    for file in [*HERE.glob('*.py'),HERE/'experiment.json',HERE/'tests.log']:
        (ROOT/'sources'/file.name).write_bytes(file.read_bytes())
    write(ROOT/'protocol.json',p)
    for branch in BRANCHES:
        root=ROOT/branch;root.mkdir();(root/'pairs').mkdir();(root/'references').mkdir()
        write(root/'protocol.json',dict(p,jobs=[j for j in jobs if j['branch']==branch]))
        write(root/'references/protocol.json',dict(chemistry=p['config']['chemistry'],limits=p['config']['limits'],
            jobs=[j for j in refs if j['branch']==branch]))
    (BASE/FINE).symlink_to(finefolder,target_is_directory=True)
    write(ROOT/'status.json',dict(state='prepared',completed_new_paths=1,total_new_paths=4,
        completed_new_references=0,total_new_references=16,reused_paths=4,reused_references=16,
        independent_histories=[HISTORY],new_histories=0,remaining_gpu_paths=3,updated_utc=R.now()))
    print(dict(prepared=str(ROOT),reused_complete_off=FINE,resume_time=20.7,remaining_gpu_paths=3),flush=True)


def validate_sources():
    import torch
    from adapter import Candidate,MemoryProliferationGpu,validate_checkpoint,prefix_history
    from embryo.proliferation_memory_validation import fingerprint
    from embryo.fresh_regulatory_assays import observe
    torch.set_num_threads(1);p=R.read(ROOT/'protocol.json');R.verify(p)
    assert os.environ['CUDA_VISIBLE_DEVICES']==p['config']['gpu_uuid']
    begin=time.monotonic();old=R.read(STOPPED/'source-validation.json')
    value=deepcopy(old);transitions={};probes=[];pins=dict(old['pinned_sha256'])
    sources={REFINED:STOPPED/'no_division'/REFINED/'latest.npz'}
    sources.update({f'h{HISTORY}_division_{clock}':STOPPED/'validation'/f'h{HISTORY}_division_{clock}.npz' for clock in ('fine','refined')})
    for key,source in sources.items():
        write(ROOT/'validation/progress.json',dict(state='backend_transition_validation',job=key,
            completed_cases=list(transitions),seconds=time.monotonic()-begin,updated_utc=R.now()))
        sim=MemoryProliferationGpu.restore(source);before=fingerprint(sim);sig=signature(sim)
        if key==REFINED:
            history=prefix_history(R.read(STOPPED/'no_division'/key/'history.json'),sim.time)
            assert observe(sim,p['config']['chemistry'])==history[-1]
        else:assert sig==old['signatures'][key]
        assert all(sim.feedback_spec[k]==0 for k in ('cg','ca','chi'))
        sim.__class__=Candidate;sim.speed_variant='combined'
        assert fingerprint(sim)==before and signature(sim)==sig,'Method transition changed saved state'
        path=ROOT/'validation'/(key+'.npz');sim.checkpoint(path);write(path.with_suffix('.live.json'),fingerprint(sim))
        record=dict(source=str(source),source_sha256=R.sha(source),time=sim.time,
            checkpoint=str(path),signature=sig,full_state_preserved=True,chemical_reset=False,
            checkpoint_observation_exact=True if key==REFINED else None)
        del sim;gc.collect();torch.cuda.empty_cache()
        probe=validate_checkpoint(path,p['config']['limits']);probes.append(probe);transitions[key]=record
        for f in (path,path.with_suffix('.live.json'),path.with_suffix('.json')):pins[str(f)]=R.sha(f)
    value.update(passed=all(x['passed'] for x in probes),checked_utc=R.now(),
        retained_initial_validation_sha256=R.sha(STOPPED/'source-validation.json'),
        method_transitions=transitions,transition_probes=probes,pinned_sha256=pins,
        transition_seconds=time.monotonic()-begin)
    write(ROOT/'source-validation.json',value)
    write(ROOT/'validation/progress.json',dict(state='complete',passed=True,completed_cases=list(transitions),updated_utc=R.now()))


def run():
    with (ROOT/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        p=R.read(ROOT/'protocol.json');R.verify(p);assert R.read(ROOT/'status.json')['state']=='prepared'
        start=time.monotonic();done=[FINE];futures={};submitted=set()
        def status(state,**extra):
            refs=[j['key'] for j in p['references'] if (ROOT/j['branch']/'references'/j['key']/'result.json').exists()]
            write(ROOT/'status.json',dict(state=state,completed_new_paths=len(done),total_new_paths=4,
                completed_new_references=len(refs),total_new_references=16,reused_paths=4,reused_references=16,
                completed_off_paths_reused=1,independent_histories=[HISTORY],new_histories=0,
                seconds=time.monotonic()-start,updated_utc=R.now(),**extra))
        def child(action,branch=None,key=None):
            if action=='validate-source':command=[sys.executable,'-u',str(HERE/'study.py'),action]
            elif action=='assess':command=[sys.executable,'-u',str(HERE/'assessment.py')]
            else:
                command=[sys.executable,'-u',str(HERE/'run.py'),action,'--branch',branch]
                if key:command+=['--key',key]
            env=dict(os.environ)
            if action not in ('gpu','validate-source'):env['CUDA_VISIBLE_DEVICES']=''
            subprocess.run(command,cwd=REPO,env=env,check=True)
        with ThreadPoolExecutor(2) as pool:
            def enqueue(source):
                for j in p['references']:
                    if j['source']==source and j['key'] not in submitted:
                        futures[pool.submit(child,'reference',j['branch'],j['key'])]=j;submitted.add(j['key'])
            try:
                enqueue(FINE)
                status('backend_transition_validation',progress_file=str(ROOT/'validation/progress.json'))
                child('validate-source');assert R.read(ROOT/'source-validation.json')['passed']
                for job in p['jobs']:
                    if job['key'] in done:continue
                    for f in futures:
                        if f.done():f.result()
                    status('gpu_running',branch=job['branch'],job=job['key'],
                        progress_file=str(ROOT/job['branch']/job['key']/'progress.json'))
                    child('gpu',job['branch'],job['key']);done.append(job['key']);enqueue(job['key'])
                status('cpu_reference')
                for future in as_completed(futures):future.result();status('cpu_reference')
                for branch in BRANCHES:
                    status('saved_data_review',branch=branch);child('review',branch)
                    assert R.read(ROOT/branch/'review.json')['aggregate_accepted']
                continuation=R.read(BASE/REFINED/'result.json')['continuation']
                assert continuation['overlap_checked']==[r['time'] for r in continuation['overlap_rows']]
                assert max(continuation['overlap_maximum'].values())<=p['overlap_limit']
                status('factorial_assessment');child('assess')
                assert R.read(ROOT/'assessment.json')['aggregate_accepted']
                R.verify(p);status('complete_reviewed',passed=True,next_history_queued=False)
            except BaseException:
                status('failed',passed=False,error=traceback.format_exc());raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','validate-source','run'])
    args=parser.parse_args()
    {'prepare':prepare,'validate-source':validate_sources,'run':run}[args.action]()
