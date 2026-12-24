"""Serialized matched GPU timings and short moving-path agreement.

The 64-cell memory footprint prohibits two resident simulators. Timing arms
restore the same source serially; first baseline snapshots are reused only
within an identical case/window. All output is separate from scientific runs.
"""
import argparse
import datetime
import gc
import json
import os
from pathlib import Path
import shutil
import statistics
import sys
import time

REPO=Path(__file__).resolve().parents[3];sys.path.insert(0,str(REPO))
import numpy as np
import torch
from candidate import Candidate,library,provenance,sha
from embryo.proliferation_memory_gpu import MemoryProliferationGpu
from embryo.proliferation_memory_validation import fingerprint
from embryo.fresh_regulatory_assays import event_gate

HERE=Path(__file__).resolve().parent
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/2026-11-06-development-speed')
GPU='GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e'
LIMITS=dict(chemical_log=1e-5,legacy_log=1e-5,relative_volume=1e-5,
            relative_transport=1e-5,polarity=1e-5,visible_phase=2e-5,effective_phase=2e-5)

def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(path):return json.loads(Path(path).read_text())
def write(path,value):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');tmp.replace(path)
def release(sim):
    # Caller drops its reference before calling this helper.
    gc.collect();torch.cuda.empty_cache()

def prepare():
    if ROOT.exists():raise FileExistsError(ROOT)
    base=ROOT.parents[1]/'studies/whole-generation-formation-h1202/division'
    cases=[]
    for clock in ('fine','refined'):
        for name in ('initial','active-mid','active-late','count64'):
            path=base/f'h1202_division_{clock}'/(name+'.npz')
            with np.load(path,allow_pickle=False) as z:
                m=json.loads(str(z['metadata']))
                cases.append(dict(key=f'{clock}_{name}',source=str(path),sha256=sha(path),
                    time=m['time'],cells=len(z['ids']),active=len(m['divisions']),dt=m['config']['dt']))
    sources=[*sorted((REPO/'embryo').glob('*.py')),*sorted((REPO/'embryo').glob('*.cu')),
             HERE/'candidate.py',HERE/'kernels.cu',Path(__file__),REPO/'tests/test_development_speed_candidates.py']
    protocol=dict(created_utc=now(),gpu_uuid=GPU,cases=cases,variants=['baseline','adhesion','projection','combined'],
        warmup_steps=5,rounds=3,timed_steps=32,limits=LIMITS,
        extended_window=.12,extended_cases=['fine_active-mid','refined_active-mid'],
        exact_restart_steps=8,scope='Isolated fixed-clock short-path engineering validation; not full-development scientific qualification',
        source_sha256={str(p):sha(p) for p in sources},candidate_provenance=provenance())
    ROOT.mkdir(parents=True);write(ROOT/'protocol.json',protocol);write(ROOT/'status.json',dict(state='prepared',updated_utc=now()))
    print(json.dumps(dict(prepared=True,cases=cases)),flush=True)

def verify(p,inputs=False):
    for path,digest in p['source_sha256'].items():
        if sha(path)!=digest:raise ValueError('Changed source: '+path)
    if inputs:
        for case in p['cases']:
            if sha(case['source'])!=case['sha256']:raise ValueError('Changed checkpoint: '+case['source'])

def restore(case,variant):
    return MemoryProliferationGpu.restore(case['source']) if variant=='baseline' else Candidate.from_source(case['source'],variant)

def checked_step(sim):
    previous=len(sim.event_audits);sim.step();q=sim.audit()
    if q['dilution_amount_error']>2e-14 or abs(float(sim.target.sum())/sim.host.initial_volume-1)>2e-14:
        raise FloatingPointError('Mechanical/legacy amount budget')
    if sim.regulatory.max_budget_error>1e-10:raise FloatingPointError('Regulatory amount budget')
    for event in sim.event_audits[previous:]:event_gate(event)

def small(sim):
    _,delta,_,g=sim.matrices()
    r=sim.regulatory
    return dict(time=sim.time,step=sim.step_number,ids=sim.ids.tolist(),active=sorted(sim.host.divisions),
        events=[dict(parent=e['parent'],children=e['children'],time=e['time']) for e in sim.event_audits],
        volume=sim.geometry[:,0].cpu().tolist(),polarity=sim.polarity.cpu().tolist(),
        delta=delta.cpu().tolist(),conductance=g.cpu().tolist(),legacy=torch.stack((sim.activator,sim.inhibitor)).cpu().tolist(),
        regulation={str(k):r.concentrations(k).cpu().tolist() for k in (1,2)},
        quality=sim.audit(),regulatory_budget=r.max_budget_error,max_event_error=r.max_event_error,
        max_birth_log=r.max_birth_log,max_volume_adjustment=r.max_volume_adjustment)

def store_snapshot(sim,folder):
    folder.mkdir(parents=True,exist_ok=True);write(folder/'small.json',small(sim))
    for name,attribute in [('phi','phi'),('carry','phase_carry')]:
        value=getattr(sim,attribute)
        dtype=np.float32 if value.dtype==torch.float32 else np.float64
        dest=np.lib.format.open_memmap(folder/(name+'.npy'),mode='w+',dtype=dtype,shape=tuple(value.shape))
        for i in range(len(sim.ids)):dest[i]=value[i].cpu().numpy()
        dest.flush();del dest

def compare(sim,folder,phase=True):
    ref=read(folder/'small.json');actual=small(sim)
    for k in ('time','step','ids','active','events'):
        if actual[k]!=ref[k]:raise AssertionError('Discrete trajectory differs: '+k)
    errors=dict(chemical_log=max(float(np.max(abs(np.log(np.array(actual['regulation'][str(k)])/np.array(ref['regulation'][str(k)]))))) for k in (1,2)),
        legacy_log=float(np.max(abs(np.log(np.array(actual['legacy'])/np.array(ref['legacy']))))),
        relative_volume=float(np.max(abs(np.array(actual['volume'])/np.array(ref['volume'])-1))),
        polarity=float(np.max(abs(np.array(actual['polarity'])-np.array(ref['polarity'])))),
        relative_transport=float(np.linalg.norm(np.array(actual['delta'])-np.array(ref['delta']))/max(1e-300,np.linalg.norm(ref['delta']))),
        visible_phase=0.,effective_phase=0.)
    if phase:
        p=np.load(folder/'phi.npy',mmap_mode='r');e=np.load(folder/'carry.npy',mmap_mode='r')
        for i in range(len(sim.ids)):
            q=sim.phi[i].cpu().numpy();c=sim.phase_carry[i].cpu().numpy()
            errors['visible_phase']=max(errors['visible_phase'],float(np.max(abs(p[i]-q))))
            errors['effective_phase']=max(errors['effective_phase'],float(np.max(abs(p[i].astype(float)+e[i]-q.astype(float)-c))))
    for key,value in errors.items():
        if not np.isfinite(value) or value>LIMITS[key]:raise FloatingPointError(f'{key}: {value}')
    return errors

def benchmark_case(case,p):
    folder=ROOT/'timings'/case['key'];folder.mkdir(parents=True,exist_ok=True)
    snapshot=folder/'reference';rows=[];errors=[];start=time.monotonic()
    for trial in range(p['rounds']):
        order=p['variants'] if trial%2==0 else list(reversed(p['variants']))
        for variant in order:
            write(ROOT/'status.json',dict(state='timing',case=case['key'],trial=trial,variant=variant,updated_utc=now()))
            sim=restore(case,variant)
            for _ in range(p['warmup_steps']):checked_step(sim)
            torch.cuda.synchronize();torch.cuda.reset_peak_memory_stats();begin=time.perf_counter()
            for _ in range(p['timed_steps']):checked_step(sim)
            torch.cuda.synchronize();elapsed=time.perf_counter()-begin
            if trial==0 and variant=='baseline':store_snapshot(sim,snapshot);err=dict.fromkeys(LIMITS,0.)
            else:err=compare(sim,snapshot)
            rows.append(dict(trial=trial,variant=variant,seconds=elapsed,ms_per_step=1000*elapsed/p['timed_steps'],
                peak_allocated=torch.cuda.max_memory_allocated(),peak_reserved=torch.cuda.max_memory_reserved()))
            errors.append(err);del sim;release(None)
            write(folder/'progress.json',dict(timings=rows,errors=errors))
    timing={v:statistics.median(x['ms_per_step'] for x in rows if x['variant']==v) for v in p['variants']}
    paired={v:[next(x['seconds'] for x in rows if x['trial']==i and x['variant']=='baseline')/
        next(x['seconds'] for x in rows if x['trial']==i and x['variant']==v) for i in range(p['rounds'])] for v in p['variants'][1:]}
    result=dict(case=case,timings=rows,median_ms=timing,paired_speedups=paired,
        median_speedup={v:statistics.median(x) for v,x in paired.items()},
        maximum_errors={k:max(e[k] for e in errors) for k in LIMITS},passed=True,seconds=time.monotonic()-start)
    write(folder/'result.json',result);shutil.rmtree(snapshot)
    print('TIMING',case['key'],json.dumps(dict(ms=timing,speedup=result['median_speedup'],errors=result['maximum_errors'])),flush=True)
    return result

def extended(case,p):
    folder=ROOT/'extended'/case['key'];folder.mkdir(parents=True,exist_ok=True)
    steps=round(p['extended_window']/case['dt']);sample=64;started=time.monotonic();snap=folder/'reference'
    for variant in ('baseline','combined'):
        sim=restore(case,variant);initial_events=len(sim.event_audits);errors=[]
        for k in range(steps+1):
            if k:checked_step(sim)
            if k%sample==0 or k==steps:
                point=snap/str(k)
                # Full spatial fields at endpoint; small diagnostics along the path.
                if variant=='baseline':
                    if k==steps:store_snapshot(sim,point)
                    else:write(point/'small.json',small(sim))
                else:errors.append(compare(sim,point,phase=k==steps))
                write(ROOT/'status.json',dict(state='extended',case=case['key'],variant=variant,
                    step=k,total_steps=steps,time=sim.time,updated_utc=now()))
        births=len(sim.event_audits)-initial_events
        if births<1:raise ValueError('Extended validation must cross an actual birth')
        if variant=='baseline':base_births=births
        else:
            assert births==base_births
            checkpoint=folder/'candidate.npz';begin=time.monotonic();sim.checkpoint(checkpoint);save_seconds=time.monotonic()-begin
            signature=fingerprint(sim);write(folder/'live.json',signature)
            # Exact candidate replay including corrections, random state and geometry epochs.
            signatures=[]
            for _ in range(p['exact_restart_steps']):checked_step(sim);signatures.append(fingerprint(sim))
        del sim;release(None)
    sim=Candidate.restore(checkpoint);assert fingerprint(sim)==signature
    for expected in signatures:checked_step(sim);assert fingerprint(sim)==expected,'Candidate restart differs'
    del sim;release(None)
    result=dict(case=case,steps=steps,physical_duration=steps*case['dt'],sample_every=sample,births=base_births,
        errors=errors,maximum_errors={k:max(e[k] for e in errors) for k in LIMITS},exact_restart_steps=p['exact_restart_steps'],
        candidate_checkpoint=str(checkpoint),checkpoint_sha256=sha(checkpoint),checkpoint_seconds=save_seconds,
        passed=True,seconds=time.monotonic()-started)
    write(folder/'result.json',result);shutil.rmtree(snap)
    print('EXTENDED',case['key'],json.dumps(dict(births=base_births,errors=result['maximum_errors'],restart_exact=True)),flush=True)
    return result

def run():
    p=read(ROOT/'protocol.json');verify(p,inputs=True)
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=GPU:raise ValueError('Wrong GPU')
    if read(ROOT/'status.json')['state']!='prepared':raise ValueError('Not prepared')
    torch.set_num_threads(1);library();started=time.monotonic();timings=[];paths=[]
    write(ROOT/'environment.json',dict(torch=torch.__version__,cuda=torch.version.cuda,
        device=torch.cuda.get_device_name(),binary_sha256=sha(library().binary_path),started_utc=now()))
    try:
        for case in p['cases']:timings.append(benchmark_case(case,p))
        for case in p['cases']:
            if case['key'] in p['extended_cases']:paths.append(extended(case,p))
        verify(p,inputs=True)
        report=dict(passed=True,scope=p['scope'],timings=timings,extended=paths,seconds=time.monotonic()-started,
            completed_utc=now(),production_automatically_changed=False,full_development_qualified=False)
        write(ROOT/'report.json',report);write(ROOT/'status.json',dict(state='complete',passed=True,seconds=report['seconds'],updated_utc=now()))
    except BaseException as e:
        write(ROOT/'status.json',dict(state='failed',error=repr(e),seconds=time.monotonic()-started,updated_utc=now()));raise

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);args=parser.parse_args()
    globals()[args.action]()
