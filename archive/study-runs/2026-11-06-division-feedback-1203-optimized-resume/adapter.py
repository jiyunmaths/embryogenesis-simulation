"""Explicit combined-backend import and intact-checkpoint continuation."""
from copy import deepcopy
import gc
import importlib.util
import json
from pathlib import Path
import shutil
import time

import numpy as np
import torch
from embryo.proliferation_memory_gpu import MemoryProliferationGpu
from embryo.proliferation_memory_validation import fingerprint,compare_snapshot

REPO=Path(__file__).resolve().parents[3]
BENCH=REPO/'archive/benchmarks/2026-11-06-development-speed'
spec=importlib.util.spec_from_file_location('registered_development_speed',BENCH/'candidate.py')
speed=importlib.util.module_from_spec(spec);spec.loader.exec_module(speed)
Candidate=speed.Candidate


def load(path):
    with np.load(path,allow_pickle=False) as z:backend=str(z['numerical_backend'])
    if backend==Candidate.numerical_backend:
        sim=Candidate.restore(path)
        if sim.speed_variant!='combined':raise ValueError('Only the registered combined variant is allowed')
        return sim
    if backend==MemoryProliferationGpu.numerical_backend:return MemoryProliferationGpu.restore(path)
    raise ValueError('Undeclared checkpoint backend')


def prefix_history(history,time,interval=.15):
    selected=deepcopy([row for row in history if row['time']<=time+1e-12])
    expected=np.arange(round(time/interval)+1)*interval
    if len(selected)!=len(expected) or not selected or abs(selected[-1]['time']-time)>1e-12:
        raise ValueError('Checkpoint must lie on the complete saved observation grid')
    if not np.allclose([r['time'] for r in selected],expected,rtol=0,atol=1e-12):
        raise ValueError('Missing or duplicate prefix observations')
    return selected


def prefix_screen_bounds(stop,checkpoint_time):
    if (stop['state']!='terminated_by_user' or stop['last_saved_progress']['state']!='gpu_running'
            or stop['last_saved_progress']['time']<checkpoint_time
            or stop['latest_checkpoint']['time']!=checkpoint_time
            or stop['latest_checkpoint']['active_divisions']!=0):
        raise ValueError('Intact checkpoint and prior online-screen evidence required')
    # The old worker screened every step but did not checkpoint its extrema.
    # These are certified conservative bounds, explicitly not measured extrema.
    return float(np.nextafter(.05,0.)),4.


def initialize(job,folder,protocol):
    from run import R,ROOT,ENTRY,EXPERIMENT,write,signature
    from embryo.fresh_regulatory_assays import observe
    key=job['key'];oldroot=Path(EXPERIMENT['resume_of'])
    transition=R.read(ROOT/'source-validation.json')['method_transitions'][key]
    sim=Candidate.restore(transition['checkpoint'])
    assert signature(sim)==transition['signature']
    resumed=job['branch']=='no_division'
    entry=R.read(ENTRY/job['clock']/'result.json')
    if resumed:
        oldfolder=oldroot/job['branch']/key
        full=R.read(oldfolder/'history.json');history=prefix_history(full,sim.time)
        assert observe(sim,protocol['config']['chemistry'])==history[-1]
        maximum,minimum=prefix_screen_bounds(R.read(oldroot/'termination.json'),sim.time)
        for name in ('initial.npz','initial.live.json','initial-signature.json','intervention.json'):
            (folder/name).symlink_to(oldfolder/name)
        overlap=[row for row in full if row['time']>=sim.time-1e-12]
        record=dict(resumed=True,source=transition['source'],source_sha256=transition['source_sha256'],
            checkpoint_time=sim.time,retained_observations=len(history),
            prefix_diagnostic_extrema='Conservative bounds from retained every-step passing screens; exact extrema were not checkpointed',
            overlap_rows=overlap,overlap_checked=[],overlap_maximum={},
            backend_prefix=MemoryProliferationGpu.numerical_backend,backend_suffix=Candidate.numerical_backend)
    else:
        history=R.read(ENTRY/job['clock']/'history.json');history.pop()
        maximum,minimum=entry['max_volume_error'],entry['min_radius']
        intervention=next(x for x in R.read(oldroot/'source-validation.json')['interventions'] if x['job']==key)
        write(folder/'intervention.json',{k:intervention[k] for k in ('time','before','after')})
        record=dict(resumed=False,checkpoint_time=sim.time,source=transition['source'],
            source_sha256=transition['source_sha256'],backend_prefix=MemoryProliferationGpu.numerical_backend,
            backend_suffix=Candidate.numerical_backend,overlap_rows=[],overlap_checked=[],overlap_maximum={})
    substep=max([entry['substep_log']]+[R.logerr(np.array(row['paths']['1']['concentrations']),
                    np.array(row['paths']['2']['concentrations'])) for row in history])
    write(folder/'continuation.json',record)
    return sim,history,maximum,minimum,substep,record


def overlap_check(row,record,limits):
    previous=next((x for x in record['overlap_rows'] if x['time']==row['time']),None)
    if previous is None:return
    if any(row[k]!=previous[k] for k in ('ids','addresses','dividing_ids','profiles')):
        raise FloatingPointError('Retained baseline overlap changed discrete state')
    errors=dict(chemical=max(float(np.max(abs(np.log(np.array(row['paths'][str(k)]['concentrations'])/
                                      np.array(previous['paths'][str(k)]['concentrations']))))) for k in (1,2)),
        volume=float(np.max(abs(np.array(row['volumes'])/np.array(previous['volumes'])-1))),
        transport=float(np.linalg.norm(np.array(row['delta'])-np.array(previous['delta']))/
                        max(1e-300,np.linalg.norm(previous['delta']))),
        polarity=float(np.max(abs(np.array(row['polarity'])-np.array(previous['polarity'])))),
        axis=abs(row['axis_ratio']/previous['axis_ratio']-1))
    if any(not np.isfinite(v) or v>limits['prefix'] for v in errors.values()):
        raise FloatingPointError('Baseline/candidate overlap failed: '+str(errors))
    record['overlap_checked'].append(row['time'])
    for key,value in errors.items():record['overlap_maximum'][key]=max(value,record['overlap_maximum'].get(key,0.))


def validate_checkpoint(path,limits,steps=8):
    """Exact candidate replay plus all-original arithmetic, one GPU copy at a time."""
    from run import R,write
    path=Path(path);begin=time.monotonic();scratch=path.with_name(path.stem+'-prefix-scratch');scratch.mkdir()
    expected=R.read(path.with_suffix('.live.json'));sim=load(path)
    assert fingerprint(sim)==expected,'Full live/checkpoint state mismatch'
    metadata=dict(time=sim.time,cells=len(sim.ids),active=len(sim.host.divisions),
                  numerical_backend=sim.numerical_backend)
    signatures=[];torch.cuda.reset_peak_memory_stats()
    for k in range(steps+1):
        if k:sim.step();sim.audit()
        folder=scratch/str(k);folder.mkdir();signatures.append(fingerprint(sim))
        np.save(folder/'phi.npy',sim.phi.cpu().numpy());np.save(folder/'carry.npy',sim.phase_carry.cpu().numpy())
        write(folder/'small.json',dict(ids=sim.ids.tolist(),polarity=sim.polarity.cpu().tolist(),
            regulation=sim.regulatory.concentrations(2).cpu().tolist()))
    del sim;gc.collect();torch.cuda.empty_cache()
    sim=load(path)
    for k in range(steps+1):
        if k:sim.step();sim.audit()
        assert fingerprint(sim)==signatures[k],'Restored/uninterrupted state differs'
    del sim;gc.collect();torch.cuda.empty_cache()
    sim=load(path);sim.__class__=MemoryProliferationGpu;sim.original_spatial=True
    errors=dict.fromkeys(('phase','effective_phase','polarity','regulation'),0.)
    for k in range(steps+1):
        if k:sim.step();sim.audit()
        for name,value in compare_snapshot(sim,scratch/str(k)).items():errors[name]=max(errors[name],value)
    peak=torch.cuda.max_memory_allocated();del sim;gc.collect();torch.cuda.empty_cache()
    result=dict(**metadata,restart_exact=True,serial_validation=True,original_force_errors=errors,
        baseline_adhesion_and_projection=True,passed=max(errors.values())<limits['prefix'],
        steps=steps,seconds=time.monotonic()-begin,checkpoint=str(path),checkpoint_sha256=R.sha(path),
        peak_gpu_allocated_bytes=peak,live_signature_sha256=R.sha(path.with_suffix('.live.json')))
    write(path.with_suffix('.json'),result)
    if not result['passed']:raise FloatingPointError('Original arithmetic prefix failed')
    shutil.rmtree(scratch)
    return result
