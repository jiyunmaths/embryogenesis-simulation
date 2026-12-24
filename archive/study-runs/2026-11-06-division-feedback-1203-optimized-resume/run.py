"""Common-entry material-feedback withdrawal, crossed with a full division wave."""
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
CONTROL_ROOT=Path(EXPERIMENT['control'])
ON_ROOT=Path(EXPERIMENT['on_root'])
ON_BASE=Path(R.read(ON_ROOT/'protocol.json')['baseline'])
BASE=ROOT/'no_division'
BRANCHES=('no_division','division')
from embryo.post_pattern_assays import comparable_signature,retention,no_division_comparison
from embryo.division_feedback_assays import withdraw_feedback,original_feedback_signature
from embryo.formation_division_assays import pair_overlap
from embryo.proliferation_assays import schedule,whole_generation_overlap as formation_overlap
ENTRY=Path(EXPERIMENT['entry'])
ORIGIN=EXPERIMENT['origin']
END=EXPERIMENT['end']
DURATION=END-ORIGIN
ADDRESSES=[format(i,'05b') for i in range(32)]
DUE=schedule(ADDRESSES,EXPERIMENT['first_due'],EXPERIMENT['due_spacing'],EXPERIMENT['schedule_seed'])


def write(file,value):
    from embryo.post_pattern_assays import np
    def convert(x):
        if isinstance(x,np.generic):return convert(x.item())
        if isinstance(x,dict):return {k:convert(v) for k,v in x.items()}
        if isinstance(x,(list,tuple)):return [convert(v) for v in x]
        return x
    file=Path(file);tmp=file.with_suffix(file.suffix+'.tmp')
    tmp.write_text(json.dumps(convert(value),indent=2,allow_nan=False)+'\n');tmp.replace(file)


def initial_state(signature):
    """Normalize only declared feedback coefficients and inactive due arrays."""
    out=original_feedback_signature(signature);post=out['post_spec']
    assert post['origin']==ORIGIN and post['starting_addresses']==ADDRESSES
    assert post['selected']==ADDRESSES and post['division_due']==DUE
    return comparable_signature(out)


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
            j=deepcopy(source);j.update(branch=branch,key=f'h{HISTORY}_{branch}_{source["clock"]}',
                source=str(SOURCE/source['key']),event_count=31+(32 if branch=='division' else 0),
                final_cells=64 if branch=='division' else 32,observation_count=161)
            j['mechanical_config']['max_cells']=64;jobs.append(j)
    refs=C.C.C.reference_jobs(jobs)
    for ref in refs:
        job=next(j for j in jobs if j['key']==ref['source'])
        ref.update(event_count=job['event_count'],observation_count=161)
    return jobs,refs


def save_probe(sim,path):
    from embryo.proliferation_memory_validation import fingerprint
    sim.checkpoint(path);write(path.with_suffix('.live.json'),fingerprint(sim))


def probe(sim,path,limits):
    from embryo.proliferation_memory_validation import validate_checkpoint
    save_probe(sim,path)
    return validate_checkpoint(path,limits)


def signature_at_entry(folder,current,record):
    return R.read(folder/'initial-signature.json') if record['resumed'] else current


def gpu_worker(branch,key):
    import gc,numpy as np,torch
    from adapter import Candidate as FormationDivisionGpu
    from embryo.fresh_regulatory_assays import observe,event_gate,save_native,formation,inheritance
    torch.set_num_threads(1);p=R.read(ROOT/branch/'protocol.json');R.verify(p);c=p['config'];limits=c['limits']
    assert os.environ['CUDA_VISIBLE_DEVICES']==c['gpu_uuid']
    job=next(j for j in p['jobs'] if j['key']==key);src=Path(job['source']);folder=ROOT/branch/key;folder.mkdir()
    from adapter import initialize, overlap_check
    sim, history, maximum, minimum, substep, resume_record = initialize(job,folder,p)
    start=time.monotonic();last=0.;probes=[];pending=[];names=set();visited={32};count=31
    offset=round((sim.time-ORIGIN)/sim.config.dt)
    every=round(c['interval']/sim.config.dt);steps=round((END-sim.time)/sim.config.dt);checkpoint_every=round(c['checkpoint_interval']/sim.config.dt)
    def add_probe(name):
        path=folder/(name+'.npz');save_probe(sim,path);pending.append(path);names.add(name)
    try:
        sig=signature(sim)
        if not resume_record['resumed']:write(folder/'initial-signature.json',sig)
        expected=R.read(ROOT/'source-validation.json')['signatures'][key]
        assert signature_at_entry(folder,sig,resume_record)==expected
        if branch=='division':assert initial_state(sig)==initial_state(R.read(BASE/f'h{HISTORY}_no_division_{job["clock"]}/initial-signature.json'))
        if resume_record['resumed']:
            pending.append(folder/'initial.npz');names.add('initial')
        else:add_probe('initial')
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
                for label,after in [('active-early',16.8),('active-mid',18.),('active-late',19.5)]:
                    if sim.host.divisions and sim.time>=after-1e-12 and label not in names:add_probe(label)
                for n in (40,48,56,64):
                    if len(sim.ids)==n and 'count'+str(n) not in names:add_probe('count'+str(n))
                if sim.time>=c['cleavage_deadline'] and count!=63:
                    raise FloatingPointError('Registered generation deadline missed; preserve without extension')
            if (offset+k)%every==0:
                row=observe(sim,c['chemistry'])
                if resume_record['resumed'] and k==0:assert row==history[-1], 'Checkpoint observation differs'
                else:history.append(row)
                overlap_check(row,resume_record,limits)
                substep=max(substep,R.logerr(np.array(row['paths']['1']['concentrations']),np.array(row['paths']['2']['concentrations'])))
                if substep>=limits['chemistry_substep_log']:raise FloatingPointError('Chemical substep comparison failed')
            if k and (offset+k)%checkpoint_every==0 and k!=steps:sim.checkpoint(folder/'latest.npz')
            elapsed=time.monotonic()-start
            if elapsed-last>=30 or k==steps:
                progress=dict(state='gpu_running',job=key,clock=job['clock'],time=sim.time,origin=ORIGIN,end=END,
                    cells=len(sim.ids),completed_new_divisions=count-31,active_divisions=len(sim.host.divisions),
                    gpu_allocated=torch.cuda.memory_allocated(),gpu_reserved=torch.cuda.memory_reserved(),
                    gpu_peak_allocated=torch.cuda.max_memory_allocated(),gpu_peak_reserved=torch.cuda.max_memory_reserved(),
                    seconds=elapsed,step=k,total_steps=steps,updated_utc=R.now())
                write(folder/'progress.json',progress);write(ROOT/branch/'status.json',progress)
                write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
                print(key,'time',round(sim.time,6),'cells',len(sim.ids),flush=True);last=elapsed
        assert count==job['event_count'] and len(sim.ids)==job['final_cells'] and not sim.host.divisions
        add_probe('final');required={'initial','final'}|({'active-early','active-mid','active-late','count40','count48','count56','count64'} if branch=='division' else set())
        assert names==required
        save_native(folder,sim);np.savez_compressed(folder/'endpoint-occupied.npz',occupied=sim.occupied.cpu().numpy())
        write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
        write(folder/'lineage.json',sim.host.lineage)
        checks=dict(substep=substep<limits['chemistry_substep_log'],budget=sim.regulatory.max_budget_error<1e-10,
            event=sim.regulatory.max_event_error<limits['event_budget'],birth=sim.regulatory.max_birth_log<limits['birth_log'],
            volume=sim.regulatory.max_volume_adjustment<limits['event_volume_adjustment'])
        write(folder/'continuation.json',resume_record)
        files=['continuation.json','history.json','events.json','mechanical-events.json','lineage.json','native-geometry.npz','initial.npz','final.npz','endpoint-occupied.npz','initial-signature.json','intervention.json']+[path.with_suffix('.live.json').name for path in pending]
        result=dict(job=job,passed=all(checks.values()),checks=checks,substep_log=substep,max_volume_error=maximum,min_radius=minimum,
            probes=probes,required_probes=sorted(required),visited_counts=sorted(visited),formation=formation(history,sim.event_audits),
            inheritance=inheritance(history,sim.regulatory.events,c['chemistry']),late_retention=retention(history,sim.regulatory.events,c['chemistry'],c['selection'],origin=ORIGIN),
            formation_overlap=formation_overlap(history,sim.event_audits),
            continuation=resume_record,seconds=time.monotonic()-start,files={name:R.sha(folder/name) for name in files})
        del sim;sim=None;gc.collect();torch.cuda.empty_cache()
        from adapter import validate_checkpoint
        write(folder/'progress.json',dict(state='checkpoint_validation',job=key,time=END,cells=job['final_cells'],total_probes=len(pending),updated_utc=R.now()))
        result['probes']=[validate_checkpoint(path,limits) for path in pending]
        write(folder/'result.json',result)
        if not result['passed']:raise FloatingPointError('Completed online gates failed')
    except Exception:
        error=traceback.format_exc()
        write(folder/'failure.json',dict(error=error,time=END if sim is None else sim.time,updated_utc=R.now(),
            failed_object_checkpointed=False,gpu_allocated=torch.cuda.memory_allocated(),gpu_reserved=torch.cuda.memory_reserved()))
        if sim is not None:
            # The intact milestones are restart candidates. An interrupted birth
            # can leave mechanical/regulatory IDs inconsistent; never save it.
            write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
        raise
    finally:del sim;gc.collect();torch.cuda.empty_cache()



def audit_report(branch):
    """Reuse the exact numerical audit with bounded JSON-native report writes."""
    import audit
    allowed={ROOT/branch/'pairs/clock.json',ROOT/branch/'review.json'}
    previous=audit.R.write
    def scoped(path,value):
        path=Path(path)
        if path not in allowed or path.exists():
            raise ValueError('Unexpected or existing audit report: '+str(path))
        write(path,value)
    audit.R.write=scoped
    try:return audit.review(branch)
    finally:audit.R.write=previous


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['gpu','reference','review'])
    parser.add_argument('--branch',choices=['no_division','division'],default='division')
    parser.add_argument('--key');args=parser.parse_args()
    if args.action=='gpu':gpu_worker(args.branch,args.key)
    elif args.action=='reference':
        from worker import solve
        solve(args.branch,args.key)
    else:
        audit_report(args.branch)
