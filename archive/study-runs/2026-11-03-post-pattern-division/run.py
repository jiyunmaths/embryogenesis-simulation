"""Bounded two-family post-pattern mitosis, using accepted source checkpoints."""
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
OLD=HERE.with_name('2026-11-02-fresh-regulatory-1203')
spec=importlib.util.spec_from_file_location('accepted_fresh_history',OLD/'run.py')
C=importlib.util.module_from_spec(spec);spec.loader.exec_module(C)
R=C.R
HISTORY=1203
SOURCE=C.ROOT/'material'
ROOT=C.ROOT.with_name('fresh-regulatory-post-pattern-division')
BASE=ROOT/'no_division'
BRANCHES=('no_division','division')
from embryo.post_pattern_assays import select_mothers,comparable_signature,retention,no_division_comparison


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
            j=deepcopy(source);j.update(branch=branch,key=f'h1203_{branch}_{source["clock"]}',
                source=str(SOURCE/source['key']),event_count=31+(2 if branch=='division' else 0),
                final_cells=34 if branch=='division' else 32,observation_count=201)
            j['mechanical_config']['max_cells']=34;jobs.append(j)
    refs=C.C.reference_jobs(jobs)
    for ref in refs:
        job=next(j for j in jobs if j['key']==ref['source'])
        ref.update(event_count=job['event_count'],observation_count=201)
    return jobs,refs


def source_inputs():
    accepted=R.read(C.ROOT/'assessment.json');assert accepted['complete'] and accepted['aggregate_accepted']
    file=Path(accepted['branches']['material']['file']);assert R.sha(file)==accepted['branches']['material']['sha256']
    audit=R.read(file);assert audit['aggregate_accepted'] and audit['cell_specific_claims_qualified']
    histories={clock:R.read(SOURCE/f'h1203_material_{clock}/history.json') for clock in ('fine','refined')}
    selected=select_mothers(histories)
    files=[C.ROOT/'assessment.json',C.ROOT/'protocol.json',file,SOURCE/'protocol.json']
    for clock in histories:
        folder=SOURCE/f'h1203_material_{clock}'
        for name in ('final.npz','history.json','result.json'):
            f=folder/name;assert R.sha(f)==audit['pinned_sha256'][str(f)];files.append(f)
    return selected,files


def prepare():
    if ROOT.exists():raise FileExistsError('Preserve earlier attempts: '+str(ROOT))
    selected,inputs=source_inputs();preflight=R.read(HERE/'preflight.json');assert preflight['passed']
    reference_check=R.read(HERE/'reference-check.json');assert reference_check['passed']
    R.verify(dict(pinned_sha256=reference_check['source_hashes']))
    assert selected==preflight['selection'];R.verify(dict(pinned_sha256=preflight['source_hashes']))
    jobs,refs=inventory();config=deepcopy(R.read(SOURCE/'protocol.json')['config'])
    config.update(root=str(ROOT),origin=24.,duration=6.,end=30.,interval=.15,checkpoint_interval=1.5,workers=2,
        branches={b:dict(cg=.25,ca=.35,chi=0.) for b in BRANCHES},selection=selected)
    files=inputs+list(HERE.glob('*.py'))+[HERE/'preflight.json',HERE/'tests.log',
        HERE/'reference-check.json',HERE/'reference-tests.log',
        REPO/'docs/post_pattern_division.md',REPO/'tests/test_post_pattern_division.py',REPO/'tests/test_post_pattern_reference.py',
        REPO/'embryo/post_pattern_gpu.py',REPO/'embryo/post_pattern_assays.py']
    pins=dict(preflight['source_hashes']);pins.update({str(f):R.sha(f) for f in files})
    p=dict(created_utc=R.now(),config=config,jobs=jobs,references=refs,independent_histories=[1203],new_histories=0,
        source_branch='material',baseline=str(BASE),scope='Two resolved mothers; 32-to-34 pilot and no-division control',
        fail_closed=True,next_history_queued=False,force_equations_changed=False,pinned_sha256=pins)
    R.verify(p);ROOT.mkdir();(ROOT/'sources').mkdir()
    for f in files:
        if f.parent==HERE or f==REPO/'docs/post_pattern_division.md':(ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    write(ROOT/'protocol.json',p)
    for branch in BRANCHES:
        root=ROOT/branch;root.mkdir();(root/'pairs').mkdir();(root/'references').mkdir()
        write(root/'protocol.json',dict(p,jobs=[j for j in jobs if j['branch']==branch]))
        write(root/'references/protocol.json',dict(chemistry=config['chemistry'],limits=config['limits'],jobs=[j for j in refs if j['branch']==branch]))
    write(ROOT/'status.json',dict(state='prepared',completed_paths=0,total_paths=4,completed_references=0,total_references=16,
        protocol_sha256=R.sha(ROOT/'protocol.json'),updated_utc=R.now()))
    print(dict(prepared=str(ROOT),paths=4,references=16,selection=selected,pins=len(pins)),flush=True)


def probe(sim,path,limits):
    import gc,copy,torch
    from embryo.post_pattern_gpu import PostPatternGpu
    from embryo.fresh_regulatory_assays import exact_state,prefix_errors
    start=time.monotonic();sim.checkpoint(path);a=copy.deepcopy(sim);b=PostPatternGpu.restore(path)
    exact_state(a,b,full_native=True);assert a.post_spec==b.post_spec
    for _ in range(8):a.step();b.step();exact_state(a,b)
    del a,b;gc.collect();torch.cuda.empty_cache()
    a=PostPatternGpu.restore(path);b=PostPatternGpu.restore(path);b.original_spatial=True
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
    from embryo.post_pattern_gpu import PostPatternGpu
    from embryo.fresh_regulatory_assays import observe,event_gate,save_native,formation,inheritance
    torch.set_num_threads(1);p=R.read(ROOT/branch/'protocol.json');R.verify(p);c=p['config'];limits=c['limits']
    assert os.environ['CUDA_VISIBLE_DEVICES']==c['gpu_uuid']
    job=next(j for j in p['jobs'] if j['key']==key);src=Path(job['source']);folder=ROOT/branch/key;folder.mkdir()
    selected=[s['address'] for s in c['selection']];sim=PostPatternGpu.from_fresh(src/'final.npz',branch,selected)
    start=time.monotonic();last=0.;probes=[];names=set();visited={32};history=R.read(src/'history.json');history.pop()
    old=R.read(src/'result.json');maximum=old['max_volume_error'];minimum=old['min_radius'];substep=old['substep_log'];count=31
    every=round(c['interval']/sim.config.dt);steps=round(c['duration']/sim.config.dt);checkpoint_every=round(c['checkpoint_interval']/sim.config.dt)
    def add_probe(name):
        probes.append(probe(sim,folder/(name+'.npz'),limits));names.add(name)
    try:
        sig=signature(sim);write(folder/'initial-signature.json',sig)
        expected=R.read(HERE/'preflight.json')['signatures'][key];assert sig==expected
        if branch=='division':assert initial_state(sig)==initial_state(R.read(BASE/f'h1203_no_division_{job["clock"]}/initial-signature.json'))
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
                if sim.host.divisions and sim.time>=24.6-1e-12 and 'active' not in names:add_probe('active')
                if len(sim.ids)>32 and 'count'+str(len(sim.ids)) not in names:add_probe('count'+str(len(sim.ids)))
                if sim.time>=27. and count!=33:raise FloatingPointError('Registered cleavage deadline missed; preserve without extension')
            if k%every==0:
                row=observe(sim,c['chemistry']);history.append(row)
                substep=max(substep,R.logerr(np.array(row['paths']['1']['concentrations']),np.array(row['paths']['2']['concentrations'])))
                if substep>=limits['chemistry_substep_log']:raise FloatingPointError('Chemical substep comparison failed')
            if k and k%checkpoint_every==0 and k!=steps:sim.checkpoint(folder/'latest.npz')
            elapsed=time.monotonic()-start
            if elapsed-last>=30 or k==steps:
                progress=dict(state='gpu_running',job=key,clock=job['clock'],time=sim.time,origin=24.,end=30.,
                    cells=len(sim.ids),completed_new_divisions=count-31,active_divisions=len(sim.host.divisions),
                    seconds=elapsed,step=k,total_steps=steps,updated_utc=R.now())
                write(folder/'progress.json',progress);write(ROOT/branch/'status.json',progress)
                write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
                print(key,'time',round(sim.time,6),'cells',len(sim.ids),flush=True);last=elapsed
        assert count==job['event_count'] and len(sim.ids)==job['final_cells'] and not sim.host.divisions
        add_probe('final');required={'initial','final'}|({'active','count34'} if branch=='division' else set())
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
            inheritance=inheritance(history,sim.regulatory.events,c['chemistry']),late_retention=retention(history,sim.regulatory.events,c['chemistry'],c['selection']),
            seconds=time.monotonic()-start,files={name:R.sha(folder/name) for name in files})
        write(folder/'result.json',result)
        if not result['passed']:raise FloatingPointError('Completed online gates failed')
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),time=sim.time,updated_utc=R.now()))
        write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
        sim.checkpoint(folder/'failure.npz');save_native(folder,sim);raise
    finally:del sim;gc.collect();torch.cuda.empty_cache()


def run():
    with (ROOT/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);p=R.read(ROOT/'protocol.json');R.verify(p)
        assert R.read(ROOT/'status.json')['state']=='prepared'
        start=time.monotonic();done=[];refs=[];audited=[]
        def status(state,**extra):write(ROOT/'status.json',dict(state=state,completed_paths=len(done),total_paths=4,
            completed_references=len(refs),total_references=16,reviewed_branches=list(audited),independent_histories=[1203],new_histories=0,
            seconds=time.monotonic()-start,updated_utc=R.now(),**extra))
        def child(action,b,key=None):
            cmd=[sys.executable,'-u',str(HERE/'run.py'),action,'--branch',b]
            if key:cmd+=['--key',key]
            env=dict(os.environ)
            if action!='gpu':env['CUDA_VISIBLE_DEVICES']=''
            subprocess.run(cmd,cwd=REPO,env=env,check=True)
        try:
            for b in BRANCHES:
                for j in [x for x in p['jobs'] if x['branch']==b]:
                    status('gpu_running',branch=b,job=j['key'],progress_file=str(ROOT/b/j['key']/'progress.json'))
                    child('gpu',b,j['key']);done.append(j['key'])
                status('cpu_reference',branch=b)
                with ThreadPoolExecutor(2) as pool:
                    futures={pool.submit(child,'reference',b,j['key']):j for j in p['references'] if j['branch']==b}
                    for f in as_completed(futures):f.result();refs.append(futures[f]['key']);status('cpu_reference',branch=b)
                status('saved_data_review',branch=b);child('review',b)
                assert R.read(ROOT/b/'review.json')['aggregate_accepted'];audited.append(b)
            reports={b:dict(file=str(ROOT/b/'review.json'),sha256=R.sha(ROOT/b/'review.json')) for b in BRANCHES}
            R.verify(p);write(ROOT/'assessment.json',dict(complete=True,aggregate_accepted=True,independent_histories=[1203],new_histories=0,
                branches=reports,completed_gpu_paths=4,completed_cpu_references=16,protocol_sha256=R.sha(ROOT/'protocol.json'),
                biological_identity_established=False,completed_utc=R.now(),next_history_queued=False))
            status('complete_reviewed',passed=True,next_history_queued=False)
        except Exception:status('failed',passed=False,error=traceback.format_exc());raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run','gpu','reference','review'])
    parser.add_argument('--branch',choices=BRANCHES);parser.add_argument('--key');args=parser.parse_args()
    if args.action=='prepare':prepare()
    elif args.action=='run':run()
    elif args.action=='gpu':gpu_worker(args.branch,args.key)
    elif args.action=='reference':
        from worker import solve
        solve(args.branch,args.key)
    else:
        from review import review
        review(args.branch)
