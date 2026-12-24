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
                source=str(SOURCE/source['key']),event_count=31+(32 if branch=='division' else 0),
                final_cells=64 if branch=='division' else 32,observation_count=161)
            j['mechanical_config']['max_cells']=64;jobs.append(j)
    refs=C.C.C.reference_jobs(jobs)
    for ref in refs:
        job=next(j for j in jobs if j['key']==ref['source'])
        ref.update(event_count=job['event_count'],observation_count=161)
    return jobs,refs


def source_inputs():
    accepted=R.read(SOURCE.parent/'assessment.json');assert accepted['complete'] and accepted['aggregate_accepted']
    report=SOURCE/'review.json';assert R.sha(report)==accepted['branches']['material']['sha256']
    audit=R.read(report);assert audit['aggregate_accepted'] and audit['cell_specific_claims_qualified']
    parent=R.read(ENTRY.parent/'assessment.json');assert parent['complete'] and parent['aggregate_accepted']
    validation=R.read(ENTRY.parent/'source-validation.json');assert validation['passed']
    assert R.sha(ENTRY.parent/'source-validation.json')==parent['source_validation_sha256']
    histories={clock:R.read(ENTRY/clock/'history.json') for clock in ('fine','refined')}
    for h in histories.values():
        row=h[-1]
        assert row['time']==ORIGIN and len(row['ids'])==32 and not row['dividing_ids']
        assert sorted(row['addresses'])==ADDRESSES
        assert all(all(x==0 for x in labels) for labels in row['profiles'].values())
    selected=[dict(address=a,source_label=0) for a in ADDRESSES]
    files=[SOURCE.parent/'assessment.json',SOURCE/'protocol.json',report,
        ENTRY.parent/'assessment.json',ENTRY.parent/'source-validation.json']
    for clock in histories:
        for name in ('final.npz','result.json','history.json','native-geometry.npz'):
            f=ENTRY/clock/name;assert R.sha(f)==validation['pinned_sha256'][str(f)];files.append(f)
        folder=SOURCE/f'h1203_material_{clock}'
        for name in ('final.npz','history.json','endpoint-occupied.npz','result.json'):
            f=folder/name;assert R.sha(f)==audit['pinned_sha256'][str(f)];files.append(f)
    return selected,files


def prepare():
    if ROOT.exists():raise FileExistsError('Preserve earlier attempts: '+str(ROOT))
    selected,inputs=source_inputs();preflight=R.read(HERE/'preflight.json');assert preflight['passed']
    assert selected==preflight['selection'];R.verify(dict(pinned_sha256=preflight['source_hashes']))
    jobs,refs=inventory();config=deepcopy(R.read(SOURCE/'protocol.json')['config'])
    config.update(root=str(ROOT),origin=ORIGIN,duration=DURATION,end=END,interval=.15,checkpoint_interval=1.5,workers=2,
        branches={b:dict(cg=.25,ca=.35,chi=0.) for b in BRANCHES},selection=selected,
        due=DUE,cleavage_deadline=EXPERIMENT['cleavage_deadline'],
        schedule_seed=EXPERIMENT['schedule_seed'],
        source_cell_specific_claims_qualified=R.read(SOURCE/'review.json')['cell_specific_claims_qualified'])
    files=inputs+list(HERE.glob('*.py'))+[HERE/'preflight.json',HERE/'tests.log',
        HERE/'experiment.json',REPO/'docs/whole_generation_formation.md',REPO/'tests/test_proliferation.py',
        REPO/'embryo/proliferation_gpu.py',REPO/'embryo/proliferation_assays.py',REPO/'embryo/proliferation_validation.py',
        HERE/'memory-probe.json',REPO/'embryo/formation_division_assays.py',
        REPO/'embryo/post_pattern_gpu.py',REPO/'embryo/formation_division_gpu.py']
    pins=dict(preflight['source_hashes']);pins.update({str(f):R.sha(f) for f in files})
    p=dict(created_utc=R.now(),config=config,jobs=jobs,references=refs,independent_histories=[HISTORY],new_histories=0,
        source_branch='material',baseline=str(BASE),scope='All 32 starting mothers; one additional asynchronous generation',
        source_preparations=0,source_preparation_required=False,fail_closed=True,next_history_queued=False,
        force_equations_changed=False,pinned_sha256=pins)
    R.verify(p);ROOT.mkdir();(ROOT/'sources').mkdir();(ROOT/'validation').mkdir()
    for f in files:
        if f.parent==HERE or f in (REPO/'docs/whole_generation_formation.md',HERE/'experiment.json'):(ROOT/'sources'/f.name).write_bytes(f.read_bytes())
    write(ROOT/'protocol.json',p)
    for branch in BRANCHES:
        root=ROOT/branch;root.mkdir();(root/'pairs').mkdir();(root/'references').mkdir()
        write(root/'protocol.json',dict(p,jobs=[j for j in jobs if j['branch']==branch]))
        write(root/'references/protocol.json',dict(chemistry=config['chemistry'],limits=config['limits'],jobs=[j for j in refs if j['branch']==branch]))
    write(ROOT/'status.json',dict(state='prepared',completed_source_preparations=0,total_source_preparations=0,
        completed_paths=0,total_paths=4,completed_references=0,total_references=16,
        protocol_sha256=R.sha(ROOT/'protocol.json'),updated_utc=R.now()))
    print(dict(prepared=str(ROOT),source_preparations=0,paths=4,references=16,selection=selected,pins=len(pins)),flush=True)


def validate_sources():
    import gc,numpy as np,torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.proliferation_gpu import ProliferationGpu as FormationDivisionGpu
    from embryo.fresh_regulatory_assays import exact_state
    torch.set_num_threads(1);p=R.read(ROOT/'protocol.json');R.verify(p);selected=[r['address'] for r in p['config']['selection']]
    signatures={};probes=[];pins={}
    for clock in ('fine','refined'):
        folder=ENTRY/clock;r=R.read(folder/'result.json');assert r['passed']
        for name,digest in r['files'].items():assert R.sha(folder/name)==digest;pins[str(folder/name)]=digest
        pins[str(folder/'result.json')]=R.sha(folder/'result.json')
        source=folder/'final.npz';a=FreshRegulatoryGpu.restore(source);a.host.due[:]=np.inf
        b=FormationDivisionGpu.from_fresh(source,'no_division',selected,origin=ORIGIN,due=DUE)
        exact_state(a,b,full_native=True)
        for _ in range(8):a.step();b.step();exact_state(a,b)
        del a,b;gc.collect();torch.cuda.empty_cache()
        for branch in BRANCHES:
            sim=FormationDivisionGpu.from_fresh(source,branch,selected,origin=ORIGIN,due=DUE);key=f'h1203_{branch}_{clock}';signatures[key]=signature(sim)
            if branch=='division':assert initial_state(signatures[key])==initial_state(signatures[f'h1203_no_division_{clock}'])
            else:probes.append(probe(sim,ROOT/'validation'/(clock+'.npz'),p['config']['limits']))
            del sim;gc.collect();torch.cuda.empty_cache()
    write(ROOT/'source-validation.json',dict(passed=True,signatures=signatures,probes=probes,pinned_sha256=pins,
        original_continuation_exact=True,checked_utc=R.now()))

def save_probe(sim,path):
    from embryo.proliferation_validation import fingerprint
    sim.checkpoint(path);write(path.with_suffix('.live.json'),fingerprint(sim))


def probe(sim,path,limits):
    from embryo.proliferation_validation import validate_checkpoint
    save_probe(sim,path)
    return validate_checkpoint(path,limits)


def gpu_worker(branch,key):
    import gc,numpy as np,torch
    from embryo.proliferation_gpu import ProliferationGpu as FormationDivisionGpu
    from embryo.fresh_regulatory_assays import observe,event_gate,save_native,formation,inheritance
    torch.set_num_threads(1);p=R.read(ROOT/branch/'protocol.json');R.verify(p);c=p['config'];limits=c['limits']
    assert os.environ['CUDA_VISIBLE_DEVICES']==c['gpu_uuid']
    job=next(j for j in p['jobs'] if j['key']==key);src=Path(job['source']);folder=ROOT/branch/key;folder.mkdir()
    selected=[s['address'] for s in c['selection']];sim=FormationDivisionGpu.from_fresh(ENTRY/job['clock']/'final.npz',branch,selected,origin=ORIGIN,due=DUE)
    start=time.monotonic();last=0.;probes=[];pending=[];names=set();visited={32};history=R.read(ENTRY/job['clock']/'history.json');history.pop()
    old=R.read(ENTRY/job['clock']/'result.json');maximum=old['max_volume_error'];minimum=old['min_radius'];substep=old['substep_log'];count=31
    every=round(c['interval']/sim.config.dt);steps=round(c['duration']/sim.config.dt);checkpoint_every=round(c['checkpoint_interval']/sim.config.dt)
    def add_probe(name):
        path=folder/(name+'.npz');save_probe(sim,path);pending.append(path);names.add(name)
    try:
        sig=signature(sim);write(folder/'initial-signature.json',sig)
        expected=R.read(ROOT/'source-validation.json')['signatures'][key];assert sig==expected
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
                for label,after in [('active-early',16.8),('active-mid',18.),('active-late',19.5)]:
                    if sim.host.divisions and sim.time>=after-1e-12 and label not in names:add_probe(label)
                for n in (40,48,56,64):
                    if len(sim.ids)==n and 'count'+str(n) not in names:add_probe('count'+str(n))
                if sim.time>=c['cleavage_deadline'] and count!=63:
                    raise FloatingPointError('Registered generation deadline missed; preserve without extension')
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
        add_probe('final');required={'initial','final'}|({'active-early','active-mid','active-late','count40','count48','count56','count64'} if branch=='division' else set())
        assert names==required
        save_native(folder,sim);np.savez_compressed(folder/'endpoint-occupied.npz',occupied=sim.occupied.cpu().numpy())
        write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
        write(folder/'lineage.json',sim.host.lineage)
        checks=dict(substep=substep<limits['chemistry_substep_log'],budget=sim.regulatory.max_budget_error<1e-10,
            event=sim.regulatory.max_event_error<limits['event_budget'],birth=sim.regulatory.max_birth_log<limits['birth_log'],
            volume=sim.regulatory.max_volume_adjustment<limits['event_volume_adjustment'])
        files=['history.json','events.json','mechanical-events.json','lineage.json','native-geometry.npz','initial.npz','final.npz','endpoint-occupied.npz','initial-signature.json']+[path.with_suffix('.live.json').name for path in pending]
        result=dict(job=job,passed=all(checks.values()),checks=checks,substep_log=substep,max_volume_error=maximum,min_radius=minimum,
            probes=probes,required_probes=sorted(required),visited_counts=sorted(visited),formation=formation(history,sim.event_audits),
            inheritance=inheritance(history,sim.regulatory.events,c['chemistry']),late_retention=retention(history,sim.regulatory.events,c['chemistry'],c['selection'],origin=ORIGIN),
            formation_overlap=formation_overlap(history,sim.event_audits),
            seconds=time.monotonic()-start,files={name:R.sha(folder/name) for name in files})
        del sim;sim=None;gc.collect();torch.cuda.empty_cache()
        from embryo.proliferation_validation import validate_checkpoint
        write(folder/'progress.json',dict(state='checkpoint_validation',job=key,time=END,cells=job['final_cells'],total_probes=len(pending),updated_utc=R.now()))
        result['probes']=[validate_checkpoint(path,limits) for path in pending]
        write(folder/'result.json',result)
        if not result['passed']:raise FloatingPointError('Completed online gates failed')
    except Exception:
        write(folder/'failure.json',dict(error=traceback.format_exc(),time=END if sim is None else sim.time,updated_utc=R.now()))
        if sim is not None:
            write(folder/'history.json',history);write(folder/'events.json',sim.regulatory.events);write(folder/'mechanical-events.json',sim.event_audits)
            sim.checkpoint(folder/'failure.npz');save_native(folder,sim)
        raise
    finally:del sim;gc.collect();torch.cuda.empty_cache()


def original_control_comparison():
    import gc,numpy as np,torch
    from embryo.proliferation_gpu import ProliferationGpu as FormationDivisionGpu
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import exact_state
    checks={}
    for clock in ('fine','refined'):
        src=SOURCE/f'h1203_material_{clock}';folder=BASE/f'h1203_no_division_{clock}'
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
            completed_source_preparations=len(prepared),total_source_preparations=0,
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
                branches=reports,completed_source_preparations=0,completed_gpu_paths=4,completed_cpu_references=16,
                source_validation_sha256=R.sha(ROOT/'source-validation.json'),
                original_reproduction_sha256=R.sha(BASE/'original-reproduction.json'),
                formation_during_division=science['pair_overlap'],protocol_sha256=R.sha(ROOT/'protocol.json'),
                biological_identity_established=False,completed_utc=R.now(),next_history_queued=False))
            status('complete_reviewed',passed=True,next_history_queued=False)
        except Exception:status('failed',passed=False,error=traceback.format_exc());raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run','gpu','reference','review','validate-source','compare-original'])
    parser.add_argument('--branch',choices=BRANCHES);parser.add_argument('--key');args=parser.parse_args()
    if args.action=='prepare':prepare()
    elif args.action=='run':run()
    elif args.action=='gpu':gpu_worker(args.branch,args.key)
    elif args.action=='validate-source':validate_sources()
    elif args.action=='compare-original':original_control_comparison()
    elif args.action=='reference':
        from worker import solve
        solve(args.branch,args.key)
    else:
        from review import review
        review(args.branch)
