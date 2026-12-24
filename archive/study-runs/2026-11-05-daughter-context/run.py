"""Parameterised finite-network state-context assays, with bounded CPU workers."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
import fcntl
import hashlib
import json
from multiprocessing import get_context
import os
import resource
import time
import traceback

import numpy as np
from embryo import regulatory_context as assay

CONFIG=REPO/'docs/daughter_context_config.json'


def read(path):return json.loads(Path(path).read_text())


def now():return datetime.now(timezone.utc).isoformat()


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def write(path,value):
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    path=Path(path);temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(value,indent=2,allow_nan=False,default=scalar)+'\n');temp.replace(path)


def verify(p):
    for path,digest in p['pinned_sha256'].items():assert sha(path)==digest,path


def key(group,clock,case,variant):return f'{group}_{clock}__{case}__{variant}'


def jobs(groups):
    return [dict(key=key(group,clock,case,variant),group=group,clock=clock,case=case,
                 mode='exchange' if pair is not None else case,pair=pair,variant=variant)
        for group,pairs in groups.items() for clock in ('fine','refined')
        for case,pair in [('native',None),('sham',None)]+[(p['key'],p) for p in pairs]
        for variant in assay.VARIANTS]


def prepare():
    c=read(CONFIG);root=Path(c['root']);source=Path(c['source'])
    if root.exists():raise FileExistsError('Preserve existing attempt: '+str(root))
    review_path=REPO/c['source_review'];review=read(review_path);a=read(source/'assessment.json');parent=read(source/'protocol.json')
    assert review['complete'] and review['aggregate_accepted'] and review['history']==1203
    assert a['complete'] and a['aggregate_accepted'] and read(source/'status.json')['state']=='complete_reviewed'
    assert sha(source/'assessment.json')==review['assessment_sha256']
    assert sha(source/'protocol.json')==review['protocol_sha256']==a['protocol_sha256']
    assert sha(review_path.with_suffix('.py'))==review['script_sha256']
    baseline=Path(parent['baseline']);snapshots={};inputs=[review_path,review_path.with_suffix('.py'),source/'assessment.json',source/'protocol.json',source/'status.json']
    for group,count in [('mothers32',32),('daughters64',64)]:
        for clock in ('fine','refined'):
            folder=(baseline if count==32 else source/'division')/f'h1203_{"no_division" if count==32 else "division"}_{clock}'
            checkpoint=folder/'final.npz';assert sha(checkpoint)==review['pinned_sha256'][str(checkpoint)]
            assert sha(folder/'history.json')==review['pinned_sha256'][str(folder/'history.json')]
            s=assay.export_checkpoint(checkpoint);h=read(folder/'history.json')[-1]
            assert s['time']==24. and len(s['ids'])==count and s['addresses']==h['addresses']
            assert s['config']==parent['config']['chemistry']
            for field,observed in [('volumes',h['volumes']),('conductance',h['conductance']),('secretion',h['q']),('uptake',h['u']),
                                   ('raw_amounts',h['paths']['2']['amounts'][0]),('correction',h['paths']['2']['correction'][0])]:
                np.testing.assert_array_equal(s[field],observed)
            assert s['export_relative_change']<=c['limits']['export_relative_change']
            snapshots[group,clock]=s;inputs.extend([checkpoint,folder/'history.json'])
    groups={group:assay.all_pairs(snapshots[group,'refined']) for group in ('mothers32','daughters64')}
    for group in groups:assert groups[group]==assay.all_pairs(snapshots[group,'fine'])
    parent_pairs={(p['N'],p['G']) for p in groups['mothers32']}
    assert all((p['N'][:-1],p['G'][:-1]) in parent_pairs for p in groups['daughters64'])
    inventory=jobs(groups);assert len(inventory)==520
    # The full source history's individual-cell exclusion stays explicit.
    assert not review['whole_tissue_cellwise_qualified'] and not review['selected_daughter_trajectories_qualified']
    files=[CONFIG,REPO/'docs/daughter_context.md',REPO/'tests/test_regulatory_context.py',
           REPO/'tests/test_daughter_context_workflow.py',HERE/'tests.log',*HERE.glob('*.py')]
    for name,module in list(sys.modules.items()):
        f=getattr(module,'__file__',None)
        if name.startswith('embryo') and f and Path(f).suffix=='.py':files.append(Path(f).resolve())
    pins={str(p.resolve()):sha(p) for p in inputs+files}
    root.mkdir();(root/'snapshots').mkdir();(root/'results').mkdir();(root/'sources').mkdir()
    snapshot_files={}
    for (group,clock),s in snapshots.items():
        f=root/'snapshots'/f'{group}_{clock}.json';write(f,s);pins[str(f)]=sha(f);snapshot_files[f'{group}_{clock}']=str(f)
    for f in [CONFIG,REPO/'docs/daughter_context.md',*HERE.glob('*.py')]:(root/'sources'/f.name).write_bytes(f.read_bytes())
    p=dict(config=c,jobs=inventory,pairs=groups,snapshots=snapshot_files,pinned_sha256=pins,created_utc=now(),
        independent_histories=[1203],new_histories=0,source_whole_trajectory_cellwise_qualified=False,
        scope='All reciprocal opposite-profile pairs; finite evolving ligand; frozen 64-cell and matched 32-cell endpoints',
        source_assessment_sha256=sha(source/'assessment.json'),source_review_sha256=sha(review_path),
        source_transient_label_mismatches=review['transient_label_mismatches'],fail_closed=True,next_history_queued=False)
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',completed_integrations=0,total_integrations=520,
        contexts=104,independent_histories=[1203],new_histories=0,protocol_sha256=sha(root/'protocol.json'),updated_utc=now()))
    print(dict(root=str(root),integrations=520,contexts=104,pairs={k:len(v) for k,v in groups.items()},pins=len(pins)),flush=True)


def worker(args):
    resource.setrlimit(resource.RLIMIT_AS,(12*1024**3,12*1024**3))
    job=args['job'];root=Path(args['root']);folder=root/'results';file=folder/(job['key']+'.npz')
    start=time.monotonic()
    try:
        assert not file.exists() and not file.with_suffix('.json').exists()
        for path,digest in args['code_hashes'].items():assert sha(path)==digest,path
        assert sha(args['snapshot'])==args['snapshot_sha256'],'Source snapshot changed'
        snapshot=read(args['snapshot'])
        result=assay.solve(snapshot,job['pair'],job['mode'],args['config'],job['variant'])
        metadata=dict(result['metadata'],job=job,source_snapshot=args['snapshot'],source_snapshot_sha256=args['snapshot_sha256'],
            addresses=snapshot['addresses'],seconds=time.monotonic()-start,completed_utc=now())
        temporary=file.with_suffix('.npz.tmp')
        with temporary.open('wb') as f:np.savez_compressed(f,**{k:v for k,v in result.items() if k!='metadata'},metadata=np.array(json.dumps(metadata)))
        temporary.replace(file)
        report=dict(job=job,passed=True,seconds=metadata['seconds'],file=str(file),sha256=sha(file),metadata=metadata)
        write(file.with_suffix('.json'),report)
        return dict(key=job['key'],seconds=metadata['seconds'],sha256=report['sha256'])
    except Exception:
        write(folder/(job['key']+'.failure.json'),dict(job=job,error=traceback.format_exc(),seconds=time.monotonic()-start,updated_utc=now()))
        raise


def arguments(root,p,job):
    source=p['snapshots'][f'{job["group"]}_{job["clock"]}']
    return dict(root=str(root),job=job,snapshot=source,snapshot_sha256=p['pinned_sha256'][source],config=p['config'],
        code_hashes={f:h for f,h in p['pinned_sha256'].items() if Path(f).suffix=='.py' and Path(f).is_relative_to(REPO)})


def run():
    root=Path(read(CONFIG)['root'])
    with (root/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);p=read(root/'protocol.json');verify(p)
        assert read(root/'status.json')['state']=='prepared'
        start=time.monotonic();done=[]
        def status(state,**extra):write(root/'status.json',dict(state=state,completed_integrations=len(done),total_integrations=len(p['jobs']),
            independent_histories=[1203],new_histories=0,seconds=time.monotonic()-start,updated_utc=now(),**extra))
        try:
            status('running')
            with ProcessPoolExecutor(p['config']['workers'],mp_context=get_context('spawn')) as pool:
                futures={pool.submit(worker,arguments(root,p,j)):j for j in p['jobs']}
                for future in as_completed(futures):
                    result=future.result();done.append(result);status('running',last_completed=result['key'])
                    if len(done)%20==0:print(dict(completed=len(done),total=len(p['jobs']),seconds=time.monotonic()-start),flush=True)
            verify(p);status('independent_saved_array_review')
            from audit import assess
            assessment=assess(root)
            status('complete_reviewed',passed=assessment['audit_integrity_passed'],all_contexts_qualified=assessment['all_contexts_qualified'],
                qualified_contexts=assessment['qualified_contexts'],total_paired_contexts=assessment['total_paired_contexts'],next_history_queued=False)
            print(dict(complete=True,qualified=assessment['qualified_contexts'],total=assessment['total_paired_contexts']),flush=True)
        except Exception:status('failed',passed=False,error=traceback.format_exc());raise


def selftest(root):
    """Exercise actual spawned workers and source-mutation rejection on tiny data."""
    root=Path(root);root.mkdir();(root/'results').mkdir()
    v=np.array([1.,1.4,.8,1.8]);y=np.array([[9.,8.5,.1,.2],[.01,.02,3.,2.],[3.,4.,5.,6.]])
    s=dict(addresses=['00','01','10','11'],ids=[0,1,2,3],time=24.,volumes=v.tolist(),
        conductance=(.01*(np.ones((4,4))-np.eye(4))).tolist(),secretion=(.1*v).tolist(),uptake=(.05*v).tolist(),
        config=dict(eta=.1,theta=.5,alpha=10.,K=.9,tau_g=.1,tau_f=.1,length_squared=.4),
        amounts=(y*np.array([v,v,.1*v])).tolist())
    file=root/'snapshot.json';write(file,s)
    c=dict(duration=.1,interval=.01,max_step=.025,tolerances=dict(tighter=[1e-12,1e-14]),limits=dict(budget=1e-8))
    args=[]
    for mode in ('native','sham','exchange'):
        j=dict(key=mode,mode=mode,pair=assay.all_pairs(s)[0] if mode=='exchange' else None,variant='Radau_tighter')
        args.append(dict(root=str(root),job=j,snapshot=str(file),snapshot_sha256=sha(file),config=c,code_hashes={str(Path(__file__).resolve()):sha(__file__)}))
    with ProcessPoolExecutor(2,mp_context=get_context('spawn')) as pool:
        result=list(pool.map(worker,args))
    assert len(result)==3
    with np.load(root/'results/native.npz') as a,np.load(root/'results/sham.npz') as b:
        for name in ('times','concentrations','budgets','internal_times','internal_amount_states'):np.testing.assert_array_equal(a[name],b[name])
    args[0]['job']=dict(args[0]['job'],key='mutation')
    file.write_text(file.read_text()+'\n')
    try:worker(args[0])
    except AssertionError:pass
    else:raise AssertionError('Source mutation was accepted')
    # Also exercise the complete assessment on a tiny 2-to-4 analogue, with
    # every solver/formulation, both clocks and all reciprocal recipients.
    audit_root=root/'audit';audit_root.mkdir();(audit_root/'results').mkdir();(audit_root/'snapshots').mkdir()
    snapshots={};pins={str(Path(__file__).resolve()):sha(__file__)};groups={}
    for group,addresses,volumes,profiles in [
        ('mothers32',['0','1'],[1.,1.4],[[9.,.1],[.01,3.],[3.,5.]]),
        ('daughters64',['00','01','10','11'],[.5,.5,.7,.7],[[9.,9.,.1,.1],[.01,.01,3.,3.],[3.,3.,5.,5.]])]:
        v=np.array(volumes);n=len(v)
        small=dict(addresses=addresses,ids=list(range(n)),time=24.,volumes=v.tolist(),
            conductance=(.01*(np.ones((n,n))-np.eye(n))).tolist(),secretion=(.1*v).tolist(),uptake=(.05*v).tolist(),
            config=s['config'],amounts=(np.array(profiles)*np.array([v,v,.1*v])).tolist())
        groups[group]=assay.all_pairs(small)
        for clock in ('fine','refined'):
            file=audit_root/'snapshots'/f'{group}_{clock}.json';write(file,small)
            snapshots[f'{group}_{clock}']=str(file);pins[str(file)]=sha(file)
    settings=dict(duration=.1,interval=.01,final_window=.05,max_step=.025,
        tolerances=dict(original=[1e-10,1e-12],tighter=[1e-12,1e-14]),
        limits=dict(budget=1e-8,solver_log=1e-5,source_clock_log=.01),effect_floor=.01,numerical_factor=5.)
    p=dict(config=settings,pairs=groups,snapshots=snapshots,pinned_sha256=pins,jobs=jobs(groups))
    write(audit_root/'protocol.json',p)
    with ProcessPoolExecutor(2,mp_context=get_context('spawn')) as pool:
        list(pool.map(worker,[arguments(audit_root,p,j) for j in p['jobs']]))
    from audit import assess
    checked=assess(audit_root)
    assert checked['audit_integrity_passed'] and checked['all_contexts_qualified'] and checked['integrations']==70
    assert len(checked['targets'])==6 and len(checked['matched_generation_comparisons'])==4
    print(dict(spawned_workers_passed=True,source_mutation_rejected=True,full_assessment_passed=True),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run','selftest']);parser.add_argument('--root')
    args=parser.parse_args()
    if args.action=='prepare':prepare()
    elif args.action=='run':run()
    else:selftest(args.root)
