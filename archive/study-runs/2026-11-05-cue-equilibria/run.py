"""Bounded steady-state/root/spectrum analysis, without new time integration."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[2];sys.path.insert(0,str(REPO))
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
import fcntl
import hashlib
import json
from multiprocessing import get_context
import resource
import time
import traceback
import numpy as np
from embryo.regulatory_equilibria import FrozenEquilibria,local_passage
from embryo.regulatory_context import VARIANTS

CONFIG=REPO/'docs/cue_equilibria_config.json'


def read(path):return json.loads(Path(path).read_text())
def now():return datetime.now(timezone.utc).isoformat()
def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def write(path,value):
    def scalar(x):
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x).__name__)
    path=Path(path);temp=path.with_suffix(path.suffix+'.tmp');temp.write_text(json.dumps(value,indent=2,allow_nan=False,default=scalar)+'\n');temp.replace(path)
def verify(p):
    for f,h in p['pinned_sha256'].items():
        if sha(f)!=h:raise ValueError('Pinned file changed: '+f)
def jobs():
    return [dict(key=f'{group}_{clock}',group=group,clock=clock) for group in ('mothers32','daughters64') for clock in ('fine','refined')]


def prepare():
    c=read(CONFIG);root=Path(c['root']);source=Path(c['source']);rfile=REPO/c['source_review']
    if root.exists():raise FileExistsError('Preserve earlier attempt: '+str(root))
    a=read(source/'assessment.json');parent=read(source/'protocol.json');r=read(rfile)
    assert read(source/'status.json')['state']=='complete_reviewed' and a['all_contexts_qualified']
    assert r['complete'] and r['primary_outcomes_verified'] and r['independent_histories']==[1203]
    assert sha(source/'assessment.json')==r['assessment_sha256'] and sha(source/'protocol.json')==r['protocol_sha256']==a['protocol_sha256']
    assert sha(rfile.with_suffix('.py'))==r['script_sha256'] and a['native_sham_exact']
    inputs=[source/'assessment.json',source/'protocol.json',rfile,rfile.with_suffix('.py')];snapshots={};trajectories={}
    for j in jobs():
        file=Path(parent['snapshots'][j['key']]);assert sha(file)==parent['pinned_sha256'][str(file)]
        snapshots[j['key']]=str(file);inputs.append(file)
        for case in ('native','high','low'):
            for v in VARIANTS:
                key=f'{j["key"]}__{case}__{v}';f=source/'results'/(key+'.npz')
                assert sha(f)==a['output_sha256'][str(f)]
                trajectories[key]=str(f);inputs.append(f)
    files=[CONFIG,REPO/'docs/cue_equilibria.md',REPO/'tests/test_regulatory_equilibria.py',HERE/'tests.log',*HERE.glob('*.py')]
    for name,module in list(sys.modules.items()):
        f=getattr(module,'__file__',None)
        if name.startswith('embryo') and f and Path(f).suffix=='.py':files.append(Path(f).resolve())
    pins={str(f.resolve()):sha(f) for f in inputs+files}
    root.mkdir();(root/'results').mkdir();(root/'sources').mkdir()
    for f in [CONFIG,REPO/'docs/cue_equilibria.md',*HERE.glob('*.py')]:(root/'sources'/f.name).write_bytes(f.read_bytes())
    p=dict(config=c,jobs=jobs(),snapshots=snapshots,trajectories=trajectories,pinned_sha256=pins,created_utc=now(),
        endpoint_searches=60,intermediate_searches=4,independent_histories=[1203],new_histories=0,new_time_integrations=0,
        original_moving_trajectory_exclusion_retained=True,next_history_queued=False)
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',completed_contexts=0,total_contexts=4,updated_utc=now()))
    print(dict(root=str(root),contexts=4,endpoint_searches=60,intermediate_searches=4,new_time_integrations=0),flush=True)


def worker(args):
    resource.setrlimit(resource.RLIMIT_AS,(12*1024**3,12*1024**3));start=time.monotonic();j=args['job'];root=Path(args['root']);file=root/'results'/(j['key']+'.npz')
    try:
        assert not file.exists() and not file.with_suffix('.json').exists()
        for f,h in args['hashes'].items():assert sha(f)==h,'Pinned input changed: '+f
        s=read(args['snapshot']);model=FrozenEquilibria(s);c=args['config'];arrays={};reports={}
        intermediate,ieig,idata=model.candidate(model.intermediate_seed(),c)
        arrays['intermediate']=intermediate;arrays['intermediate_eigenvalues']=ieig
        idata['intermediate_profile_confirmed']=bool(all(np.all(np.asarray(v)==0) for v in idata['profiles'].values()))
        reports['intermediate']=idata
        for case in ('native','high','low'):
            for v in VARIANTS:
                key=case+'__'+v
                with np.load(args['trajectories'][key],allow_pickle=False) as z:
                    y=z['concentrations'].copy();t=z['times'].copy()
                endpoint=y[-1].ravel();ed,eeig,eJ=model.diagnostics(endpoint,c)
                candidate,eig,d=model.candidate(endpoint[:model.n],c)
                arrays[key+'__root']=candidate;arrays[key+'__eigenvalues']=eig;arrays[key+'__endpoint']=endpoint
                passage=local_passage(model,intermediate,t,y,c) if case!='native' and idata['accepted'] and idata['intermediate_profile_confirmed'] else None
                reports[key]=dict(root=d,endpoint=ed,distance_to_root=float(abs(np.log(endpoint/candidate)).max()),
                    local_passage=passage,source_trajectory=args['trajectories'][key])
        temp=file.with_suffix('.npz.tmp')
        with temp.open('wb') as f:np.savez_compressed(f,**arrays)
        temp.replace(file);report=dict(job=j,seconds=time.monotonic()-start,reports=reports,sha256=sha(file),snapshot=args['snapshot'])
        write(file.with_suffix('.json'),report);return dict(key=j['key'],seconds=report['seconds'])
    except Exception:
        write(file.with_suffix('.failure.json'),dict(job=j,error=traceback.format_exc()));raise


def arguments(root,p,j):
    snapshot=p['snapshots'][j['key']];trajectories={f'{case}__{v}':p['trajectories'][f'{j["key"]}__{case}__{v}'] for case in ('native','high','low') for v in VARIANTS}
    hashes={f:h for f,h in p['pinned_sha256'].items() if Path(f).suffix=='.py' or f==snapshot or f in trajectories.values()}
    return dict(root=str(root),job=j,snapshot=snapshot,trajectories=trajectories,hashes=hashes,config=p['config'])


def run():
    root=Path(read(CONFIG)['root'])
    with (root/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);p=read(root/'protocol.json');verify(p)
        assert read(root/'status.json')['state']=='prepared';start=time.monotonic();done=[]
        def status(state,**extra):write(root/'status.json',dict(state=state,completed_contexts=len(done),total_contexts=len(p['jobs']),
            seconds=time.monotonic()-start,updated_utc=now(),independent_histories=[1203],new_time_integrations=0,**extra))
        try:
            status('running')
            with ProcessPoolExecutor(min(len(p['jobs']),p['config']['workers']),mp_context=get_context('spawn')) as pool:
                for f in as_completed([pool.submit(worker,arguments(root,p,j)) for j in p['jobs']]):
                    done.append(f.result());status('running',last_completed=done[-1]['key']);print(done[-1],flush=True)
            verify(p);status('saved_array_audit')
            from audit import assess
            a=assess(root);status('complete_reviewed',integrity_passed=True,accepted_roots=a['accepted_roots'],total_roots=a['total_roots'])
            print(dict(complete=True,summary=a['summary']),flush=True)
        except Exception:status('failed',error=traceback.format_exc());raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);args=parser.parse_args()
    prepare() if args.action=='prepare' else run()
