"""Registered finite-reservoir pulse/withdrawal assay, bounded CPU execution."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent; REPO=HERE.parents[2]
sys.path.insert(0,str(REPO))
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
from scipy.sparse.linalg import expm_multiply
from embryo import regulatory_cue as assay
from embryo.regulatory_response import network

CONFIG=REPO/'docs/sustained_cue_config.json'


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
    for path,digest in p['pinned_sha256'].items():
        if sha(path)!=digest:raise ValueError('Pinned file changed: '+path)
def jobs():
    return [dict(key=f'{g}_{clock}__{case}__{v}',group=g,clock=clock,case=case,variant=v)
        for g in ('mothers32','daughters64') for clock in ('fine','refined')
        for case in ('native','sham','high','low') for v in assay.VARIANTS]


def envelope(snapshot,c):
    """Linear comparison bounds: 0 <= N <= max(alpha, initial N).

    No nonlinear N/G assay is run to select a dose. These cooperative linear
    systems bound the field under zero and maximal endogenous production.
    Saved finite-grid bounds are a delivery design diagnostic, not final acceptance.
    """
    m=network(snapshot);n=m.n;E=m.capacities;C=c['reservoir_capacity_ratio']*E.sum()
    k=c['exchange_rate']*E;g=np.asarray(snapshot['conductance']);L=np.diag(g.sum(1))-g
    cfg=snapshot['config'];loss=cfg['theta']*E+np.asarray(snapshot['uptake'])
    A=np.zeros((n+2,n+2));A[:n,:n]=-(np.diag(loss)/cfg['tau_f']+cfg['length_squared']*L/cfg['tau_f']+np.diag(k))/E[:,None]
    A[:n,n]=k/E;A[n,:n]=k/C;A[n,n]=-k.sum()/C
    Nmax=max(cfg['alpha'],max(np.asarray(snapshot['amounts'])[0]/m.volumes))
    A[:n,-1]=np.asarray(snapshot['secretion'])*Nmax/E/cfg['tau_f']
    t=np.linspace(0,c['cue_duration'],round(c['cue_duration']/c['interval'])+1);F=np.asarray(snapshot['amounts'])[2]/E
    lower=A.copy();lower[:n,-1]=0
    hi=expm_multiply(lower,np.r_[F,c['reservoir_concentrations']['high'],1.],start=0,stop=t[-1],num=len(t))
    lo=expm_multiply(A,np.r_[F,c['reservoir_concentrations']['low'],1.],start=0,stop=t[-1],num=len(t))
    mask=t>=c['delivery_start'];folds=assay.folds(cfg['alpha'],cfg['K'])
    return dict(high_field_lower=float(hi[mask,:n].min()),low_field_upper=float(lo[mask,:n].max()),
        high_reservoir_final_lower=float(hi[-1,n]),low_reservoir_final_upper=float(lo[-1,n]),folds=folds,
        delivery_design_passed=bool(hi[mask,:n].min()>folds[1]+c['fold_margin'] and lo[mask,:n].max()<folds[0]-c['fold_margin']))


def prepare():
    c=read(CONFIG);root=Path(c['root']);source=Path(c['source']);review_path=REPO/c['source_review']
    if root.exists():raise FileExistsError('Preserve existing attempt: '+str(root))
    parent=read(source/'protocol.json');a=read(source/'assessment.json');r=read(review_path)
    assert r['primary_outcomes_verified'] and r['numerical_contexts_qualified']==52 and a['all_contexts_qualified']
    assert sha(source/'protocol.json')==r['protocol_sha256']==a['protocol_sha256']
    assert sha(source/'assessment.json')==r['assessment_sha256']
    assert sha(review_path.with_suffix('.py'))==r['script_sha256']
    inputs=[source/'protocol.json',source/'assessment.json',review_path,review_path.with_suffix('.py')]
    snapshots={};bounds={}
    for key,file in parent['snapshots'].items():
        assert sha(file)==parent['pinned_sha256'][file]
        snapshots[key]=read(file);bounds[key]=envelope(snapshots[key],c);assert bounds[key]['delivery_design_passed']
        inputs.append(Path(file))
    files=[CONFIG,REPO/'docs/sustained_cue.md',REPO/'tests/test_regulatory_cue.py',HERE/'tests.log',*HERE.glob('*.py')]
    for name,module in list(sys.modules.items()):
        f=getattr(module,'__file__',None)
        if name.startswith('embryo') and f and Path(f).suffix=='.py':files.append(Path(f).resolve())
    pins={str(p.resolve()):sha(p) for p in inputs+files}
    root.mkdir();(root/'snapshots').mkdir();(root/'results').mkdir();(root/'sources').mkdir();paths={}
    for key,s in snapshots.items():
        file=root/'snapshots'/f'{key}.json';write(file,s);pins[str(file)]=sha(file);paths[key]=str(file)
    for f in [CONFIG,REPO/'docs/sustained_cue.md',*HERE.glob('*.py')]:(root/'sources'/f.name).write_bytes(f.read_bytes())
    p=dict(config=c,jobs=jobs(),snapshots=paths,pinned_sha256=pins,linear_envelope=bounds,created_utc=now(),
        independent_histories=[1203],new_histories=0,source_whole_trajectory_cellwise_qualified=False,
        source_snapshot_kind='Frozen amount export from complete audited endpoint; not a mechanics restart',
        next_history_queued=False,fail_closed=True)
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',completed_integrations=0,total_integrations=len(p['jobs']),updated_utc=now()))
    print(dict(root=str(root),integrations=len(p['jobs']),linear_envelope=bounds),flush=True)


def worker(args):
    resource.setrlimit(resource.RLIMIT_AS,(12*1024**3,12*1024**3))
    job=args['job'];root=Path(args['root']);file=root/'results'/(job['key']+'.npz');start=time.monotonic()
    try:
        assert not file.exists() and not file.with_suffix('.json').exists()
        for f,h in args['code_hashes'].items():assert sha(f)==h,f
        assert sha(args['snapshot'])==args['snapshot_sha256'],'Source snapshot changed'
        s=read(args['snapshot']);result=assay.solve(s,args['config'],job['case'],job['variant'])
        metadata=dict(result.pop('metadata'),job=job,source_snapshot=args['snapshot'],source_snapshot_sha256=args['snapshot_sha256'],seconds=time.monotonic()-start)
        temp=file.with_suffix('.npz.tmp')
        with temp.open('wb') as f:np.savez_compressed(f,**result,metadata=np.array(json.dumps(metadata)))
        temp.replace(file);write(file.with_suffix('.json'),dict(job=job,passed=True,sha256=sha(file),metadata=metadata))
        return dict(key=job['key'],seconds=metadata['seconds'])
    except Exception:
        write(file.with_suffix('.failure.json'),dict(job=job,error=traceback.format_exc()));raise


def arguments(root,p,j):
    file=p['snapshots'][f'{j["group"]}_{j["clock"]}']
    return dict(root=str(root),job=j,snapshot=file,snapshot_sha256=p['pinned_sha256'][file],config=p['config'],
        code_hashes={f:h for f,h in p['pinned_sha256'].items() if Path(f).suffix=='.py' and Path(f).is_relative_to(REPO)})


def run():
    root=Path(read(CONFIG)['root'])
    with (root/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);p=read(root/'protocol.json');verify(p)
        assert read(root/'status.json')['state']=='prepared';done=[];start=time.monotonic()
        def status(state,**extra):write(root/'status.json',dict(state=state,completed_integrations=len(done),total_integrations=len(p['jobs']),
            independent_histories=[1203],new_histories=0,seconds=time.monotonic()-start,updated_utc=now(),**extra))
        try:
            status('running')
            with ProcessPoolExecutor(p['config']['workers'],mp_context=get_context('spawn')) as pool:
                for result in as_completed([pool.submit(worker,arguments(root,p,j)) for j in p['jobs']]):
                    done.append(result.result());status('running',last_completed=done[-1]['key'])
                    if len(done)%10==0:print(dict(completed=len(done),total=len(p['jobs']),seconds=time.monotonic()-start),flush=True)
            verify(p);status('saved_array_audit')
            from audit import assess
            a=assess(root);status('complete_reviewed',integrity_passed=True,qualified_contexts=a['qualified_contexts'],total_contexts=a['total_contexts'])
            print(dict(complete=True,qualified=a['qualified_contexts'],total=a['total_contexts']),flush=True)
        except Exception:status('failed',error=traceback.format_exc());raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);args=parser.parse_args()
    prepare() if args.action=='prepare' else run()
