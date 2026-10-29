"""Matched pulse-response after fresh-history chemical state exchange."""
import argparse,json,time,multiprocessing
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import trapezoid
from .attribute_persistence import rhs
from .cell_response import TIMES,pulse,response_metrics
from .cell_response_exchange import checked_solve
from .feedback_endpoint_bistability import chemical_jacobian
from .feedback_long import digest
from .parameter_robustness import verify
PARENT=Path('archive/study-runs/2026-10-14-fresh-cell-exchange')
ROOT=Path('archive/study-runs/2026-10-14-fresh-cell-response')
ARMS=['untouched','exact','conservative'];FACTORS=[.9,1.1]
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def wave_distance(a,b,t):
    return float(np.sqrt(trapezoid(np.mean((a-b)**2,axis=1),t)/(t[-1]-t[0])))
def nearer(rec,don,sep):
    if sep<=.01:return 'uninformative'
    if rec-don>.001:return 'donor-nearer'
    if don-rec>.001:return 'recipient-nearer'
    return 'ambiguous'
def prepare(root):
    if root.exists():raise FileExistsError(root)
    ap=Path('docs/fresh_cell_exchange_assessment.json');a=json.loads(ap.read_text());assert a['scoped_numerical_acceptance']
    assert digest(a['review_path'])==a['review_sha256'] and digest(PARENT/'protocol.json')==a['protocol_sha256']
    parent=json.loads((PARENT/'protocol.json').read_text());verify(parent)
    review=json.loads(Path(a['review_path']).read_text());assert digest(PARENT/'summary.json')==review['summary_sha256']
    s=json.loads((PARENT/'summary.json').read_text());inputs={str(p.absolute()):digest(p) for p in [ap,Path(a['review_path']),PARENT/'protocol.json',PARENT/'summary.json',Path('docs/fresh_cell_response.md')]};jobs=[]
    for r in s['results']:
        j=dict(r['job']);source=PARENT/j['job_key']/'paths.npz';assert digest(source)==r['paths_sha256'];inputs[str(source.absolute())]=digest(source);j['response_source']=str(source.absolute());jobs.append(j)
    sources={str(p.absolute()):digest(p) for p in Path('embryo').glob('*.py')};sources[str(Path('tests/test_fresh_cell_response.py').absolute())]=digest('tests/test_fresh_cell_response.py')
    root.mkdir(parents=True);write(root/'protocol.json',dict(jobs=jobs,source_sha256=sources,input_sha256=inputs,times=TIMES.tolist(),factors=FACTORS,arms=ARMS,independent_histories=3,primary_window=60,secondary_window=240))
    write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))
def worker(args):
    root,j=args;root=Path(root);folder=root/j['job_key'];folder.mkdir()
    with np.load(j['response_source']) as z:states={a:z[a][-1].copy() for a in ARMS};ids=z['ids'];v=z['volumes'];d=z['delta']
    pair=[ids.tolist().index(i) for i in j['selection']['ids']];fun=rhs(d,j['beta'],j['da'],j['db']);jac=lambda t,y:chemical_jacobian(y.reshape(2,-1),d,j['beta'],j['da'],j['db'])
    payload=dict(times=TIMES,ids=ids,volumes=v,delta=d);waves={};trials=[];baselines=[]
    for arm in ARMS:
        state=states[arm];res=float(abs(fun(0,state.ravel())).max());growth=float(np.linalg.eigvals(jac(0,state.ravel())).real.max())
        if not (res<1e-6 and growth< -1e-8):raise RuntimeError('Unqualified baseline')
        control,err=checked_solve(fun,jac,state,TIMES);payload[arm+'_control']=control;baselines.append(dict(arm=arm,rhs_max=res,growth=growth,solver_log_error=err))
        for pos,cell in enumerate(pair):
            for k,factor in enumerate(FACTORS):
                path,error=checked_solve(fun,jac,pulse(state,cell,factor),TIMES);key=f'{arm}_{pos}_{k}';payload[key]=path;wave=np.log(path[:,:,cell]/control[:,:,cell])/abs(np.log(factor));waves[key]=wave
                trials.append(dict(key=key,arm=arm,cell_id=int(ids[cell]),factor=factor,solver_log_error=error,amount_added=float((factor-1)*state[0,cell]*v[cell]),**response_metrics(path,control,TIMES,v,cell,factor)))
    comparisons=[]
    for arm in ARMS[1:]:
        for pos,cell in enumerate(pair):
            for k,factor in enumerate(FACTORS):
                for horizon in [60,240]:
                    keep=TIMES<=horizon;t=TIMES[keep];w=waves[f'{arm}_{pos}_{k}'][keep];rec=waves[f'untouched_{pos}_{k}'][keep];don=waves[f'untouched_{1-pos}_{k}'][keep]
                    rd=wave_distance(w,rec,t);dd=wave_distance(w,don,t);sep=wave_distance(rec,don,t)
                    comparisons.append(dict(arm=arm,cell_id=int(ids[cell]),factor=factor,window=horizon,recipient_distance=rd,donor_distance=dd,reference_separation=sep,classification=nearer(rd,dd,sep)))
    np.savez_compressed(folder/'paths.npz',**payload);out=dict(job=j,baselines=baselines,trials=trials,comparisons=comparisons,paths_sha256=digest(folder/'paths.npz'));write(folder/'result.json',out);return out

def run(root):
    p=json.loads((root/'protocol.json').read_text());status=json.loads((root/'status.json').read_text());assert status['state']=='prepared' and status['protocol_sha256']==digest(root/'protocol.json');verify(p)
    t=time.monotonic();results=[];pairs=[];write(root/'status.json',dict(state='running',completed=0))
    try:
        with ProcessPoolExecutor(2,mp_context=multiprocessing.get_context('spawn')) as pool:
            for i in range(0,len(p['jobs']),2):
                js=p['jobs'][i:i+2];assert js[0]['seed']==js[1]['seed'] and js[0]['branch']==js[1]['branch']
                batch=list(pool.map(worker,[(str(root),j) for j in js]));results.extend(batch)
                agrees=[x['classification'] for x in batch[0]['comparisons']]==[x['classification'] for x in batch[1]['comparisons']]
                pairs.append(dict(history=js[0]['seed'],branch=js[0]['branch'],classifications_agree=agrees));write(root/'summary.json',dict(results=results,pairs=pairs,seconds=time.monotonic()-t));write(root/'status.json',dict(state='running',completed=len(results)))
                if not agrees:raise RuntimeError('Timestep classification disagreement')
        verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=len(results),seconds=time.monotonic()-t))
    except Exception as e:
        write(root/'status.json',dict(state='stopped',completed=len(results),error=repr(e)));raise
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','run']);p.add_argument('--root',type=Path,default=ROOT);a=p.parse_args();globals()[a.action](a.root)
