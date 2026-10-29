"""Registered duration/strength map with matched final observation windows."""
import argparse,json,time,multiprocessing
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
from .fresh_crossed_context import equilibria
from .fresh_clamped_neighbors import local_system
from .feedback_long import digest
from .parameter_robustness import verify
PARENT=Path('archive/study-runs/2026-10-14-fresh-withdrawal-rate');ROOT=Path('archive/study-runs/2026-10-14-fresh-withdrawal-map')
DURATIONS=[0.,1.,3.,10.,30.,100.]
STRENGTHS=[.001,.003,.01,.03,.1,.3,1.]
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def scale_at(t,duration,final_scale):
    if duration==0:return final_scale
    return 1.-(1.-final_scale)*np.clip(t/duration,0,1)

def integrate(state,d,cell,beta,da,db,initial,duration,final_scale,method):
    zero,jzero=local_system(state,d*0,cell,beta,da,db);full,jfull=local_system(state,d,cell,beta,da,db)
    pre_times=np.linspace(0,duration,201) if duration else np.array([0.]);pre=initial[None].copy()
    def solve(fun,jac,start,times):
        kw={'jac':jac} if method in ['Radau','BDF'] else {}
        sol=solve_ivp(fun,(times[0],times[-1]),start,t_eval=times,method=method,rtol=1e-12,atol=1e-14,**kw)
        if not sol.success or not np.isfinite(sol.y).all() or np.any(sol.y<=0):raise RuntimeError('Nonpositive/nonfinite or failed solve')
        return sol.y.T
    if duration:
        def fun(t,y):
            s=scale_at(t,duration,final_scale);return zero(t,y)+s*(full(t,y)-zero(t,y))
        def jac(t,y):
            s=scale_at(t,duration,final_scale);return jzero(t,y)+s*(jfull(t,y)-jzero(t,y))
        pre=solve(fun,jac,initial,pre_times)
    post_times=np.arange(0,962,2.);fun,jac=local_system(state,final_scale*d,cell,beta,da,db);post=solve(fun,jac,pre[-1],post_times)
    return pre_times,pre,post_times,post

def prepare(root):
    if root.exists():raise FileExistsError(root)
    ap=Path('docs/fresh_withdrawal_rate_assessment.json');a=json.loads(ap.read_text());assert a['scoped_numerical_acceptance'];assert digest(a['review_path'])==a['review_sha256'];assert digest(PARENT/'protocol.json')==a['protocol_sha256'];p=json.loads((PARENT/'protocol.json').read_text());verify(p);rv=json.loads(Path(a['review_path']).read_text());assert digest(PARENT/'summary.json')==rv['summary_sha256']
    inputs={str(q.absolute()):digest(q) for q in [ap,Path(a['review_path']),PARENT/'protocol.json',PARENT/'summary.json',Path('docs/fresh_withdrawal_map.md')]};jobs=[j for j in p['jobs'] if j['branch']=='polarity']
    for j in jobs:inputs[j['intact_source']]=digest(j['intact_source'])
    sources={str(q.absolute()):digest(q) for q in Path('embryo').glob('*.py')};sources[str(Path('tests/test_fresh_withdrawal_map.py').absolute())]=digest('tests/test_fresh_withdrawal_map.py')
    root.mkdir(parents=True);write(root/'protocol.json',dict(jobs=jobs,durations=DURATIONS,strengths=STRENGTHS,source_sha256=sources,input_sha256=inputs,independent_histories=3,post_duration=960));write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))
def worker(args):
    root,j=args;folder=Path(root)/j['job_key'];folder.mkdir()
    with np.load(j['intact_source']) as z:state=z['untouched_control'][0];ids=z['ids'];d=z['delta']
    cell=list(ids).index(j['selection']['ids'][0]);eq=equilibria(state,d,cell,j['beta'],j['da'],j['db']);starts=[r for r in eq['roots'] if r['stable']];assert len(starts)==2
    records=[];arrays={};final_roots={}
    try:
        for final_scale in STRENGTHS:
            final=equilibria(state,final_scale*d,cell,j['beta'],j['da'],j['db']);stable=[r for r in final['roots'] if r['stable']]
            if len(stable)!=2:raise RuntimeError('Expected two stable roots for low/high interpretation')
            final_roots[str(final_scale)]=stable;fun,jac=local_system(state,final_scale*d,cell,j['beta'],j['da'],j['db'])
            for duration in DURATIONS:
                for n,start in enumerate(starts):
                    key=f's{final_scale}_t{int(duration)}_{n}';initial=np.array(start['state']);ta,pre,tb,post=integrate(state,d,cell,j['beta'],j['da'],j['db'],initial,duration,final_scale,'DOP853');_,rp,_,rq=integrate(state,d,cell,j['beta'],j['da'],j['db'],initial,duration,final_scale,'Radau');error=max(float(abs(np.log(pre/rp)).max()),float(abs(np.log(post/rq)).max()))
                    if error>=1e-5:raise RuntimeError('Solver disagreement')
                    arrays[key+'_pre_times']=ta;arrays[key+'_pre']=pre;arrays[key+'_post_times']=tb;arrays[key+'_post']=post
                    res=float(abs(fun(960,post[-1])).max());growth=float(np.linalg.eigvals(jac(960,post[-1])).real.max());ds=[float(np.sqrt(np.mean(np.log(post[-1]/r['state'])**2))) for r in stable];nearest=int(np.argmin(ds));settled=res<1e-6 and growth< -1e-8;label=['low','high'][nearest] if settled and ds[nearest]<1e-4 else 'unresolved'
                    records.append(dict(key=key,duration=duration,final_scale=final_scale,start_branch=['low','high'][n],initial=initial.tolist(),ramp_end=pre[-1].tolist(),endpoint=post[-1].tolist(),solver_log_error=error,rhs_max=res,growth=growth,root_distance=ds[nearest],outcome=label))
                    write(folder/'progress.json',dict(completed=len(records),total=84))
        np.savez_compressed(folder/'paths.npz',**arrays);r=dict(job=j,context_id=int(ids[cell]),final_stable_roots=final_roots,trials=records,paths_sha256=digest(folder/'paths.npz'));write(folder/'result.json',r);return r
    except Exception as error:
        np.savez_compressed(folder/'partial_paths.npz',**arrays);write(folder/'failure.json',dict(error=repr(error),completed_trials=records));raise

def run(root):
    p=json.loads((root/'protocol.json').read_text());st=json.loads((root/'status.json').read_text());assert st['state']=='prepared' and st['protocol_sha256']==digest(root/'protocol.json');verify(p);started=time.monotonic();results=[];pairs=[];write(root/'status.json',dict(state='running',completed=0))
    try:
        with ProcessPoolExecutor(2,mp_context=multiprocessing.get_context('spawn')) as pool:
            for i in range(0,len(p['jobs']),2):
                jobs=p['jobs'][i:i+2];assert jobs[0]['seed']==jobs[1]['seed'];batch=list(pool.map(worker,[(str(root),j) for j in jobs]));results.extend(batch);agree=[x['outcome'] for x in batch[0]['trials']]==[x['outcome'] for x in batch[1]['trials']];error=max(float(abs(np.log(np.array(a['endpoint'])/b['endpoint'])).max()) for a,b in zip(batch[0]['trials'],batch[1]['trials']));pairs.append(dict(history=jobs[0]['seed'],outcomes_agree=agree,max_endpoint_log_error=error));write(root/'summary.json',dict(results=results,pairs=pairs,seconds=time.monotonic()-started));write(root/'status.json',dict(state='running',completed=len(results)))
                if not agree or error>=1e-3:raise RuntimeError('Paired gate failed')
        parent=json.loads((PARENT/'summary.json').read_text())
        for r in results:
            old=next(x for x in parent['results'] if x['job']['job_key']==r['job']['job_key'])
            for t in r['trials']:
                if t['final_scale']==1.:assert t['outcome']==t['start_branch']
                if t['final_scale']==.01 and t['duration'] in [0.,1.,10.,100.]:
                    ref=next(x for x in old['trials'] if x['schedule']=='ramp' and x['duration']==t['duration'] and x['start_branch']==t['start_branch'])
                    assert t['outcome']==ref['outcome']
        verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=len(results),seconds=time.monotonic()-started))
    except Exception as e:
        write(root/'status.json',dict(state='stopped',completed=len(results),error=repr(e)));raise
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','run']);p.add_argument('--root',type=Path,default=ROOT);a=p.parse_args();globals()[a.action](a.root)
