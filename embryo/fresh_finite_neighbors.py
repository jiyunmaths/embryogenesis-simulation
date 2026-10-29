"""Conservative finite-neighbor withdrawal, matched to clamped controls."""
import argparse,json,time,multiprocessing
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.integrate import solve_ivp
from .attribute_persistence import rhs,distance
from .feedback_endpoint_bistability import chemical_jacobian
from .fresh_withdrawal_map import scale_at
from .feedback_long import digest
from .parameter_robustness import verify
PARENT=Path('archive/study-runs/2026-10-14-fresh-withdrawal-map');ROOT=Path('archive/study-runs/2026-10-14-fresh-finite-neighbors')
DURATIONS=[0.,10.,100.];STRENGTHS=[1.,.01,.001]
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def target_transport(delta,cell,scale):
    off=delta.copy();off[cell,:]=0;off[:,cell]=0;np.fill_diagonal(off,0);np.fill_diagonal(off,-off.sum(axis=1))
    return off+scale*(delta-off)
def describe(recipient,refs):
    ds=[float(np.sqrt(np.mean(np.log(recipient/r['state'])**2))) for r in refs];sep=float(np.sqrt(np.mean(np.log(np.array(refs[0]['state'])/refs[1]['state'])**2)))
    label='ambiguous'
    if sep>.1 and abs(ds[0]-ds[1])>.01:label=['low-reference-nearer','high-reference-nearer'][int(np.argmin(ds))]
    return label,ds

def integrate(initial,delta,cell,beta,da,db,duration,sf,method):
    n=initial.shape[1];off=target_transport(delta,cell,0);difference=delta-off
    def solve(start,times,ramping):
        def graph(t):return off+(scale_at(t,duration,sf) if ramping else sf)*difference
        def fun(t,y):return rhs(graph(t),beta,da,db)(t,y)
        def jac(t,y):return chemical_jacobian(y.reshape(2,n),graph(t),beta,da,db)
        sol=solve_ivp(fun,(times[0],times[-1]),start.ravel(),t_eval=times,method=method,rtol=1e-12,atol=1e-14,**({'jac':jac} if method in ['Radau','BDF'] else {}))
        if not sol.success or not np.isfinite(sol.y).all() or np.any(sol.y<=0):raise RuntimeError('Integration/positivity failure')
        return sol.y.T.reshape(len(times),2,n)
    ta=np.linspace(0,duration,201) if duration else np.array([0.]);pre=solve(initial,ta,True) if duration else initial[None].copy();tb=np.arange(0,962,2.);post=solve(pre[-1],tb,False);return ta,pre,tb,post

def prepare(root):
    if root.exists():raise FileExistsError(root)
    ap=Path('docs/fresh_withdrawal_map_assessment.json');a=json.loads(ap.read_text());assert a['scoped_numerical_acceptance'];assert digest(a['review_path'])==a['review_sha256'];assert digest(PARENT/'protocol.json')==a['protocol_sha256'];p=json.loads((PARENT/'protocol.json').read_text());verify(p);rv=json.loads(Path(a['review_path']).read_text());assert digest(PARENT/'summary.json')==rv['summary_sha256'];s=json.loads((PARENT/'summary.json').read_text())
    inputs={str(q.absolute()):digest(q) for q in [ap,Path(a['review_path']),PARENT/'protocol.json',PARENT/'summary.json',Path('docs/fresh_finite_neighbors.md')]};jobs=[]
    for r in s['results']:
        j=dict(r['job']);rp=PARENT/j['job_key']/'result.json';assert json.loads(rp.read_text())==r;inputs[str(rp.absolute())]=digest(rp);inputs[j['intact_source']]=digest(j['intact_source']);j['clamped_result']=str(rp.absolute());jobs.append(j)
    sources={str(q.absolute()):digest(q) for q in Path('embryo').glob('*.py')};sources[str(Path('tests/test_fresh_finite_neighbors.py').absolute())]=digest('tests/test_fresh_finite_neighbors.py');root.mkdir(parents=True);write(root/'protocol.json',dict(jobs=jobs,input_sha256=inputs,source_sha256=sources,durations=DURATIONS,strengths=STRENGTHS,independent_histories=3));write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def worker(args):
    root,j=args;folder=Path(root)/j['job_key'];folder.mkdir();clamped=json.loads(Path(j['clamped_result']).read_text())
    with np.load(j['intact_source']) as z:state=z['untouched_control'][0];ids=z['ids'];d=z['delta'];v=z['volumes']
    cell=list(ids).index(j['selection']['ids'][0]);records=[];arrays={};comparisons=[]
    try:
        for sf in STRENGTHS:
            dd=target_transport(d,cell,sf);assert np.max(abs(dd.sum(axis=1)))<1e-10;assert np.allclose(v[:,None]*dd,(v[:,None]*dd).T,atol=1e-10,rtol=1e-10);assert np.max(abs(v@dd))<1e-10
            for dur in DURATIONS:
                current=[]
                for branch in ['low','high']:
                    ref=next(t for t in clamped['trials'] if t['final_scale']==sf and t['duration']==dur and t['start_branch']==branch);initial=state.copy();initial[:,cell]=ref['initial'];key=ref['key'];ta,pre,tb,post=integrate(initial,d,cell,j['beta'],j['da'],j['db'],dur,sf,'DOP853');_,pr,_,po=integrate(initial,d,cell,j['beta'],j['da'],j['db'],dur,sf,'Radau');error=max(float(abs(np.log(pre/pr)).max()),float(abs(np.log(post/po)).max()))
                    if error>=1e-5:raise RuntimeError('Solver disagreement')
                    arrays[key+'_pre_times']=ta;arrays[key+'_pre']=pre;arrays[key+'_post_times']=tb;arrays[key+'_post']=post;end=post[-1];fun=rhs(dd,j['beta'],j['da'],j['db']);res=float(abs(fun(960,end.ravel())).max());growth=float(np.linalg.eigvals(chemical_jacobian(end,dd,j['beta'],j['da'],j['db'])).real.max());label,ds=describe(end[:,cell],clamped['final_stable_roots'][str(sf)])
                    row=dd[cell].copy();row[cell]=0;old_input=state@row;new_input=end@row
                    item=dict(key=key,final_scale=sf,duration=dur,start_branch=branch,initial_amount_change=((initial-state)@v).tolist(),solver_log_error=error,rhs_max=res,growth=growth,settled=res<1e-6 and growth< -1e-8,target_endpoint=end[:,cell].tolist(),clamped_outcome=ref['outcome'],reference_descriptor=label,reference_distances=ds,clamped_target_log_distance=float(np.sqrt(np.mean(np.log(end[:,cell]/ref['endpoint'])**2))),neighbor_input_initial=old_input.tolist(),neighbor_input_final=new_input.tolist(),population_contrast=float(np.log(end[0]).std()))
                    records.append(item);current.append((item,end));write(folder/'progress.json',dict(completed=len(records),total=18))
                gap=float(np.sqrt(np.mean(np.log(current[0][1][:,cell]/current[1][1][:,cell])**2)));settled=all(x[0]['settled'] for x in current);label='unsettled' if not settled else 'target-convergence' if gap<=1e-4 else 'distinct-stable-target-states' if gap>.1 else 'intermediate-separation'
                comparisons.append(dict(final_scale=sf,duration=dur,classification=label,target_log_separation=gap,network_log_distance=float(distance(current[0][1],current[1][1],v))))
        np.savez_compressed(folder/'paths.npz',**arrays);result=dict(job=j,context_id=int(ids[cell]),trials=records,comparisons=comparisons,paths_sha256=digest(folder/'paths.npz'));write(folder/'result.json',result);return result
    except Exception as e:
        np.savez_compressed(folder/'partial_paths.npz',**arrays);write(folder/'failure.json',dict(error=repr(e),trials=records,comparisons=comparisons));raise

def run(root):
    p=json.loads((root/'protocol.json').read_text());st=json.loads((root/'status.json').read_text());assert st['state']=='prepared' and st['protocol_sha256']==digest(root/'protocol.json');verify(p);started=time.monotonic();results=[];pairs=[];write(root/'status.json',dict(state='running',completed=0))
    try:
        with ProcessPoolExecutor(2,mp_context=multiprocessing.get_context('spawn')) as pool:
            for i in range(0,len(p['jobs']),2):
                jobs=p['jobs'][i:i+2];assert jobs[0]['seed']==jobs[1]['seed'];batch=list(pool.map(worker,[(str(root),j) for j in jobs]));results.extend(batch);agree=[t['reference_descriptor'] for t in batch[0]['trials']]==[t['reference_descriptor'] for t in batch[1]['trials']] and [t['classification'] for t in batch[0]['comparisons']]==[t['classification'] for t in batch[1]['comparisons']]
                with np.load(root/jobs[0]['job_key']/'paths.npz') as a,np.load(root/jobs[1]['job_key']/'paths.npz') as b:error=max(float(abs(np.log(a[k][-1]/b[k][-1])).max()) for k in a.files if k.endswith('_post'))
                pairs.append(dict(history=jobs[0]['seed'],outcomes_agree=agree,max_endpoint_log_error=error));write(root/'summary.json',dict(results=results,pairs=pairs,seconds=time.monotonic()-started));write(root/'status.json',dict(state='running',completed=len(results)))
                if not agree or error>=1e-3:raise RuntimeError('Source-clock gate failed')
        verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=len(results),seconds=time.monotonic()-started))
    except Exception as e:
        write(root/'status.json',dict(state='stopped',completed=len(results),error=repr(e)));raise
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','run']);p.add_argument('--root',type=Path,default=ROOT);a=p.parse_args();globals()[a.action](a.root)
