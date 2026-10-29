"""Cross two starting chemical states with two fixed neighbor contexts."""
import argparse,json,time,multiprocessing
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from .fresh_clamped_neighbors import local_system
from .cell_response_exchange import checked_solve
from .feedback_long import digest
from .parameter_robustness import verify
PARENT=Path('archive/study-runs/2026-10-14-fresh-clamped-neighbors')
ROOT=Path('archive/study-runs/2026-10-14-fresh-crossed-context')
ARMS=['untouched','exact','conservative']
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def classify(distance,settled):
    if not settled:return 'unsettled'
    if distance<=1e-4:return 'sampled-convergence'
    if distance>.1:return 'distinct-stable-outcomes'
    return 'intermediate-separation'
def equilibria(state,delta,cell,beta,da,db):
    k=-delta[cell,cell];row=delta[cell].copy();row[cell]=0;p=da*(row@state[0]);q=db*(row@state[1]);A=1+da*k;B=beta+db*k
    coefficients=[-A*beta,B+p*beta,-A*q,p*q];fun,jac=local_system(state,delta,cell,beta,da,db);roots=[]
    for x in np.roots(coefficients):
        if abs(x.imag)<1e-8 and x.real>0:
            a=float(x.real);y=np.array([a,(beta*a*a+q)/B]);res=float(abs(fun(0,y)).max());growth=float(np.linalg.eigvals(jac(0,y)).real.max())
            if res>=1e-7:raise RuntimeError('Unresolved polynomial root residual')
            roots.append(dict(state=y.tolist(),rhs_max=res,growth=growth,stable=growth< -1e-8))
    return dict(exit_rate=float(k),activator_input=float(p),inhibitor_input=float(q),coefficients=coefficients,roots=sorted(roots,key=lambda r:r['state'][0]))
def prepare(root):
    if root.exists():raise FileExistsError(root)
    ap=Path('docs/fresh_clamped_neighbors_assessment.json');a=json.loads(ap.read_text());assert a['scoped_numerical_acceptance'];assert digest(a['review_path'])==a['review_sha256'];assert digest(PARENT/'protocol.json')==a['protocol_sha256']
    parent=json.loads((PARENT/'protocol.json').read_text());verify(parent);review=json.loads(Path(a['review_path']).read_text());assert digest(PARENT/'summary.json')==review['summary_sha256']
    inputs={str(p.absolute()):digest(p) for p in [ap,Path(a['review_path']),PARENT/'protocol.json',PARENT/'summary.json',Path('docs/fresh_crossed_context.md')]}
    for j in parent['jobs']:inputs[j['intact_source']]=digest(j['intact_source'])
    sources={str(p.absolute()):digest(p) for p in Path('embryo').glob('*.py')};sources[str(Path('tests/test_fresh_crossed_context.py').absolute())]=digest('tests/test_fresh_crossed_context.py')
    root.mkdir(parents=True);write(root/'protocol.json',dict(jobs=parent['jobs'],source_sha256=sources,input_sha256=inputs,arms=ARMS,times=np.arange(0,962,2.).tolist(),independent_histories=3));write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))
def worker(args):
    root,j=args;folder=Path(root)/j['job_key'];folder.mkdir()
    with np.load(j['intact_source']) as z:states={a:z[a+'_control'][0].copy() for a in ARMS};ids=z['ids'];d=z['delta']
    pair=[list(ids).index(i) for i in j['selection']['ids']];times=np.arange(0,962,2.);arrays=dict(times=times,ids=ids);contexts=[]
    for arm in ARMS:
        state=states[arm]
        for c,cell in enumerate(pair):
            fun,jac=local_system(state,d,cell,j['beta'],j['da'],j['db']);eq=equilibria(state,d,cell,j['beta'],j['da'],j['db']);trials=[];paths=[]
            for k,startcell in enumerate(pair):
                initial=state[:,startcell];path,error=checked_solve(fun,jac,initial,times);paths.append(path);arrays[f'{arm}_{c}_{k}']=path;end=path[-1];res=float(abs(fun(960,end)).max());growth=float(np.linalg.eigvals(jac(960,end)).real.max());rd=[float(np.sqrt(np.mean(np.log(end/np.array(r['state']))**2))) for r in eq['roots']]
                trials.append(dict(initial_id=int(ids[startcell]),solver_log_error=error,rhs_max=res,growth=growth,settled=res<1e-6 and growth< -1e-8,endpoint=end.tolist(),nearest_root=int(np.argmin(rd)) if rd else None,nearest_root_log_distance=min(rd) if rd else None))
            separation=float(np.sqrt(np.mean(np.log(paths[0][-1]/paths[1][-1])**2)))
            contexts.append(dict(arm=arm,context_id=int(ids[cell]),equilibria=eq,trials=trials,endpoint_separation=separation,classification=classify(separation,all(t['settled'] for t in trials))))
    np.savez_compressed(folder/'paths.npz',**arrays);r=dict(job=j,contexts=contexts,paths_sha256=digest(folder/'paths.npz'));write(folder/'result.json',r);return r
def run(root):
    p=json.loads((root/'protocol.json').read_text());st=json.loads((root/'status.json').read_text());assert st['state']=='prepared' and st['protocol_sha256']==digest(root/'protocol.json');verify(p);started=time.monotonic();results=[];pairs=[];write(root/'status.json',dict(state='running',completed=0))
    try:
        with ProcessPoolExecutor(2,mp_context=multiprocessing.get_context('spawn')) as pool:
            for i in range(0,len(p['jobs']),2):
                jobs=p['jobs'][i:i+2];assert jobs[0]['seed']==jobs[1]['seed'] and jobs[0]['branch']==jobs[1]['branch'];batch=list(pool.map(worker,[(str(root),j) for j in jobs]));results.extend(batch)
                agrees=[x['classification'] for x in batch[0]['contexts']]==[x['classification'] for x in batch[1]['contexts']]
                with np.load(root/jobs[0]['job_key']/'paths.npz') as a,np.load(root/jobs[1]['job_key']/'paths.npz') as b:err=max(float(abs(np.log(a[k][-1]/b[k][-1])).max()) for k in a.files if k not in ['times','ids'])
                pairs.append(dict(history=jobs[0]['seed'],branch=jobs[0]['branch'],classifications_agree=agrees,max_endpoint_log_error=err));write(root/'summary.json',dict(results=results,pairs=pairs,seconds=time.monotonic()-started));write(root/'status.json',dict(state='running',completed=len(results)))
                if not agrees or err>=1e-3:raise RuntimeError('Paired crossed-context gate failed')
        verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=len(results),seconds=time.monotonic()-started))
    except Exception as e:
        write(root/'status.json',dict(state='stopped',completed=len(results),error=repr(e)));raise
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','run']);p.add_argument('--root',type=Path,default=ROOT);a=p.parse_args();globals()[a.action](a.root)
