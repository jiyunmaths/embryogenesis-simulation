"""Matched fresh-history state exchange on frozen conservative networks."""
import argparse,json,time
from pathlib import Path
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import numpy as np
from .attribute_persistence import rhs,perturb,distance
from .cell_response_exchange import transplant,checked_solve
from .feedback_endpoint_bistability import chemical_jacobian
from .feedback_long import digest
from .parameter_robustness import verify
from .neighbor_context import validate_graph
ROOT=Path('archive/study-runs/2026-10-14-fresh-cell-exchange')
ARMS=['untouched','sham','exact','conservative','noise0','noise1']
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def select(u,v,d,ids):
    features=np.column_stack([v,-np.diag(d),(d>0).sum(axis=1)])
    z=(features-features.mean(axis=0))/np.maximum(features.std(axis=0),1e-12)
    pairs=list(combinations(range(len(v)),2));dist=[float(np.linalg.norm(z[i]-z[j])) for i,j in pairs];cut=float(np.median(dist))
    eligible=[(i,j,cd) for (i,j),cd in zip(pairs,dist) if cd>=cut and cd>1e-12]
    if not eligible:raise ValueError('No geometric contrast')
    i,j,cd=min(eligible,key=lambda a:(-abs(np.log(u[0,a[0]]/u[0,a[1]])),*sorted([int(ids[a[0]]),int(ids[a[1]])])))
    if abs(np.log(u[0,i]/u[0,j]))<=.1:raise ValueError('No chemical contrast')
    return dict(ids=[int(ids[i]),int(ids[j])],context_distance=cd,median_distance=cut,features=features.tolist())
def classify(rec,don,sep,settled):
    if not settled:return 'unsettled'
    if np.min(sep)<=.1:return 'uninformative'
    if np.min(don-rec)>.01:return 'recipient-nearer'
    if np.min(rec-don)>.01:return 'donor-nearer'
    return 'mixed-or-ambiguous'
def prepare(root):
    if root.exists():raise FileExistsError(root)
    assessment=Path('docs/fresh_zygote_endpoint_coexistence_assessment.json');a=json.loads(assessment.read_text());assert a['scoped_numerical_acceptance']
    review=Path(a['independent_review']['path']);assert digest(review)==a['independent_review']['sha256']
    pp=Path('output/studies/fresh-zygote-endpoint-coexistence/protocol.json');assert digest(pp)==a['protocol_sha256']
    parent=json.loads(pp.read_text());verify(parent)
    inputs={str(p.absolute()):digest(p) for p in [assessment,review,pp,Path('docs/fresh_cell_exchange.md')]}
    jobs=parent['jobs'];selection={}
    for job in jobs:
        source=Path(job['source']);inputs[str(source)]=digest(source)
        if job['level']=='fine':
            with np.load(source) as z:selection[f"{job['seed']}_{job['branch']}"]=select(z['trajectories'][0,0],z['volumes'],z['delta'],z['ids'])
    for job in jobs:job['selection']=selection[f"{job['seed']}_{job['branch']}"]
    sources={str(p.absolute()):digest(p) for p in Path('embryo').glob('*.py')}
    sources[str(Path('tests/test_fresh_cell_exchange.py').absolute())]=digest('tests/test_fresh_cell_exchange.py')
    root.mkdir(parents=True);write(root/'protocol.json',dict(jobs=jobs,source_sha256=sources,input_sha256=inputs,arms=ARMS,horizon=960,interval=2,late_start=720,independent_histories=3))
    write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))
def worker(args):
    root,job=args;root=Path(root);folder=root/job['job_key'];folder.mkdir()
    with np.load(job['source']) as z:u=z['trajectories'][0,0].copy();v=z['volumes'];d=z['delta'];ids=z['ids']
    validate_graph(d,v);pair=[ids.tolist().index(i) for i in job['selection']['ids']]
    fun=rhs(d,job['beta'],job['da'],job['db']);jac=lambda t,y:chemical_jacobian(y.reshape(2,-1),d,job['beta'],job['da'],job['db'])
    times=np.arange(0,962,2.);paths={};records={}
    for arm in ARMS:
        start=perturb(u,v,.01,np.random.default_rng(int(arm[-1]))) if arm.startswith('noise') else transplant(u,v,pair,arm)
        path,error=checked_solve(fun,jac,start,times);paths[arm]=path
        residual=float(abs(fun(960,path[-1].ravel())).max());growth=float(np.linalg.eigvals(jac(960,path[-1].ravel())).real.max())
        amounts=start@v-u@v;relative=float(np.max(abs(amounts)/(u@v)))
        records[arm]=dict(solver_log_error=error,initial_amount_change=amounts.tolist(),relative_initial_amount_error=relative,rhs_max=residual,jacobian_max_real=growth,settled=residual<1e-6 and growth< -1e-8,final_contrast=float(np.log(path[-1,0]).std()),final_network_log_rms=float(distance(path[-1],paths['untouched'][-1],v)))
    control=paths['untouched'];late=times>=720;comparisons={}
    for arm in ['exact','conservative']:
        comparisons[arm]=[]
        for i,j in [pair,pair[::-1]]:
            log=np.log(paths[arm][late,:,i]);rec=np.sqrt(np.mean((log-np.log(control[late,:,i]))**2,axis=1));don=np.sqrt(np.mean((log-np.log(control[late,:,j]))**2,axis=1));sep=np.sqrt(np.mean(np.log(control[late,:,i]/control[late,:,j])**2,axis=1))
            comparisons[arm].append(dict(recipient_id=int(ids[i]),donor_id=int(ids[j]),classification=classify(rec,don,sep,records[arm]['settled'] and records['untouched']['settled']),recipient_distance_final=float(rec[-1]),donor_distance_final=float(don[-1]),min_reference_separation=float(sep.min()),max_recipient_distance_ratio=float((rec/sep).max())))
    controls=bool(np.array_equal(paths['sham'],control) and records['conservative']['relative_initial_amount_error']<1e-12 and all(records[a]['settled'] and records[a]['final_network_log_rms']<1e-4 for a in ['noise0','noise1']))
    np.savez_compressed(folder/'paths.npz',times=times,ids=ids,volumes=v,delta=d,**paths)
    result=dict(job=job,controls_pass=controls,records=records,comparisons=comparisons,paths_sha256=digest(folder/'paths.npz'))
    write(folder/'result.json',result);return result

def run(root):
    p=json.loads((root/'protocol.json').read_text());status=json.loads((root/'status.json').read_text());assert status['state']=='prepared' and status['protocol_sha256']==digest(root/'protocol.json');verify(p)
    t=time.monotonic();results=[];pairs=[]
    write(root/'status.json',dict(state='running',completed=0))
    try:
        with ProcessPoolExecutor(2,mp_context=multiprocessing.get_context('spawn')) as pool:
            for i in range(0,len(p['jobs']),2):
                jobs=p['jobs'][i:i+2];assert jobs[0]['seed']==jobs[1]['seed'] and jobs[0]['branch']==jobs[1]['branch']
                batch=list(pool.map(worker,[(str(root),j) for j in jobs]));results.extend(batch)
                signs=lambda r:{a:[x['classification'] for x in r['comparisons'][a]] for a in ['exact','conservative']}
                agrees=signs(batch[0])==signs(batch[1]);pairs.append(dict(history=jobs[0]['seed'],branch=jobs[0]['branch'],classifications_agree=agrees))
                write(root/'summary.json',dict(results=results,pairs=pairs,seconds=time.monotonic()-t));write(root/'status.json',dict(state='running',completed=len(results)))
                if not agrees or not all(r['controls_pass'] for r in batch):raise RuntimeError('Paired outcome or control gate failed; later pairs not started')
        verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=len(results),seconds=time.monotonic()-t))
    except Exception as e:
        write(root/'status.json',dict(state='stopped',completed=len(results),error=repr(e)));raise
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);args=parser.parse_args();globals()[args.action](args.root)
