"""Target-only chemical response with externally clamped neighbor concentrations."""
import argparse,json,time,multiprocessing
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from .cell_response_exchange import checked_solve
from .cell_response import sustained_recovery
from .fresh_cell_response import wave_distance,nearer
from .feedback_long import digest
from .parameter_robustness import verify
PARENT=Path('archive/study-runs/2026-10-14-fresh-cell-response')
ROOT=Path('archive/study-runs/2026-10-14-fresh-clamped-neighbors')
ARMS=['untouched','exact','conservative'];FACTORS=[.9,1.1]
def write(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def local_system(state,delta,cell,beta,da,db):
    loss=delta[cell,cell];row=delta[cell].copy();row[cell]=0
    incoming=state@row;diff=np.array([da,db])
    def rhs(t,y):
        a,b=y;return np.array([a*a/b-a,beta*(a*a-b)])+diff*(loss*y+incoming)
    def jac(t,y):
        a,b=y;return np.array([[2*a/b-1,-a*a/b**2],[2*beta*a,-beta]])+np.diag(diff*loss)
    return rhs,jac

def prepare(root):
    if root.exists():raise FileExistsError(root)
    ap=Path('docs/fresh_cell_response_assessment.json');a=json.loads(ap.read_text());assert a['scoped_numerical_acceptance'];assert digest(a['review_path'])==a['review_sha256'];assert digest(PARENT/'protocol.json')==a['protocol_sha256']
    p=json.loads((PARENT/'protocol.json').read_text());verify(p);r=json.loads(Path(a['review_path']).read_text());assert digest(PARENT/'summary.json')==r['summary_sha256']
    s=json.loads((PARENT/'summary.json').read_text());inputs={str(q.absolute()):digest(q) for q in [ap,Path(a['review_path']),PARENT/'protocol.json',PARENT/'summary.json',Path('docs/fresh_clamped_neighbors.md')]};jobs=[]
    for result in s['results']:
        j=dict(result['job']);q=PARENT/j['job_key']/'paths.npz';assert digest(q)==result['paths_sha256'];inputs[str(q.absolute())]=digest(q);j['intact_source']=str(q.absolute());jobs.append(j)
    sources={str(q.absolute()):digest(q) for q in Path('embryo').glob('*.py')};sources[str(Path('tests/test_fresh_clamped_neighbors.py').absolute())]=digest('tests/test_fresh_clamped_neighbors.py')
    root.mkdir(parents=True);write(root/'protocol.json',dict(jobs=jobs,input_sha256=inputs,source_sha256=sources,times=p['times'],arms=ARMS,factors=FACTORS,independent_histories=3));write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def worker(args):
    root,j=args;folder=Path(root)/j['job_key'];folder.mkdir()
    with np.load(j['intact_source']) as z:intact={k:z[k].copy() for k in z.files}
    ids=intact['ids'];v=intact['volumes'];d=intact['delta'];times=intact['times'];pair=[list(ids).index(i) for i in j['selection']['ids']];arrays=dict(times=times,ids=ids);waves={};baselines=[];trials=[];changes=[]
    for arm in ARMS:
        state=intact[arm+'_control'][0]
        for pos,cell in enumerate(pair):
            fun,jac=local_system(state,d,cell,j['beta'],j['da'],j['db']);initial=state[:,cell];control,err=checked_solve(fun,jac,initial,times);arrays[f'{arm}_{pos}_control']=control
            baselines.append(dict(arm=arm,cell_id=int(ids[cell]),rhs_max=float(abs(fun(0,initial)).max()),jacobian_max_real=float(np.linalg.eigvals(jac(0,initial)).real.max()),max_control_log_drift=float(abs(np.log(control/initial)).max()),solver_log_error=err))
            for k,factor in enumerate(FACTORS):
                start=initial.copy();start[0]*=factor;path,error=checked_solve(fun,jac,start,times);key=f'{arm}_{pos}_{k}';arrays[key]=path;wave=np.log(path/control)/abs(np.log(factor));waves[key]=wave;arrays[key+'_wave']=wave
                iw=np.log(intact[key][:,:,cell]/intact[arm+'_control'][:,:,cell])/abs(np.log(factor))
                deviation=abs(np.log(path/control)).max(axis=1)
                trials.append(dict(key=key,arm=arm,cell_id=int(ids[cell]),factor=factor,solver_log_error=error,amount_added=float((factor-1)*initial[0]*v[cell]),recovery_time=sustained_recovery(times,deviation,.1*abs(np.log(factor)))))
                for horizon in [60,240]:
                    keep=times<=horizon;t=times[keep];distance=wave_distance(wave[keep],iw[keep],t);norm=wave_distance(iw[keep],np.zeros_like(iw[keep]),t)
                    changes.append(dict(arm=arm,cell_id=int(ids[cell]),factor=factor,window=horizon,waveform_distance=distance,intact_waveform_rms=norm,relative_waveform_change=distance/norm if norm>1e-12 else None))
    comparisons=[]
    for arm in ARMS[1:]:
        for pos,cell in enumerate(pair):
            for k,factor in enumerate(FACTORS):
                for horizon in [60,240]:
                    keep=times<=horizon;t=times[keep];w=waves[f'{arm}_{pos}_{k}'][keep];rec=waves[f'untouched_{pos}_{k}'][keep];don=waves[f'untouched_{1-pos}_{k}'][keep];rd=wave_distance(w,rec,t);dd=wave_distance(w,don,t);sep=wave_distance(rec,don,t)
                    comparisons.append(dict(arm=arm,cell_id=int(ids[cell]),factor=factor,window=horizon,recipient_distance=rd,donor_distance=dd,reference_separation=sep,classification=nearer(rd,dd,sep)))
    np.savez_compressed(folder/'paths.npz',**arrays);out=dict(job=j,baselines=baselines,trials=trials,changes=changes,comparisons=comparisons,paths_sha256=digest(folder/'paths.npz'));write(folder/'result.json',out);return out

def run(root):
    p=json.loads((root/'protocol.json').read_text());status=json.loads((root/'status.json').read_text());assert status['state']=='prepared' and status['protocol_sha256']==digest(root/'protocol.json');verify(p);started=time.monotonic();results=[];pairs=[];write(root/'status.json',dict(state='running',completed=0))
    try:
        with ProcessPoolExecutor(2,mp_context=multiprocessing.get_context('spawn')) as pool:
            for i in range(0,len(p['jobs']),2):
                jobs=p['jobs'][i:i+2];assert jobs[0]['seed']==jobs[1]['seed'] and jobs[0]['branch']==jobs[1]['branch'];batch=list(pool.map(worker,[(str(root),j) for j in jobs]));results.extend(batch)
                agrees=[x['classification'] for x in batch[0]['comparisons']]==[x['classification'] for x in batch[1]['comparisons']]
                with np.load(root/jobs[0]['job_key']/'paths.npz') as a,np.load(root/jobs[1]['job_key']/'paths.npz') as b:err=max(float(abs(a[k]-b[k]).max()) for k in a.files if k.endswith('_wave'))
                pairs.append(dict(history=jobs[0]['seed'],branch=jobs[0]['branch'],classifications_agree=agrees,max_waveform_error=err));write(root/'summary.json',dict(results=results,pairs=pairs,seconds=time.monotonic()-started));write(root/'status.json',dict(state='running',completed=len(results)))
                if not agrees or err>=1e-4:raise RuntimeError('Paired response gate failed')
        verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=len(results),seconds=time.monotonic()-started))
    except Exception as e:
        write(root/'status.json',dict(state='stopped',completed=len(results),error=repr(e)));raise
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('action',choices=['prepare','run']);p.add_argument('--root',type=Path,default=ROOT);a=p.parse_args();globals()[a.action](a.root)
