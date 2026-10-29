"""Frozen, equal signed amount responses with independent ODE solvers."""
import argparse,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,trapezoid
from .output_paths import study_output
from .qualify_development_gpu import read,write,pin,digest,verify
from .attribute_persistence import rhs
from .feedback_endpoint_bistability import chemical_jacobian
ROOT=study_output('equal-amount-state-response')
PARENT=Path('output/studies/moving-state-response')
TIMES=np.arange(161)*.15

def amount_pulse(u,volumes,cell,amount):
 u=np.array(u,dtype=float,copy=True);v=np.asarray(volumes)
 if u.ndim!=2 or u.shape!=(2,len(v)) or not np.isfinite(u).all() or np.any(u<=0) or not np.isfinite(v).all() or np.any(v<=0) or not 0<=cell<len(v) or not np.isfinite(amount):raise ValueError('Invalid pulse inputs')
 old=u.copy();u[0,cell]+=amount/v[cell]
 if u[0,cell]<=0:raise ValueError('Pulse removes too much')
 delivered=(u[0,cell]-old[0,cell])*v[cell]
 if amount and abs(delivered-amount)>1e-10*abs(amount):raise ValueError('Amount mismatch')
 return u,float(delivered)

def waveform(path,control,volume,cell,amount):
 if amount==0 or path.shape!=control.shape or not np.isfinite(path).all() or not np.isfinite(control).all() or np.any(path<=0) or np.any(control<=0):raise ValueError('Invalid response')
 return volume*(path[:,:,cell]-control[:,:,cell])/abs(amount)

def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))

def solve(initial,delta,method):
 fun=rhs(delta,2.,.02,.55);jac=lambda t,y:chemical_jacobian(y.reshape(initial.shape),delta,2.,.02,.55)
 sol=solve_ivp(fun,(0.,24.),initial.ravel(),method=method,t_eval=TIMES,rtol=1e-12,atol=1e-14,**({'jac':jac} if method=='Radau' else {}))
 if not sol.success or not np.isfinite(sol.y).all() or np.any(sol.y<=0):raise FloatingPointError('ODE failure')
 return sol.y.T.reshape(len(TIMES),*initial.shape)

def prepare(root):
 if root.exists():raise FileExistsError(root)
 acceptance=read('docs/moving_state_response_assessment.json');assert acceptance['scoped_response_accepted'] and digest(acceptance['review_path'])==acceptance['review_sha256']
 review=read(acceptance['review_path']);parent=read(PARENT/'protocol.json');assert digest(PARENT/'protocol.json')==acceptance['protocol_sha256']
 inputs=[Path('docs/equal_amount_state_response.md'),Path('docs/moving_state_response_assessment.json'),Path(acceptance['review_path']),PARENT/'protocol.json'];contexts=[]
 for seed in [1101,1102,1103]:
  selected=[]
  for branch in ['low','high']:
   key=f'h{seed}_{branch}_p100_refined';folder=PARENT/key
   for f in [folder/'history.json',folder/'chemistry.npz']:
    assert digest(f)==review['evidence_sha256'][str(f.resolve())];inputs.append(f)
   row=read(folder/'history.json')[0];j=next(j for j in parent['jobs'] if j['key']==key);cell=row['ids'].index(j['cell_id']);u=np.array(row['chemistry']);v=np.array(row['volumes']);d=np.array(row['delta'])
   with np.load(folder/'chemistry.npz') as z:np.testing.assert_array_equal(u,z['moving'][0])
   assert row['time']==330 and np.all(v>0) and np.all(u>0) and abs(v@d).max()<1e-10 and abs(d.sum(1)).max()<1e-10
   selected.append(dict(key=f'h{seed}_{branch}',history=seed,branch=branch,source=str((folder/'history.json').resolve()),ids=row['ids'],cell=cell,cell_id=j['cell_id'],initial=u.tolist(),volumes=v.tolist(),delta=d.tolist()))
  reference=min(c['volumes'][c['cell']]*c['initial'][0][c['cell']] for c in selected)
  for c in selected:c['reference_amount']=reference;contexts.append(c)
 root.mkdir(parents=True);p=dict(contexts=contexts,times=TIMES.tolist(),fractions=[-.1,-.05,.05,.1],independent_histories=3,windows=[6.,24.],source_sha256=pin([Path(__file__),Path('embryo/output_paths.py'),Path('embryo/attribute_persistence.py'),Path('embryo/feedback_endpoint_bistability.py'),Path('tests/test_equal_amount_state_response.py')]),input_sha256=pin(inputs),output_root=str(root.resolve()))
 write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def run(root):
 p=read(root/'protocol.json');s=read(root/'status.json');assert s['state']=='prepared' and s['protocol_sha256']==digest(root/'protocol.json');verify(p);began=time.monotonic();results=[];data={}
 try:
  for c in p['contexts']:
   write(root/'status.json',dict(state='running',completed=len(results),total=6,current=c['key']));folder=root/c['key'];folder.mkdir();u=np.array(c['initial']);v=np.array(c['volumes']);d=np.array(c['delta']);cell=c['cell'];payload=dict(times=TIMES,initial=u,volumes=v,delta=d,ids=c['ids']);trials=[]
   for factor in [0.,*p['fractions']]:
    amount=factor*c['reference_amount'];initial,delivered=amount_pulse(u,v,cell,amount);paths=[solve(initial,d,method) for method in ['DOP853','Radau']];err=float(abs(np.log(paths[0]/paths[1])).max())
    if err>1e-5:raise FloatingPointError('ODE disagreement')
    key='control' if factor==0 else f'p{int(round(factor*100))}'
    for method,path in zip(['dop','radau'],paths):payload[key+'_'+method]=path
    trials.append(dict(key=key,reference_fraction=factor,amount=amount,delivered=delivered,target_fraction=amount/(u[0,cell]*v[cell]),solver_log_error=err))
    if amount:
     raw=paths[0]-payload['control_dop'];normalized=raw*v[None,None,:]/abs(amount);other=np.delete(normalized,cell,axis=2)
     trials[-1].update(target_raw_concentration_peak=abs(raw[:,:,cell]).max(0).tolist(),target_raw_log_peak=abs(np.log(paths[0][:,:,cell]/payload['control_dop'][:,:,cell])).max(0).tolist(),other_cells_peak_amount_rms_per_dose=float(np.sqrt(np.mean(other**2,axis=(1,2))).max()))
   np.savez_compressed(folder/'paths.npz',**payload);data[c['key']]=payload
   result=dict(context=c,trials=trials,paths_sha256=digest(folder/'paths.npz'));results.append(result);write(folder/'result.json',result)
  comparisons=[]
  for seed in [1101,1102,1103]:
   cs=[next(c for c in p['contexts'] if c['history']==seed and c['branch']==b) for b in ['low','high']]
   for f in p['fractions']:
    waves={};wave_error=0.
    for c in cs:
     payload=data[c['key']];amount=f*c['reference_amount']
     for method in ['dop','radau']:waves[c['branch'],method]=waveform(payload[f'p{int(round(f*100))}_{method}'],payload['control_'+method],c['volumes'][c['cell']],c['cell'],amount)
     wave_error=max(wave_error,float(abs(waves[c['branch'],'dop']-waves[c['branch'],'radau']).max()))
    if wave_error>1e-5:raise FloatingPointError('Normalized waveform solver error')
    for window in p['windows']:
     keep=TIMES<=window+1e-10;t=TIMES[keep];unc=sum(rms((waves[b,'dop']-waves[b,'radau'])[keep],t) for b in ['low','high']);threshold=max(.01,5*unc);dist={m:rms((waves['low',m]-waves['high',m])[keep],t) for m in ['dop','radau']}
     if (dist['dop']>threshold)!=(dist['radau']>threshold):raise FloatingPointError('Classification mismatch')
     comparisons.append(dict(history=seed,reference_fraction=f,window=window,distances=dist,threshold=threshold,solver_waveform_max=wave_error,resolved_difference=dist['dop']>threshold,peak_absolute_gain={b:abs(waves[b,'dop'][keep]).max(0).tolist() for b in ['low','high']},absolute_area={b:trapezoid(abs(waves[b,'dop'][keep]),t,axis=0).tolist() for b in ['low','high']},endpoint={b:waves[b,'dop'][keep][-1].tolist() for b in ['low','high']}))
  verify(p);write(root/'summary.json',dict(results=results,comparisons=comparisons,seconds=time.monotonic()-began));write(root/'status.json',dict(state='completed_pending_review',completed=6,trajectories=30,seconds=time.monotonic()-began))
 except Exception as e:
  write(root/'status.json',dict(state='failed',completed=len(results),error=repr(e)));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
