"""Moving equal-amount perturbations with reviewed unperturbed controls."""
import argparse,fcntl,inspect,os,time
from pathlib import Path
import numpy as np
import torch
from scipy.integrate import trapezoid
from . import fresh_moving_neighbors_long as old
from . import compensated_chemistry as chemical
from .output_paths import study_output
from .qualify_development_gpu import read,write,pin,digest,verify
from .qualify_repeated_development import homologous_errors
from .equal_amount_state_response import waveform as frozen_waveform
ROOT=study_output('moving-equal-amount-response');PARENT=Path('output/studies/moving-state-response')

def add_amount(u,e,cell,amount,volume):
 if not np.isfinite(amount) or not np.isfinite(volume) or volume<=0 or not 0<=cell<u.shape[1]:raise ValueError('Invalid amount pulse')
 out=u.copy();correction=e.copy()
 a,b=chemical.numpy_add(u[0,cell:cell+1],e[0,cell:cell+1],np.array([amount/volume],dtype=np.float64));out[0,cell]=a[0];correction[0,cell]=b[0]
 if not np.isfinite(out).all() or np.any(out<=0):raise ValueError('Nonpositive pulse')
 return out,correction

def delivered_amount(u,e,after,correction,volumes):
 return np.asarray(((after.astype(np.longdouble)-correction.astype(np.longdouble))-(u.astype(np.longdouble)-e.astype(np.longdouble)))*np.asarray(volumes,dtype=np.longdouble),dtype=float)

def moving_waveform(path,control,volumes,control_volumes,cell,amount):
 if amount==0 or path.shape!=control.shape or volumes.shape!=control_volumes.shape or path.shape[0]!=volumes.shape[0]:raise ValueError('Misaligned response')
 if not all(np.isfinite(x).all() and (x>0).all() for x in [path,control,volumes,control_volumes]):raise ValueError('Invalid response')
 return (path[:,:,cell]*volumes[:,cell,None]-control[:,:,cell]*control_volumes[:,cell,None])/abs(amount)

def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))

def prepare(root):
 if root.exists():raise FileExistsError(root)
 a=read('docs/moving_state_response_assessment.json');f=read('docs/equal_amount_state_response_assessment.json')
 if not a['scoped_response_accepted'] or not f['scoped_equal_amount_frozen_accepted']:raise ValueError('Missing acceptance')
 for x in [a,f]:
  if digest(x['review_path'])!=x['review_sha256']:raise ValueError('Review drift')
 reviewed=read(a['review_path']);parent=read(PARENT/'protocol.json');frozen_root=Path(f['root']);fp=read(frozen_root/'protocol.json')
 if digest(PARENT/'protocol.json')!=a['protocol_sha256'] or digest(frozen_root/'protocol.json')!=f['protocol_sha256']:raise ValueError('Protocol drift')
 # Only existing dependency pins must match; new modules do not rewrite historical manifests.
 for file,h in parent['source_sha256'].items():
  if digest(file)!=h:raise ValueError('Original solver source drift '+file)
 inputs=[Path('docs/moving_equal_amount_response.md'),Path('docs/moving_state_response_assessment.json'),Path('docs/equal_amount_state_response_assessment.json'),Path(a['review_path']),Path(f['review_path']),PARENT/'protocol.json',frozen_root/'protocol.json'];jobs=[]
 for seed in [1101,1102,1103]:
  for branch in ['low','high']:
   context=next(c for c in fp['contexts'] if c['history']==seed and c['branch']==branch)
   for sign in [-1,1]:
    for level,dt in old.LEVELS:
     control=PARENT/f'h{seed}_{branch}_p100_{level}';source=control/'prepared.npz'
     for file in [source,control/'history.json',control/'chemistry.npz',control/'result.json']:
      h=reviewed['evidence_sha256'].get(str(file.resolve()),reviewed['evidence_sha256'].get(str(file)))
      if h!=digest(file):raise ValueError('Control evidence drift '+str(file))
      inputs.append(file)
     h0=read(control/'history.json')[0];cell=h0['ids'].index(context['cell_id']);v=np.array(h0['volumes'])
     np.testing.assert_array_equal(v,context['volumes']);np.testing.assert_array_equal(h0['chemistry'],context['initial']);np.testing.assert_array_equal(h0['delta'],context['delta'])
     with np.load(source) as z:u=np.stack((z['activator'],z['inhibitor']));e=z['chemical_correction'];np.testing.assert_array_equal(u,h0['chemistry'])
     amount=sign*.1*context['reference_amount'];initial,correction=add_amount(u,e,cell,amount,v[cell]);dose=delivered_amount(u,e,initial,correction,v);expected=np.zeros_like(dose);expected[0,cell]=amount
     if abs(dose-expected).max()>1e-10*abs(amount):raise ValueError('Dose mismatch')
     key=f'h{seed}_{branch}_{"minus" if sign<0 else "plus"}_{level}'
     jobs.append(dict(key=key,seed=seed,start_branch=branch,sign=sign,level=level,dt=dt,source=str(source.resolve()),control=str(control.resolve()),cell_id=context['cell_id'],cell=cell,amount=amount,volume=v[cell],initial=initial.tolist(),initial_correction=correction.tolist(),dose=dose.tolist(),duration=0.,final_scale=1.))
 p={k:parent[k] for k in ['physical_limits','prefix_limits','prefix_steps','gpu_uuid','homologous_limits','runtime_binary_sha256','duration','interval','restart_elapsed','restart_steps','windows','waveform_max_error']}
 p.update(jobs=jobs,independent_histories=3,reused_controls=12,output_root=str(root.resolve()),source_sha256=pin([*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu'),Path('tests/test_moving_equal_amount_response.py')]),input_sha256=pin(inputs))
 root.mkdir(parents=True);write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def start(j):
 sim=old.q.WithdrawalGpu.restore(j['source'])
 if sim.time!=330. or sim.config.dt!=j['dt'] or sim.config.steps*sim.config.dt!=354. or sim.withdrawal['final_scale']!=1.:raise ValueError('Control clock/context mismatch')
 cell=list(sim.ids).index(j['cell_id'])
 if float(sim.geometry[cell,0])!=j['volume']:raise ValueError('Initial capacity changed')
 a,e=chemical.torch_add(sim.activator[cell:cell+1],sim.chemical_correction[0,cell:cell+1],torch.tensor([j['amount']/j['volume']],dtype=torch.float64,device=sim.device));sim.activator[cell]=a[0];sim.chemical_correction[0,cell]=e[0]
 np.testing.assert_array_equal(torch.stack((sim.activator,sim.inhibitor)).cpu().numpy(),j['initial']);np.testing.assert_array_equal(sim.chemical_correction.cpu().numpy(),j['initial_correction']);return sim

def run_path(root,j,p):
 source=inspect.getsource(old.run_path)
 if source.count('len(history)!=481')!=1:raise ValueError('Runner drift')
 ns=dict(old.run_path.__globals__,start=start,DURATION=24.);exec(compile(source.replace('len(history)!=481','len(history)!=161'),'<equal-amount-moving-path>','exec'),ns)
 result=ns['run_path'](root,j,p);write(root/j['key']/'dose.json',dict(amount=j['amount'],delivered=j['dose'],cell_id=j['cell_id'],source_sha256=digest(j['source'])));return result

def assess(root,p):
 reports=[]
 for seed in [1101,1102,1103]:
  for sign in [-1,1]:
   selected=[j for j in p['jobs'] if j['seed']==seed and j['sign']==sign]
   if not all((root/j['key']/'result.json').exists() for j in selected):continue
   waves={};frozen={};neighbor={};concentration={};solver_error=0.
   for j in selected:
    directory=root/j['key'];control=Path(j['control']);hs=read(directory/'history.json');hc=read(control/'history.json');v=np.array([h['volumes'] for h in hs]);vc=np.array([h['volumes'] for h in hc]);cell=j['cell'];Q=j['amount']
    if len(hs)!=161 or len(hc)!=161 or any(x['ids']!=y['ids'] or x['parents']!=y['parents'] or abs(x['time']-y['time'])>1e-10 for x,y in zip(hs,hc)):raise ValueError('Control correspondence')
    with np.load(directory/'chemistry.npz') as z,np.load(control/'chemistry.npz') as c:
     t=z['times'];np.testing.assert_array_equal(t,c['times']);key=(j['start_branch'],j['level']);waves[key]=moving_waveform(z['moving'],c['moving'],v,vc,cell,Q);frozen[key]=frozen_waveform(z['frozen'],c['frozen'],v[0,cell],cell,Q)
     np.testing.assert_allclose(waves[key][0],[sign,0.],rtol=0,atol=1e-9)
     full=(z['moving']*v[:,None,:]-c['moving']*vc[:,None,:])/abs(Q);neighbor[key]=np.sqrt(np.mean(np.delete(full,cell,axis=2)**2,axis=(1,2)));concentration[key]=np.log(z['moving'][:,:,cell]/c['moving'][:,:,cell])
     if j['level']=='refined':
      delta=np.array(hs[0]['delta']);pr=old.frozen_solve(np.array(j['initial']),delta,cell,0.,1.,t,'Radau');cr=old.frozen_solve(np.array(hc[0]['chemistry']),delta,cell,0.,1.,t,'Radau');rw=frozen_waveform(pr,cr,v[0,cell],cell,Q);solver_error=max(solver_error,float(abs(rw-frozen[key]).max()))
   if solver_error>1e-5:raise FloatingPointError('Dose-normalized frozen solver error')
   for arm,ww in [('moving',waves),('frozen',frozen)]:
    error=max(float(abs(ww[b,'fine']-ww[b,'refined']).max()) for b in ['low','high'])
    if error>p['waveform_max_error']:raise FloatingPointError('Dose-normalized timestep error')
    for window in p['windows']:
     keep=t<=window+1e-10;tt=t[keep];unc=sum(rms((ww[b,'fine']-ww[b,'refined'])[keep],tt) for b in ['low','high']);threshold=max(.01,5*unc);dist={l:rms((ww['low',l]-ww['high',l])[keep],tt) for l in ['fine','refined']}
     if (dist['fine']>threshold)!=(dist['refined']>threshold):raise FloatingPointError('Response classification mismatch')
     reports.append(dict(history=seed,sign=sign,arm=arm,window=window,distances=dist,threshold=threshold,resolved_difference=dist['refined']>threshold,waveform_timestep_max=error,frozen_solver_waveform_max=solver_error,peak_absolute_gain={b:abs(ww[b,'refined'][keep]).max(0).tolist() for b in ['low','high']},absolute_area={b:trapezoid(abs(ww[b,'refined'][keep]),tt,axis=0).tolist() for b in ['low','high']},endpoint={b:ww[b,'refined'][keep][-1].tolist() for b in ['low','high']},moving_neighbor_peak={b:float(neighbor[b,'refined'][keep].max()) for b in ['low','high']},moving_raw_log_peak={b:abs(concentration[b,'refined'][keep]).max(0).tolist() for b in ['low','high']}))
 write(root/'responses.json',reports);return reports

def run(root):
 p=read(root/'protocol.json');s=read(root/'status.json');assert s['state']=='prepared' and s['protocol_sha256']==digest(root/'protocol.json');verify(p)
 if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or digest(old.library().binary_path)!=p['runtime_binary_sha256']:raise ValueError('Original GPU mismatch')
 torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;began=time.monotonic();done=0
 with (root/'run.lock').open('w') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  try:
   for i,j in enumerate(p['jobs']):
    write(root/'status.json',dict(state='running',completed=done,total=24,current=j['key'],seconds=time.monotonic()-began));run_path(root,j,p);done+=1
    if i%2:
     a=read(root/p['jobs'][i-1]['key']/'history.json');b=read(root/j['key']/'history.json');errors,missing=homologous_errors(a,b)
     if len(a)!=161 or len(b)!=161 or any(abs(x['time']-y['time'])>1e-10 for x,y in zip(a,b)):raise ValueError('Clock mismatch')
     write(root/(j['key']+'-timestep.json'),dict(errors=errors,missing=missing))
     if missing or any(errors[k]>p['homologous_limits'][k] for k in errors):raise FloatingPointError('Timestep gate')
    assess(root,p);print(j['key'],'PASS',flush=True)
   verify(p)
   if len(assess(root,p))!=24:raise ValueError('Incomplete outcomes')
   write(root/'status.json',dict(state='completed_pending_review',completed=done,seconds=time.monotonic()-began))
  except Exception as e:
   write(root/'status.json',dict(state='failed',completed=done,error=repr(e),seconds=time.monotonic()-began));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
