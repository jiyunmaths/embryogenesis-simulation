"""Matched pulse/control moving responses using the original GPU solver."""
import argparse,fcntl,inspect,os,time
from pathlib import Path
import numpy as np
import torch
from scipy.integrate import trapezoid
from . import fresh_moving_neighbors_long as old
from .qualify_development_gpu import read,write,pin,digest,verify
from .compensated_moving import numpy_scale,torch_scale
from .qualify_repeated_development import homologous_errors
from .fresh_zygote_mature_clock_fix import elapsed_steps
ROOT=Path('output/studies/moving-state-response');BASE=old.ROOT
FACTORS=(1.,.9,1.1)

def pulse_arrays(u,e,cell,factor):
 if factor not in FACTORS or not 0<=cell<u.shape[1]:raise ValueError('Invalid pulse')
 if factor==1:return u.copy(),e.copy()
 scale=np.ones_like(u);scale[0,cell]=factor;return numpy_scale(u,e,scale)

def waveform(path,control,cell,factor):
 if factor not in (.9,1.1) or path.shape!=control.shape or not np.isfinite(path).all() or not np.isfinite(control).all() or np.any(path<=0) or np.any(control<=0):raise ValueError('Invalid response arrays')
 return np.log(path[:,:,cell]/control[:,:,cell])/abs(np.log(factor))

def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))

def prepare(root):
 if root.exists():raise FileExistsError(root)
 a=read('docs/fresh_moving_neighbors_long_assessment.json');assert a['scoped_long_withdrawal_accepted'] and digest(a['review_path'])==a['review_sha256']
 review=read(a['review_path']);parent=read(BASE/'protocol.json');assert digest(BASE/'protocol.json')==a['protocol_sha256']
 inputs=[Path('docs/moving_state_response.md'),Path('docs/fresh_moving_neighbors_long_assessment.json'),Path(a['review_path']),BASE/'protocol.json'];jobs=[]
 for seed in [1101,1102,1103]:
  for branch in ['low','high']:
   original=next(j for j in parent['jobs'] if j['key']==f'h{seed}_intact_{branch}_refined');source=BASE/original['key']/'final.npz'
   assert digest(source)==review['evidence_sha256'][str(source.resolve())];inputs.append(source)
   with np.load(source) as z:u=np.stack((z['activator'],z['inhibitor']));e=z['chemical_correction'];ids=z['ids'];cell=list(ids).index(original['cell_id'])
   for factor in FACTORS:
    initial,_=pulse_arrays(u,e,cell,factor)
    for level,dt in old.LEVELS:
     key=f'h{seed}_{branch}_p{int(round(factor*100))}_{level}'
     jobs.append(dict(key=key,seed=seed,start_branch=branch,factor=factor,level=level,dt=dt,source=str(source.resolve()),cell_id=original['cell_id'],initial=initial.tolist(),duration=0.,final_scale=1.))
 p={k:parent[k] for k in ['physical_limits','prefix_limits','prefix_steps','gpu_uuid','homologous_limits','runtime_binary_sha256']}
 p.update(jobs=jobs,duration=24.,interval=.15,restart_elapsed=[6.,12.],restart_steps=8,windows=[6.,24.],waveform_max_error=.01,independent_histories=3,input_sha256=pin(inputs),source_sha256=pin([*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu'),Path('tests/test_moving_state_response.py')]))
 root.mkdir(parents=True);write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def start(j):
 sim=old.q.WithdrawalGpu.restore(j['source']);c=sim.config
 if sim.time!=330. or c.dt!=.0009375 or sim.withdrawal['final_scale']!=1.:raise ValueError('Wrong accepted endpoint')
 c.dt=j['dt'];c.steps=elapsed_steps(354.,c.dt);c.save_every=elapsed_steps(.15,c.dt);sim.step_number=elapsed_steps(330.,c.dt);sim.host.step_number=sim.step_number;c.validate()
 u=torch.stack((sim.activator,sim.inhibitor));e=sim.chemical_correction;cell=list(sim.ids).index(j['cell_id']);before=(u-e).clone()
 if j['factor']!=1:
  scale=torch.ones_like(u);scale[0,cell]=j['factor'];u,e=torch_scale(u,e,scale);sim.activator,sim.inhibitor=u;sim.chemical_correction=e
 np.testing.assert_array_equal(u.cpu().numpy(),j['initial'])
 sim.pulse_amount=((u-e-before)*sim.geometry[:,0]).cpu().numpy().tolist();return sim

def run_path(root,j,p):
 # Narrow, saved source transformation; never changes the original module's globals.
 source=inspect.getsource(old.run_path)
 if source.count('len(history)!=481')!=1:raise ValueError('Runner source changed')
 source=source.replace('len(history)!=481','len(history)!=161')
 ns=dict(old.run_path.__globals__,start=start,DURATION=24.);exec(compile(source,'<moving-response-path>','exec'),ns)
 # The dose is independently reconstructible; record it before the path starts.
 with np.load(j['source']) as z:
  u=np.stack((z['activator'],z['inhibitor']));e=z['chemical_correction'];cell=list(z['ids']).index(j['cell_id']);after,correction=pulse_arrays(u,e,cell,j['factor'])
 result=ns['run_path'](root,j,p)
 history=read(root/j['key']/'history.json');vol=np.array(history[0]['volumes']);dose=((after-correction)-(u-e))*vol
 write(root/j['key']/'dose.json',dict(factor=j['factor'],cell_id=j['cell_id'],species_amount_change=dose.tolist(),source_sha256=digest(j['source'])))
 return result

def assess(root,p):
 reports=[]
 for seed in [1101,1102,1103]:
  for factor in [.9,1.1]:
   names=[f'h{seed}_{branch}_p{int(round(f*100))}_{level}' for branch in ['low','high'] for f in [1.,factor] for level in ['fine','refined']]
   if not all((root/n/'result.json').exists() for n in names):continue
   cell_id=next(j['cell_id'] for j in p['jobs'] if j['seed']==seed);h=read(root/names[0]/'history.json');cell=h[0]['ids'].index(cell_id)
   for arm in ['moving','frozen']:
    waves={};other_waves={};times=None
    for branch in ['low','high']:
     for level in ['fine','refined']:
      with np.load(root/f'h{seed}_{branch}_p100_{level}'/'chemistry.npz') as c,np.load(root/f'h{seed}_{branch}_p{int(round(factor*100))}_{level}'/'chemistry.npz') as x:
       np.testing.assert_array_equal(c['times'],x['times']);times=x['times'];waves[branch,level]=waveform(x[arm],c[arm],cell,factor)
       full=np.log(x[arm]/c[arm])/abs(np.log(factor));other_waves[branch,level]=np.sqrt(np.mean(np.delete(full,cell,axis=2)**2,axis=(1,2)))
    maximum=max(float(abs(waves[b,'fine']-waves[b,'refined']).max()) for b in ['low','high'])
    if maximum>p['waveform_max_error']:raise FloatingPointError('Normalized waveform timestep error')
    for window in p['windows']:
     keep=times<=window+1e-10;t=times[keep];uncertainty=sum(rms((waves[b,'fine']-waves[b,'refined'])[keep],t) for b in ['low','high']);threshold=max(.01,5*uncertainty)
     distances={level:rms((waves['low',level]-waves['high',level])[keep],t) for level in ['fine','refined']};resolved={l:d>threshold for l,d in distances.items()}
     if len(set(resolved.values()))!=1:raise FloatingPointError('Response resolution changes with clock')
     reports.append(dict(history=seed,factor=factor,arm=arm,window=window,waveform_timestep_max=maximum,rms_timestep_uncertainty=uncertainty,threshold=threshold,distances=distances,resolved_difference=resolved['refined'],other_cells_peak_normalized_log_rms={b:float(other_waves[b,'refined'][keep].max()) for b in ['low','high']},peak_absolute_gain={b:np.abs(waves[b,'refined'][keep]).max(axis=0).tolist() for b in ['low','high']},target_absolute_log_area_normalized={b:trapezoid(abs(waves[b,'refined'][keep]),t,axis=0).tolist() for b in ['low','high']},target_endpoint_waveform={b:waves[b,'refined'][keep][-1].tolist() for b in ['low','high']}))
 write(root/'responses.json',reports);return reports

def run(root):
 p=read(root/'protocol.json');s=read(root/'status.json');assert s['state']=='prepared' and s['protocol_sha256']==digest(root/'protocol.json');verify(p)
 if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or digest(old.library().binary_path)!=p['runtime_binary_sha256']:raise ValueError('Original backend/device mismatch')
 torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;began=time.monotonic();done=0
 with (root/'run.lock').open('w') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  try:
   for i,j in enumerate(p['jobs']):
    write(root/'status.json',dict(state='running',completed=done,total=36,current=j['key'],seconds=time.monotonic()-began));run_path(root,j,p);done+=1
    if i%2:
     a=read(root/p['jobs'][i-1]['key']/'history.json');b=read(root/j['key']/'history.json')
     if len(a)!=161 or len(b)!=161 or any(abs(x['time']-y['time'])>1e-10 for x,y in zip(a,b)):raise ValueError('Observation mismatch')
     errors,missing=homologous_errors(a,b);write(root/(j['key']+'-timestep.json'),dict(errors=errors,missing=missing))
     if missing or any(errors[k]>p['homologous_limits'][k] for k in errors):raise FloatingPointError('Timestep gate')
    assess(root,p);print(j['key'],'PASS',flush=True)
   verify(p)
   if len(assess(root,p))!=24:raise ValueError('Incomplete response comparisons')
   write(root/'status.json',dict(state='completed_pending_review',completed=done,seconds=time.monotonic()-began))
  except Exception as e:
   write(root/'status.json',dict(state='failed',completed=done,error=repr(e),seconds=time.monotonic()-began));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
