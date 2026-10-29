"""Moving crossed transfer, 24-unit wait, and equal-amount challenge."""
import argparse,fcntl,inspect,os,time
from pathlib import Path
import numpy as np
import torch
from . import fresh_moving_neighbors_long as old
from .moving_equal_amount_response import add_amount,delivered_amount,moving_waveform,rms
from .crossed_state_response import contrasts
from .qualify_development_gpu import read,write,pin,digest,verify
from .output_paths import study_output
ROOT=study_output('moving-delayed-response')

def transfer(u,e,donor,de,cell):
 out=u.copy();cor=e.copy();out[:,cell]=donor[:,cell];cor[:,cell]=de[:,cell]
 if not np.isfinite(out).all() or np.any(out<=0) or not np.isfinite(cor).all():raise ValueError('Invalid transfer')
 return out,cor

def checkpoint_chemistry(path):
 with np.load(path) as z:return np.stack((z['activator'],z['inhibitor'])),z['chemical_correction'].copy()

def prepare(root):
 if root.exists():raise FileExistsError(root)
 inputs=[Path('docs/moving_delayed_response.md')];accepted={}
 for name,key in [('delayed_state_response','scoped_delayed_frozen_response_accepted'),('moving_state_response','scoped_response_accepted')]:
  f=Path('docs')/(name+'_assessment.json');a=read(f)
  if not a[key] or digest(a['review_path'])!=a['review_sha256']:raise ValueError('Acceptance drift')
  inputs.extend([f,Path(a['review_path'])]);accepted[name]=a
 a=accepted['delayed_state_response'];fp=Path(a['root'])/'protocol.json'
 if digest(fp)!=a['protocol_sha256']:raise ValueError('Frozen protocol drift')
 frozen=read(fp);inputs.append(fp)
 parent=Path('output/studies/moving-state-response');pp=read(parent/'protocol.json');a=accepted['moving_state_response'];review=read(a['review_path']);inputs.append(parent/'protocol.json')
 if digest(parent/'protocol.json')!=a['protocol_sha256']:raise ValueError('Parent protocol drift')
 for f,h in pp['source_sha256'].items():
  if digest(f)!=h:raise ValueError('Original solver changed '+f)
 jobs=[];cache={}
 for seed in [1101,1102,1103]:
  for level,dt in old.LEVELS:
   for branch in ['low','high']:
    folder=parent/f'h{seed}_{branch}_p100_{level}';source=folder/'prepared.npz';history=folder/'history.json'
    for f in [source,history]:
     if digest(f)!=review['evidence_sha256'].get(str(f.resolve()),review['evidence_sha256'].get(str(f))):raise ValueError('Control drift')
     inputs.append(f)
    cache[seed,branch,level]=(source,read(history)[0],*checkpoint_chemistry(source))
  for context in ['low','high']:
   for state in ['low','high']:
    c=next(c for c in frozen['contexts'] if (c['history'],c['context'],c['state'])==(seed,context,state))
    for level,dt in old.LEVELS:
     source,row,u,e=cache[seed,context,level];donor,dr,du,de=cache[seed,state,level];cell=row['ids'].index(c['cell_id'])
     if row['ids']!=dr['ids'] or row['time']!=330.:raise ValueError('Correspondence')
     initial,cor=transfer(u,e,du,de,cell);np.testing.assert_array_equal(initial,c['transfer_initial']);v=np.array(row['volumes'])
     jobs.append(dict(key=f'h{seed}_{context}_{state}_wait_{level}',seed=seed,context=context,state=state,level=level,dt=dt,source=str(source.resolve()),donor=str(donor.resolve()),source_sha256=digest(source),cell=cell,cell_id=c['cell_id'],initial=initial.tolist(),initial_correction=cor.tolist(),transfer_amounts=delivered_amount(u,e,initial,cor,v).tolist(),dose=c['dose'],origin=330.,stage='wait',duration=0.,final_scale=1.))
 p={k:pp[k] for k in ['physical_limits','prefix_limits','prefix_steps','gpu_uuid','homologous_limits','runtime_binary_sha256','interval','restart_elapsed','restart_steps','windows','waveform_max_error']}
 p.update(jobs=jobs,duration=24.,wait=24.,new_paths=96,independent_histories=3,output_root=str(root.resolve()),source_sha256=pin([*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu'),Path('tests/test_moving_delayed_response.py')]),input_sha256=pin(inputs))
 root.mkdir(parents=True);write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def start(j):
 if digest(j['source'])!=j['source_sha256']:raise ValueError('Checkpoint drift')
 sim=old.q.WithdrawalGpu.restore(j['source'])
 if sim.time!=j['origin'] or sim.config.dt!=j['dt'] or sim.withdrawal['final_scale']!=1. or len(sim.ids)!=16 or sim.host.divisions:raise ValueError('Source mismatch')
 sim.config.steps=old.elapsed_steps(j['origin']+24.,j['dt']);sim.config.validate()
 sim.activator.copy_(torch.tensor(j['initial'][0],device=sim.device,dtype=torch.float64));sim.inhibitor.copy_(torch.tensor(j['initial'][1],device=sim.device,dtype=torch.float64));sim.chemical_correction.copy_(torch.tensor(j['initial_correction'],device=sim.device,dtype=torch.float64))
 return sim

def run_path(root,j,p):
 source=inspect.getsource(old.run_path)
 if source.count('len(history)!=481')!=1:raise ValueError('Runner changed')
 ns=dict(old.run_path.__globals__,start=start,DURATION=24.);exec(compile(source.replace('len(history)!=481','len(history)!=161'),'<moving-delayed-path>','exec'),ns)
 return ns['run_path'](root,j,p)

def pair_gate(root,jobs,p):
 a,b=[read(root/j['key']/'history.json') for j in jobs]
 if len(a)!=161 or len(b)!=161 or any(abs(x['time']-y['time'])>1e-10 for x,y in zip(a,b)):raise ValueError('Clock mismatch')
 errors,missing=old.homologous_errors(a,b);write(root/(jobs[1]['key']+'-timestep.json'),dict(errors=errors,missing=missing))
 if missing or any(errors[k]>p['homologous_limits'][k] for k in errors):raise FloatingPointError('Timestep gate')

def challenge_job(root,j,sign):
 folder=root/j['key'];r=read(folder/'result.json');source=folder/'final.npz'
 if not r['passed'] or digest(source)!=r['evidence_sha256'][str(source.resolve())]:raise ValueError('Wait evidence drift')
 u,e=checkpoint_chemistry(source);h=read(folder/'history.json')[-1];v=np.array(h['volumes']);amount=sign*j['dose']
 initial,cor=(add_amount(u,e,j['cell'],amount,v[j['cell']]) if sign else (u.copy(),e.copy()));actual=delivered_amount(u,e,initial,cor,v);expected=np.zeros_like(actual);expected[0,j['cell']]=amount
 if abs(actual-expected).max()>1e-10*j['dose']:raise ValueError('Challenge dose')
 out=dict(j,key=j['key'].replace('_wait_',f'_{ {0:"control",-1:"minus",1:"plus"}[sign]}_'),source=str(source.resolve()),source_sha256=digest(source),origin=354.,stage='challenge',sign=sign,initial=initial.tolist(),initial_correction=cor.tolist(),pulse_amount=amount,delivered=actual.tolist())
 return out

def assess(root,p,seed):
 waves={};t=None;solver_error=0.
 for context in ['low','high']:
  for state in ['low','high']:
   for level,dt in old.LEVELS:
    base=f'h{seed}_{context}_{state}';folder=root/f'{base}_control_{level}';hc=read(folder/'history.json');vc=np.array([h['volumes'] for h in hc])
    with np.load(folder/'chemistry.npz') as z:control=z['moving'].copy();fc=z['frozen'].copy();t=z['times'].copy()
    for sign,key in [(-1,'minus'),(1,'plus')]:
     folder=root/f'{base}_{key}_{level}';h=read(folder/'history.json');j=read(folder/'result.json')['job'];v=np.array([x['volumes'] for x in h]);cell=j['cell'];amount=j['pulse_amount']
     if any(x['ids']!=y['ids'] or x['parents']!=y['parents'] or abs(x['time']-y['time'])>1e-10 for x,y in zip(h,hc)):raise ValueError('Control correspondence')
     with np.load(folder/'chemistry.npz') as z:
      np.testing.assert_array_equal(t,z['times']);w=moving_waveform(z['moving'],control,v,vc,cell,amount);np.testing.assert_allclose(w[0],[sign,0],rtol=0,atol=1e-9);waves[sign,context,state,level]=w
      pr=old.frozen_solve(np.array(j['initial']),np.array(h[0]['delta']),cell,0.,1.,t,'Radau');cr=old.frozen_solve(np.array(hc[0]['chemistry']),np.array(hc[0]['delta']),cell,0.,1.,t,'Radau')
      solver_error=max(solver_error,float(abs(((pr[:,:,cell]-cr[:,:,cell])-(z['frozen'][:,:,cell]-fc[:,:,cell]))*v[0,cell]/abs(amount)).max()))
 if solver_error>1e-5:raise FloatingPointError('Frozen normalized solver gate')
 records=[]
 for sign in [-1,1]:
  w={l:{(c,s):waves[sign,c,s,l] for c in ['low','high'] for s in ['low','high']} for l,_ in old.LEVELS};error=max(float(abs(w['fine'][k]-w['refined'][k]).max()) for k in w['fine'])
  if error>p['waveform_max_error']:raise FloatingPointError('Response waveform gate')
  effects={l:contrasts(x) for l,x in w.items()}
  for window in p['windows']:
   keep=t<=window+1e-10;tt=t[keep]
   for effect in effects['fine']:
    threshold=max(.01,5*rms((effects['fine'][effect]-effects['refined'][effect])[keep],tt));distance={l:rms(e[effect][keep],tt) for l,e in effects.items()}
    if (distance['fine']>threshold)!=(distance['refined']>threshold):raise FloatingPointError('Classification gate')
    records.append(dict(history=seed,sign=sign,window=window,effect=effect,distances=distance,threshold=threshold,resolved=distance['refined']>threshold,waveform_timestep_max=error,frozen_solver_waveform_max=solver_error))
 write(root/f'h{seed}-responses.json',records)

def run(root):
 p=read(root/'protocol.json');s=read(root/'status.json')
 if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Not prepared')
 verify(p)
 if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or digest(old.library().binary_path)!=p['runtime_binary_sha256']:raise ValueError('Original GPU mismatch')
 torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;done=0;began=time.monotonic()
 with (root/'run.lock').open('w') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  try:
   for seed in [1101,1102,1103]:
    for context in ['low','high']:
     for state in ['low','high']:
      waits=[j for j in p['jobs'] if (j['seed'],j['context'],j['state'])==(seed,context,state)]
      for sign in [None,0,-1,1]:
       batch=waits if sign is None else [challenge_job(root,j,sign) for j in waits]
       for j in batch:
        write(root/'status.json',dict(state='running',completed=done,total=96,current=j['key'],seconds=time.monotonic()-began));write(root/(j['key']+'-registered.json'),j);run_path(root,j,p);done+=1;print(j['key'],'PASS',flush=True)
       pair_gate(root,batch,p)
    assess(root,p,seed)
   verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=done,total=96,seconds=time.monotonic()-began))
  except Exception as e:write(root/'status.json',dict(state='failed',completed=done,error=repr(e),seconds=time.monotonic()-began));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);a=parser.parse_args();globals()[a.action](a.root)
