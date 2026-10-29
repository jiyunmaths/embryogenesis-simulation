"""Selected full moving wait/challenge validation of explicit optimized backend."""
import argparse,fcntl,inspect,os,time,types
from pathlib import Path
import numpy as np
import torch
from . import moving_delayed_response as baseline
from .optimized_mature_gpu import OptimizedWithdrawalGpu,provenance
from .qualify_development_gpu import read,write,pin,digest,verify
from .moving_equal_amount_response import moving_waveform,rms
from .output_paths import study_output
ROOT=study_output('optimized-delayed-qualification')
SELECTED=(1101,1103)

def prepare(root):
 if root.exists():raise FileExistsError(root)
 a=read('docs/moving_delayed_response_assessment.json');b=read('docs/optimized_rebenchmark_assessment.json')
 if not a['scoped_moving_delayed_response_accepted'] or not b['passed'] or digest(a['review_path'])!=a['review_sha256'] or digest(b['report_path'])!=b['report_sha256']:raise ValueError('Acceptance drift')
 base=Path(a['root']);parent=read(base/'protocol.json');review=read(a['review_path'])
 if digest(base/'protocol.json')!=a['protocol_sha256']:raise ValueError('Original protocol drift')
 benchmark=read(Path(b['report_path']).parent/'protocol.json')
 if digest(Path(b['report_path']).parent/'protocol.json')!=b['protocol_sha256'] or provenance()!=benchmark['provenance']:raise ValueError('Optimized implementation drift')
 inputs=[Path('docs/optimized_delayed_qualification.md'),Path('docs/moving_delayed_response_assessment.json'),Path('docs/optimized_rebenchmark_assessment.json'),Path(a['review_path']),Path(b['report_path']),base/'protocol.json'];jobs=[]
 for j in parent['jobs']:
  if j['seed'] not in SELECTED or j['context']!='low':continue
  for stage in ['wait','control','minus','plus']:
   key=j['key'].replace('_wait_',f'_{stage}_')
   for name in ['prepared.npz','history.json','chemistry.npz','final.npz','result.json']:
    f=base/key/name
    if digest(f)!=review['evidence_sha256'][str(f.resolve())]:raise ValueError('Original evidence drift '+str(f))
    inputs.append(f)
  source=base/j['key']/'prepared.npz';jobs.append(dict(j,source=str(source),source_sha256=digest(source)))
 if len(jobs)!=8:raise ValueError('Expected eight waits')
 p={k:parent[k] for k in ['physical_limits','prefix_limits','prefix_steps','gpu_uuid','homologous_limits','interval','restart_elapsed','restart_steps','windows','waveform_max_error']}
 p.update(jobs=jobs,base=str(base),new_paths=32,selected_histories=list(SELECTED),context='low',duration=24.,wait=24.,backend_provenance=provenance(),backend_limits=dict(chemical_log_max=1e-5,polarity_abs_max=1e-5,relative_volume_max=1e-5,relative_transport_max=1e-5,unmatched_observations_max=0),phase_limit=2e-5,backend_waveform_limit=1e-5,source_sha256=pin([*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu'),Path('tests/test_qualify_optimized_delayed.py')]),input_sha256=pin(inputs))
 root.mkdir(parents=True);write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def start(j):
 if digest(j['source'])!=j['source_sha256']:raise ValueError('Source drift')
 sim=(OptimizedWithdrawalGpu.from_baseline(j['source']) if j['stage']=='wait' else OptimizedWithdrawalGpu.restore(j['source']))
 if sim.time!=j['origin'] or sim.config.dt!=j['dt'] or sim.withdrawal['final_scale']!=1.:raise ValueError('Clock/context mismatch')
 sim.config.steps=baseline.old.elapsed_steps(j['origin']+24.,j['dt']);sim.config.validate()
 if j['stage']=='wait':
  np.testing.assert_array_equal(torch.stack((sim.activator,sim.inhibitor)).cpu().numpy(),j['initial']);np.testing.assert_array_equal(sim.chemical_correction.cpu().numpy(),j['initial_correction'])
 else:
  sim.activator.copy_(torch.tensor(j['initial'][0],dtype=torch.float64,device=sim.device));sim.inhibitor.copy_(torch.tensor(j['initial'][1],dtype=torch.float64,device=sim.device));sim.chemical_correction.copy_(torch.tensor(j['initial_correction'],dtype=torch.float64,device=sim.device))
 return sim

def run_path(root,j,p):
 old=baseline.old;prefix=types.FunctionType(old.q.prefix.__code__,dict(old.q.prefix.__globals__,WithdrawalGpu=OptimizedWithdrawalGpu),'optimized_prefix');adapter=types.SimpleNamespace(prefix=prefix,WithdrawalGpu=OptimizedWithdrawalGpu,DevelopmentGpu=old.q.DevelopmentGpu)
 source=inspect.getsource(old.run_path)
 if source.count('len(history)!=481')!=1:raise ValueError('Runner drift')
 ns=dict(old.run_path.__globals__,start=start,DURATION=24.,q=adapter);exec(compile(source.replace('len(history)!=481','len(history)!=161'),'<optimized-delayed-path>','exec'),ns)
 return ns['run_path'](root,j,p)

def compare_history(a,b,limits):
 if len(a)!=161 or len(b)!=161 or any(abs(x['time']-y['time'])>1e-10 for x,y in zip(a,b)):raise ValueError('Clock mismatch')
 errors,missing=baseline.old.homologous_errors(a,b)
 if missing or any(errors[k]>limits[k] for k in errors):raise FloatingPointError(str(errors))
 return errors

def compare_original(root,j,p):
 folder=root/j['key'];reference=Path(p['base'])/j['key'];errors=compare_history(read(reference/'history.json'),read(folder/'history.json'),p['backend_limits'])
 with np.load(reference/'final.npz') as a,np.load(folder/'final.npz') as b:
  visible=float(abs(a['phi']-b['phi']).max());effective=float(abs((a['phi'].astype(float)+a['phase_carry'])-(b['phi'].astype(float)+b['phase_carry'])).max())
 if max(visible,effective)>p['phase_limit']:raise FloatingPointError('Endpoint phase mismatch')
 write(root/(j['key']+'-backend.json'),dict(errors=errors,visible_phase=visible,effective_phase=effective))

def wave(root,seed,state,label,level):
 prefix=f'h{seed}_low_{state}';folder=root/f'{prefix}_{label}_{level}';control=root/f'{prefix}_control_{level}';j=read(folder/'result.json')['job'];h=read(folder/'history.json');hc=read(control/'history.json');v=np.array([x['volumes'] for x in h]);vc=np.array([x['volumes'] for x in hc]);cell=j['cell'];amount=j['pulse_amount']
 if len(h)!=161 or len(hc)!=161 or any(x['ids']!=y['ids'] or x['parents']!=y['parents'] or abs(x['time']-y['time'])>1e-10 for x,y in zip(h,hc)):raise ValueError('Control correspondence')
 with np.load(folder/'chemistry.npz') as z,np.load(control/'chemistry.npz') as c:
  t=z['times'].copy();np.testing.assert_array_equal(t,c['times']);w=moving_waveform(z['moving'],c['moving'],v,vc,cell,amount);np.testing.assert_allclose(w[0],[j['sign'],0],rtol=0,atol=1e-9)
  pr=baseline.old.frozen_solve(np.array(j['initial']),np.array(h[0]['delta']),cell,0.,1.,t,'Radau');cr=baseline.old.frozen_solve(np.array(hc[0]['chemistry']),np.array(hc[0]['delta']),cell,0.,1.,t,'Radau');error=float(abs(((pr[:,:,cell]-cr[:,:,cell])-(z['frozen'][:,:,cell]-c['frozen'][:,:,cell]))*v[0,cell]/abs(amount)).max())
 if error>1e-5:raise FloatingPointError('Frozen normalized solver disagreement')
 return t,w

def assess(root,p,seed):
 reports=[]
 for label in ['minus','plus']:
  waves={};max_backend=0.
  for state in ['low','high']:
   for level in ['fine','refined']:
    t,w=wave(root,seed,state,label,level);ot,ow=wave(Path(p['base']),seed,state,label,level);np.testing.assert_array_equal(t,ot);max_backend=max(max_backend,float(abs(w-ow).max()));waves[state,level]=w
  if max_backend>p['backend_waveform_limit']:raise FloatingPointError('Backend waveform mismatch')
  clock=max(float(abs(waves[s,'fine']-waves[s,'refined']).max()) for s in ['low','high'])
  if clock>p['waveform_max_error']:raise FloatingPointError('Clock waveform mismatch')
  effects={l:waves['high',l]-waves['low',l] for l in ['fine','refined']}
  for window in p['windows']:
   keep=t<=window+1e-10;tt=t[keep];threshold=max(.01,5*rms((effects['fine']-effects['refined'])[keep],tt));d={l:rms(e[keep],tt) for l,e in effects.items()};original=next(x for x in read(Path(p['base'])/f'h{seed}-responses.json') if x['sign']==(-1 if label=='minus' else 1) and x['window']==window and x['effect']=='state_in_low')
   if any((value>threshold)!=original['resolved'] for value in d.values()):raise FloatingPointError('Scientific classification changed')
   reports.append(dict(history=seed,label=label,window=window,distances=d,threshold=threshold,resolved=d['refined']>threshold,backend_waveform_max=max_backend,clock_waveform_max=clock,original_outcome_matches=True))
 write(root/f'h{seed}-outcomes.json',reports)

def run(root):
 p=read(root/'protocol.json');s=read(root/'status.json')
 if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Not prepared')
 verify(p)
 if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or provenance()!=p['backend_provenance']:raise ValueError('Device/backend drift')
 torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;done=0;began=time.monotonic()
 with (root/'run.lock').open('w') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  try:
   for seed in SELECTED:
    for state in ['low','high']:
     waits=[j for j in p['jobs'] if j['seed']==seed and j['state']==state]
     for sign in [None,0,-1,1]:
      batch=waits if sign is None else [baseline.challenge_job(root,j,sign) for j in waits]
      for j in batch:
       write(root/'status.json',dict(state='running',completed=done,total=32,current=j['key'],seconds=time.monotonic()-began));write(root/(j['key']+'-registered.json'),j);run_path(root,j,p);compare_original(root,j,p);done+=1;print(j['key'],'PASS',flush=True)
      baseline.pair_gate(root,batch,p)
    assess(root,p,seed)
   verify(p);write(root/'status.json',dict(state='completed_pending_review',completed=done,total=32,seconds=time.monotonic()-began))
  except Exception as e:write(root/'status.json',dict(state='failed',completed=done,error=repr(e),seconds=time.monotonic()-began));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);args=parser.parse_args();globals()[args.action](args.root)
