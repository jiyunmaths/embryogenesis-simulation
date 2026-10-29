"""Selected full-horizon optimized qualification against reviewed original arrays."""
import argparse,fcntl,os,time,types
from pathlib import Path
import numpy as np
import torch
from . import fresh_moving_neighbors_long as original
from .optimized_mature_gpu import OptimizedWithdrawalGpu,provenance
from .qualify_development_gpu import read,write,pin,digest,verify
from .qualify_repeated_development import homologous_errors
from .fresh_zygote_mature_clock_fix import elapsed_steps
ROOT=Path('output/studies/optimized-long-qualification')
BASE=Path('output/studies/fresh-moving-neighbors-long')
SELECTED=((1101,'abrupt'),(1101,'ramp10'),(1103,'abrupt'))

def prepare(root):
 if root.exists():raise FileExistsError(root)
 accepted=read('docs/fresh_moving_neighbors_long_assessment.json');integration=read('docs/optimized_mature_backend_assessment.json')
 if not accepted['scoped_long_withdrawal_accepted'] or not integration['integrated']:raise ValueError('Acceptance missing')
 for a in [accepted,integration]:
  key='review' if 'review_path' in a else 'report'
  if digest(a[key+'_path'])!=a[key+'_sha256']:raise ValueError('Acceptance hash drift')
 if provenance()!=integration['provenance']:raise ValueError('Integrated backend drift')
 parent=read(BASE/'protocol.json');review=read(accepted['review_path'])
 if digest(BASE/'protocol.json')!=accepted['protocol_sha256']:raise ValueError('Original protocol drift')
 inputs=[Path('docs/optimized_long_qualification.md'),Path('docs/fresh_moving_neighbors_long_assessment.json'),Path(accepted['review_path']),Path('docs/optimized_mature_backend_assessment.json'),Path(integration['report_path']),BASE/'protocol.json',BASE/'state-comparisons.json']
 jobs=[j for j in parent['jobs'] if (j['seed'],j['schedule']) in SELECTED]
 if len(jobs)!=12:raise ValueError('Wrong job count')
 for j in jobs:
  files=[BASE/j['key']/name for name in ['prepared.npz','history.json','chemistry.npz','final.npz']]
  for f in files:
   if digest(f)!=review['evidence_sha256'][str(f.resolve())]:raise ValueError('Original data drift '+str(f))
  # Accepted long paths used the same fine preparation across clocks.
  j['prepared_source']=str((BASE/(j['key'].replace('_refined','_fine'))/'prepared.npz').resolve())
  inputs.extend(files)
 p={k:parent[k] for k in ['physical_limits','prefix_limits','prefix_steps','gpu_uuid','duration','interval','restart_elapsed','restart_steps','homologous_limits','late_window','separation_threshold','convergence_threshold']}
 p.update(jobs=jobs,backend_provenance=provenance(),backend_limits=dict(chemical_log_max=1e-5,polarity_abs_max=1e-5,relative_volume_max=1e-5,relative_transport_max=1e-5,unmatched_observations_max=0),input_sha256=pin(inputs),source_sha256=pin([*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu'),Path('tests/test_qualify_optimized_long.py')]),independent_histories=2,selected_contexts=SELECTED)
 root.mkdir(parents=True);write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))

def start(j):
 sim=OptimizedWithdrawalGpu.from_baseline(j['prepared_source']);c=sim.config
 if sim.time!=258. or c.dt!=.001875:raise ValueError('Wrong fine preparation')
 c.dt=j['dt'];c.steps=elapsed_steps(330.,c.dt);c.save_every=elapsed_steps(.15,c.dt)
 sim.step_number=elapsed_steps(258.,c.dt);sim.host.step_number=sim.step_number;c.validate()
 if sim.withdrawal!=dict(cell_id=j['cell_id'],origin=258.,duration=j['duration'],final_scale=j['final_scale']):raise ValueError('Schedule changed')
 np.testing.assert_array_equal(torch.stack((sim.activator,sim.inhibitor)).cpu().numpy(),j['initial']);return sim

def run_path(root,j,p):
 prefix=types.FunctionType(original.q.prefix.__code__,dict(original.q.prefix.__globals__,WithdrawalGpu=OptimizedWithdrawalGpu),'optimized_prefix')
 adapter=types.SimpleNamespace(prefix=prefix,WithdrawalGpu=OptimizedWithdrawalGpu,DevelopmentGpu=original.q.DevelopmentGpu)
 fn=types.FunctionType(original.run_path.__code__,dict(original.run_path.__globals__,start=start,q=adapter),'optimized_long_path')
 return fn(root,j,p)

def compare(a,b,limits):
 if len(a)!=481 or len(b)!=481 or any(abs(x['time']-y['time'])>1e-10 for x,y in zip(a,b)):raise ValueError('Observation mismatch')
 errors,missing=homologous_errors(a,b)
 if missing or any(errors[k]>limits[k] for k in limits):raise FloatingPointError(str(errors))
 return errors

def compare_original(root,j,p):
 d=root/j['key'];old=BASE/j['key'];errors=compare(read(old/'history.json'),read(d/'history.json'),p['backend_limits'])
 with np.load(old/'final.npz') as z:phi=z['phi'].copy();effective=phi.astype(float)+z['phase_carry']
 with np.load(d/'final.npz') as z:
  visible=float(abs(phi-z['phi']).max());carry=float(abs(effective-z['phi'].astype(float)-z['phase_carry']).max())
 if max(visible,carry)>2e-5:raise FloatingPointError('Endpoint phase disagreement')
 result=dict(case=j['key'],errors=errors,phase_abs=visible,effective_phase_abs=carry);write(root/(j['key']+'-backend.json'),result);return result

def assess(root,p):
 reports=[];old=read(BASE/'state-comparisons.json')
 for seed,schedule in SELECTED:
  levels=[]
  for level in ['fine','refined']:
   names=[f'h{seed}_{schedule}_{branch}_{level}' for branch in ['low','high']]
   if not all((root/name/'result.json').exists() for name in names):break
   j=next(j for j in p['jobs'] if j['key']==names[0]);h=read(root/names[0]/'history.json');cell=h[0]['ids'].index(j['cell_id'])
   with np.load(root/names[0]/'chemistry.npz') as a,np.load(root/names[1]/'chemistry.npz') as b:
    levels.append(dict(level=level,**{arm:original.classify(a['times'],a[arm],b[arm],cell) for arm in ['moving','frozen']}))
  if len(levels)!=2:continue
  reference=next(x for x in old if x['history']==seed and x['schedule']==schedule)
  for current,baseline in zip(levels,reference['levels']):
   for arm in ['moving','frozen']:
    if current[arm]['classification']!=baseline[arm]['classification']:raise FloatingPointError('Outcome changed')
  reports.append(dict(history=seed,schedule=schedule,levels=levels,original_outcomes_match=True))
 write(root/'outcomes.json',reports);return reports

def run(root):
 p=read(root/'protocol.json');s=read(root/'status.json')
 if s['state']!='prepared' or s['protocol_sha256']!=digest(root/'protocol.json'):raise ValueError('Not a fresh protocol')
 verify(p)
 if os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or provenance()!=p['backend_provenance']:raise ValueError('Backend/device drift')
 torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;began=time.monotonic();done=0
 with (root/'run.lock').open('w') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  try:
   for i,j in enumerate(p['jobs']):
    write(root/'status.json',dict(state='running',completed=done,total=12,current=j['key'],seconds=time.monotonic()-began))
    run_path(root,j,p);compare_original(root,j,p);done+=1
    if i%2:
     a=p['jobs'][i-1];e=compare(read(root/a['key']/'history.json'),read(root/j['key']/'history.json'),p['homologous_limits']);write(root/(a['key']+'-timestep.json'),e)
    assess(root,p);print(j['key'],'PASS',flush=True)
   verify(p)
   if len(assess(root,p))!=3:raise ValueError('Missing contexts')
   write(root/'status.json',dict(state='completed_pending_review',completed=done,seconds=time.monotonic()-began))
  except Exception as e:
   write(root/'status.json',dict(state='failed',completed=done,error=repr(e),seconds=time.monotonic()-began));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--root',type=Path,default=ROOT);args=parser.parse_args();globals()[args.action](args.root)
