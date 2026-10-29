"""Isolated qualification: never installs the candidate into production modules."""
import argparse,fcntl,importlib.util,os,time,types
from pathlib import Path
import numpy as np
import torch
from embryo import fresh_moving_neighbors as q
from embryo.qualify_development_gpu import read,write,digest,pin,verify,exact,row
from embryo.qualify_repeated_development import homologous_errors
from embryo.fresh_zygote_mature_qualification import invariant
from embryo.fresh_zygote_mature_clock_fix import elapsed_steps
ROOT=Path(__file__).parent
spec=importlib.util.spec_from_file_location('candidate_benchmark',Path('archive/benchmarks/2026-10-15-spatial/benchmark.py'));b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
GPU='GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e'

def prepare():
 if (ROOT/'protocol.json').exists():raise FileExistsError('Immutable protocol exists')
 acceptance=read('docs/fresh_moving_neighbors_long_assessment.json');assert acceptance['scoped_long_withdrawal_accepted'];assert digest(acceptance['review_path'])==acceptance['review_sha256']
 review=read(acceptance['review_path']);parent=read('output/studies/fresh-moving-neighbors-long/protocol.json');assert digest('output/studies/fresh-moving-neighbors-long/protocol.json')==acceptance['protocol_sha256']
 jobs=[];inputs=[Path('docs/fresh_moving_neighbors_long_assessment.json'),Path(acceptance['review_path']),Path('docs/production_speed_validation.md')]
 for seed in [1101,1102]:
  for level,dt in [('fine',.001875),('refined',.0009375)]:
   key=f'h{seed}_abrupt_low_{level}';source=Path('output/studies/fresh-moving-neighbors-long')/key/'prepared.npz'
   assert digest(source)==review['evidence_sha256'][str(source.resolve())];inputs.append(source)
   jobs.append(dict(key=key,seed=seed,level=level,dt=dt,source=str(source.resolve())))
 source=[Path(__file__),Path(b.__file__),Path('archive/benchmarks/2026-10-15-spatial/spatial.so'),Path('archive/benchmarks/2026-10-15-spatial/spatial.cu'),Path('archive/benchmarks/2026-10-15-adhesion-fused/attraction.so'),*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu')]
 p=dict(jobs=jobs,gpu_uuid=GPU,duration=6.,interval=.15,prefix_steps=8,prefix_limits=parent['prefix_limits'],physical_limits=parent['physical_limits'],timestep_limits=parent['homologous_limits'],candidate_limits=dict(chemical_log_max=1e-5,polarity_abs_max=1e-5,relative_volume_max=1e-5,relative_transport_max=1e-5,unmatched_observations_max=0),source_sha256=pin(source),input_sha256=pin(inputs),runtime_binary_sha256=parent['runtime_binary_sha256'],independent_histories=2,adoption=False)
 write(ROOT/'protocol.json',p);write(ROOT/'status.json',dict(state='prepared',protocol_sha256=digest(ROOT/'protocol.json')))

def cls(arm):return b.Candidate if arm=='candidate' else q.WithdrawalGpu

def start(j,arm):
 sim=cls(arm).restore(j['source']);assert sim.time==258. and sim.config.dt==j['dt'] and sim.withdrawal['duration']==0 and sim.withdrawal['final_scale']==.01
 sim.config.steps=elapsed_steps(264.,sim.config.dt);sim.config.save_every=elapsed_steps(.15,sim.config.dt);sim.config.validate();sim._fixed_target=sim.target.clone();return sim

def prefix(folder,j,p,sim,arm):
 # Local function namespace changes only the replay class; the CPU reference is unchanged.
 fn=types.FunctionType(q.prefix.__code__,dict(q.prefix.__globals__,WithdrawalGpu=cls(arm)),q.prefix.__name__)
 fn(folder,j,p,sim)

def path(j,arm,p):
 folder=ROOT/(j['key']+'_'+arm);folder.mkdir();began=time.perf_counter();sim=start(j,arm);prefix(folder,j,p,sim,arm);del sim;torch.cuda.empty_cache()
 sim=cls(arm).restore(folder/'prepared.npz');sim._fixed_target=sim.target.clone();fixed=invariant(sim);history=[];maxima=None;step_seconds=0.;clone=None;replayed=False;n=elapsed_steps(6.,sim.config.dt);obs=elapsed_steps(.15,sim.config.dt)
 for k in range(n+1):
  audit=sim.audit()
  if maxima is None:maxima=dict(audit)
  else:
   for name,v in audit.items():maxima[name]=(min if name=='min_radius' else max)(maxima[name],v)
  if k%obs==0:
   h=row(sim,True);h.update(elapsed=k*sim.config.dt,parents=sim.host.parents.tolist());history.append(h)
   d=np.asarray(h['delta']);v=np.asarray(h['volumes']);assert abs(v@d).max()<=1e-10 and abs(d.sum(1)).max()<=1e-10
   assert h['boundary_occupancy']<.01 and all(x==1 for x in h['nondividing_components']) and invariant(sim)==fixed
   write(folder/'history.json',history);write(folder/'progress.json',dict(elapsed=k*sim.config.dt,seconds=time.perf_counter()-began))
  if k==elapsed_steps(3.,sim.config.dt):
   sim.checkpoint(folder/'restart.npz');clone=cls(arm).restore(folder/'restart.npz');clone._fixed_target=clone.target.clone();exact(sim,clone);left=8
  if k==n:break
  torch.cuda.synchronize();t=time.perf_counter();b.checked_step(sim);torch.cuda.synchronize();step_seconds+=time.perf_counter()-t
  if clone is not None:
   b.checked_step(clone);exact(sim,clone);assert sim.withdrawal==clone.withdrawal;left-=1
   if left==0:clone=None;replayed=True
 assert replayed and len(history)==41 and sim.time==264.
 sim.checkpoint(folder/'final.npz');torch.cuda.synchronize()
 result=dict(passed=True,arm=arm,job=j,steps=n,step_ms=1000*step_seconds/n,seconds=time.perf_counter()-began,audit=maxima,exact_restart_steps=8,evidence_sha256=pin([*folder.glob('*.npz'),folder/'history.json',folder/'prefix.json']))
 write(folder/'result.json',result);del sim;torch.cuda.empty_cache();return result

def compare_hist(a,c,limits):
 e,missing=homologous_errors(a,c);assert len(a)==len(c)==41 and all(abs(x['time']-y['time'])<1e-10 for x,y in zip(a,c))
 if missing or any(e[k]>limits[k] for k in limits):raise FloatingPointError(str(e))
 return e

def run():
 p=read(ROOT/'protocol.json');assert read(ROOT/'status.json')['state']=='prepared';assert os.environ.get('CUDA_VISIBLE_DEVICES')==GPU
 verify(p);assert digest(q.library().binary_path)==p['runtime_binary_sha256']
 torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;b.LIMITS=p['physical_limits'];began=time.perf_counter();results=[];comparisons=[]
 with (ROOT/'run.lock').open('w') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
  try:
   for i,j in enumerate(p['jobs']):
    for arm in (['baseline','candidate'] if i%2==0 else ['candidate','baseline']):
     write(ROOT/'status.json',dict(state='running',completed=len(results),total=8,current=j['key']+'_'+arm,seconds=time.perf_counter()-began));results.append(path(j,arm,p));print(j['key'],arm,'PASS',flush=True)
    folders=[ROOT/(j['key']+'_'+arm) for arm in ['baseline','candidate']]
    errors=compare_hist(*[read(f/'history.json') for f in folders],p['candidate_limits'])
    a=q.WithdrawalGpu.restore(folders[0]/'final.npz');c=b.Candidate.restore(folders[1]/'final.npz');endpoint=b.compare(a,c);del a,c;torch.cuda.empty_cache()
    comparisons.append(dict(case=j['key'],errors=errors,endpoint=endpoint));write(ROOT/'backend-comparisons.json',comparisons)
    if i%2:
     fine=p['jobs'][i-1]['key'];refined=j['key']
     for arm in ['baseline','candidate']:
      e=compare_hist(read(ROOT/(fine+'_'+arm)/'history.json'),read(ROOT/(refined+'_'+arm)/'history.json'),p['timestep_limits']);write(ROOT/f'h{j["seed"]}_{arm}_timestep.json',e)
   # Repeat short matched timings only after full-window numerical gates pass.
   trials=[];source=ROOT/(p['jobs'][1]['key']+'_baseline')/'restart.npz'
   for repeat in range(3):
    a=q.WithdrawalGpu.restore(source);c=b.Candidate.restore(source);a._fixed_target=a.target.clone();c._fixed_target=c.target.clone()
    for _ in range(5):b.checked_step(a);b.checked_step(c)
    values={}
    for arm,sim in ([('baseline',a),('candidate',c)] if repeat%2==0 else [('candidate',c),('baseline',a)]):values[arm]=b.timing(lambda:b.checked_step(sim),200)
    trials.append(dict(repeat=repeat,timing=values,errors=b.compare(a,c)));del a,c,sim;torch.cuda.empty_cache()
   verify(p);write(ROOT/'report.json',dict(passed=True,results=results,comparisons=comparisons,timing_trials=trials,seconds=time.perf_counter()-began,production_changed=False,scope='Two histories, mature constant-adhesion 16-cell six-unit abrupt-low transitions only. Pending separate review; no automatic adoption.'))
   write(ROOT/'status.json',dict(state='completed_pending_review',completed=8,seconds=time.perf_counter()-began))
  except Exception as e:
   write(ROOT/'status.json',dict(state='failed',completed=len(results),error=repr(e),seconds=time.perf_counter()-began));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);args=parser.parse_args();globals()[args.action]()
