"""Matched warm GPU timings and short-path numerical checks; not long qualification."""
import argparse,json,os,time,statistics
from pathlib import Path
import numpy as np
import torch
from embryo.fresh_moving_neighbors import WithdrawalGpu
from embryo.optimized_mature_gpu import OptimizedWithdrawalGpu,provenance
from embryo.qualify_development_gpu import read,write,digest,pin,verify,exact
from embryo.output_paths import simulation_output_root
R=simulation_output_root()/'benchmarks/2026-10-18-mature-rebenchmark'

def compare(a,b):
 if a.time!=b.time or list(a.ids)!=list(b.ids):raise ValueError('Clock/identity mismatch')
 au=torch.stack((a.activator,a.inhibitor));bu=torch.stack((b.activator,b.inhibitor));ad=a.matrices()[1];bd=b.matrices()[1]
 e=dict(chemical_log=float(torch.abs(torch.log(au/bu)).max()),polarity=float(torch.abs(a.polarity-b.polarity).max()),relative_volume=float(torch.abs(a.geometry[:,0]/b.geometry[:,0]-1).max()),relative_transport=float(torch.linalg.vector_norm(ad-bd)/torch.linalg.vector_norm(ad)),visible_phase=float(torch.abs(a.phi-b.phi).max()),effective_phase=float(torch.abs(a.phi.double()+a.phase_carry-b.phi.double()-b.phase_carry).max()))
 if any(v>(2e-5 if 'phase' in k else 1e-5) for k,v in e.items()):raise FloatingPointError(str(e))
 for sim in [a,b]:
  x=sim.audit()
  if x['max_volume_error']>=.05 or x['min_radius']<4 or x['max_clipping']!=0 or x['dilution_amount_error']>2e-14 or not bool(torch.isfinite(torch.stack((sim.activator,sim.inhibitor))).all()) or not bool((sim.activator>0).all() & (sim.inhibitor>0).all()):raise FloatingPointError('Physical gate')
 return e

def prepare():
 if R.exists():raise FileExistsError(R)
 a=read('docs/moving_delayed_response_assessment.json');review=read(a['review_path']);base=Path(a['root']);parent=read(base/'protocol.json')
 if not a['scoped_moving_delayed_response_accepted'] or digest(a['review_path'])!=a['review_sha256']:raise ValueError('Acceptance')
 jobs=[];inputs=[Path('docs/optimized_rebenchmark.md'),Path('docs/moving_delayed_response_assessment.json'),Path(a['review_path']),base/'protocol.json']
 for seed,context,state,stage in [(1101,'low','high','wait'),(1102,'high','low','wait'),(1103,'high','high','minus')]:
  for level in ['fine','refined']:
   key=f'h{seed}_{context}_{state}_{stage}_{level}';source=base/key/'prepared.npz'
   if digest(source)!=review['evidence_sha256'][str(source.resolve())]:raise ValueError('Source evidence')
   jobs.append(dict(key=key,source=str(source),level=level));inputs.append(source)
 p=dict(jobs=jobs,gpu_uuid=parent['gpu_uuid'],provenance=provenance(),warmup_steps=10,rounds=3,steps_per_round=100,input_sha256=pin(inputs),source_sha256=pin([Path(__file__),*Path('embryo').glob('*.py'),*Path('embryo').glob('*.cu')]))
 R.mkdir(parents=True);write(R/'protocol.json',p);write(R/'status.json',dict(state='prepared'))

def run():
 p=read(R/'protocol.json');verify(p)
 if read(R/'status.json')['state']!='prepared' or os.environ.get('CUDA_VISIBLE_DEVICES')!=p['gpu_uuid'] or provenance()!=p['provenance']:raise ValueError('Protocol/device')
 torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;reports=[];started=time.monotonic()
 try:
  for i,j in enumerate(p['jobs']):
   write(R/'status.json',dict(state='running',completed=len(reports),current=j['key']));a=WithdrawalGpu.restore(j['source']);b=OptimizedWithdrawalGpu.from_baseline(j['source']);initial=compare(a,b)
   for _ in range(p['warmup_steps']):a.step();b.step()
   errors=[compare(a,b)];timings=[]
   for trial in range(p['rounds']):
    row={};order=['original','optimized'] if (i+trial)%2==0 else ['optimized','original']
    for name in order:
     sim=a if name=='original' else b;torch.cuda.synchronize();began=time.perf_counter()
     for _ in range(p['steps_per_round']):sim.step()
     torch.cuda.synchronize();row[name]=time.perf_counter()-began
    row['order']=order;row['speedup']=row['original']/row['optimized'];timings.append(row);errors.append(compare(a,b))
   del a;torch.cuda.empty_cache();folder=R/j['key'];folder.mkdir();cp=folder/'optimized.npz';began=time.perf_counter();b.checkpoint(cp);write_seconds=time.perf_counter()-began;began=time.perf_counter();c=OptimizedWithdrawalGpu.restore(cp);load_seconds=time.perf_counter()-began;exact(b,c)
   for _ in range(8):b.step();c.step();exact(b,c)
   report=dict(case=j['key'],timings=timings,median_speedup=statistics.median(x['speedup'] for x in timings),initial_errors=initial,max_errors={k:max(e[k] for e in errors) for k in errors[0]},compared_steps=310,exact_restart_steps=8,optimized_checkpoint_seconds=write_seconds,optimized_restore_seconds=load_seconds,checkpoint_sha256=digest(cp));reports.append(report);write(folder/'result.json',report);write(R/'progress.json',reports);print(j['key'],report['median_speedup'],report['max_errors'],flush=True)
   del b,c;torch.cuda.empty_cache()
  verify(p);write(R/'report.json',dict(passed=True,reports=reports,seconds=time.monotonic()-started,scope='Six short paired mature contexts, matched warm step timing and exact optimized restart. Not full waiting/challenge qualification.'));write(R/'status.json',dict(state='completed',completed=6))
 except Exception as e:write(R/'status.json',dict(state='failed',completed=len(reports),error=repr(e)));raise
if __name__=='__main__':
 parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);a=parser.parse_args();globals()[a.action]()
