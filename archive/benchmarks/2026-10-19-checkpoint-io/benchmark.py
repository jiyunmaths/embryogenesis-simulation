"""Matched checkpoint storage timings, payload identity and exact restart."""
import json,time,os
from pathlib import Path
import numpy as np
import torch
from embryo.checkpoint_io import payload,write_npz,SinglePassOptimizedGpu
from embryo.optimized_mature_gpu import OptimizedWithdrawalGpu,provenance
from embryo.qualify_development_gpu import read,write,digest,pin,verify,exact
from embryo.output_paths import simulation_output_root
R=simulation_output_root()/'benchmarks/2026-10-19-checkpoint-io'
if R.exists():raise FileExistsError(R)
a=read('docs/optimized_delayed_qualification_assessment.json');review=read(a['review_path']);assert a['scoped_optimized_delayed_accepted'] and digest(a['review_path'])==a['review_sha256'];base=Path(a['root']);jobs=[]
for key in ['h1101_low_high_wait_fine','h1103_low_high_minus_refined']:
 source=base/key/'final.npz';assert digest(source)==review['evidence_sha256'][str(source.resolve())];jobs.append(dict(key=key,source=str(source)))
R.mkdir(parents=True);p=dict(jobs=jobs,provenance=provenance(),gpu_uuid='GPU-2991ab3d-dcbd-41f3-eac1-133be278f56e',input_sha256=pin([Path('docs/checkpoint_io_benchmark.md'),Path('docs/optimized_delayed_qualification_assessment.json'),Path(a['review_path']),*[Path(j['source']) for j in jobs]]),source_sha256=pin([Path(__file__),Path('embryo/checkpoint_io.py'),Path('tests/test_checkpoint_io.py'),*Path('embryo').glob('*.py')]))
write(R/'protocol.json',p);assert os.environ['CUDA_VISIBLE_DEVICES']==p['gpu_uuid'];torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False;began=time.monotonic();reports=[]
try:
 for j in jobs:
  write(R/'status.json',dict(state='running',completed=len(reports),current=j['key']));folder=R/j['key'];folder.mkdir();sim=OptimizedWithdrawalGpu.restore(j['source']);torch.cuda.synchronize();t=time.perf_counter();sim.checkpoint(folder/'legacy.npz');torch.cuda.synchronize();legacy_seconds=time.perf_counter()-t;print(j['key'],'legacy write',legacy_seconds,flush=True)
  t=time.perf_counter();data=payload(sim);torch.cuda.synchronize();capture_seconds=time.perf_counter()-t;variants=[]
  for name,level in [('deflate6',6),('deflate1',1),('stored',None)]:
   path=folder/(name+'.npz');t=time.perf_counter();write_npz(path,data,compression=level);seconds=time.perf_counter()-t
   with np.load(folder/'legacy.npz',allow_pickle=False) as old,np.load(path,allow_pickle=False) as new:
    assert set(old.files)==set(new.files)
    for key in old.files:
     x,y=old[key],new[key];assert x.dtype==y.dtype and x.shape==y.shape and x.tobytes()==y.tobytes(),key
   reference=OptimizedWithdrawalGpu.restore(folder/'legacy.npz');t=time.perf_counter();clone=SinglePassOptimizedGpu.restore(path);torch.cuda.synchronize();restore_seconds=time.perf_counter()-t;exact(reference,clone);assert reference.withdrawal==clone.withdrawal and reference.backend_origin==clone.backend_origin
   for _ in range(8):reference.step();clone.step();exact(reference,clone)
   variants.append(dict(mode=name,compression=level,capture_seconds=capture_seconds,write_seconds=seconds,total_write_seconds=capture_seconds+seconds,restore_seconds=restore_seconds,bytes=path.stat().st_size,all_fields_bitwise_equal=True,exact_restart_steps=8,sha256=digest(path)));del reference,clone;torch.cuda.empty_cache();print(j['key'],name,'write',seconds,'PASS',flush=True)
  # Exercise the production subclass checkpoint entry point, not only payload/serializer helpers.
  fast=SinglePassOptimizedGpu.restore(folder/'legacy.npz');t=time.perf_counter();fast.checkpoint(folder/'api.npz');api_seconds=time.perf_counter()-t
  with np.load(folder/'api.npz') as z:
   assert set(z.files)==set(data)
   for k,v in data.items():assert z[k].dtype==np.asarray(v).dtype and z[k].tobytes()==np.asarray(v).tobytes(),k
  clone=OptimizedWithdrawalGpu.restore(folder/'api.npz');exact(fast,clone)
  for _ in range(8):fast.step();clone.step();exact(fast,clone)
  rec=dict(case=j['key'],legacy_write_seconds=legacy_seconds,legacy_bytes=(folder/'legacy.npz').stat().st_size,legacy_sha256=digest(folder/'legacy.npz'),variants=variants,api_write_seconds=api_seconds,api_exact_restart_steps=8,api_sha256=digest(folder/'api.npz'));reports.append(rec);write(folder/'result.json',rec);write(R/'progress.json',reports);del sim,fast,clone,data;torch.cuda.empty_cache()
 verify(p);write(R/'report.json',dict(passed=True,reports=reports,seconds=time.monotonic()-began,scope='Two matched mature checkpoints, exact dtype/shape/bitwise payload parity, eight-step exact replay for all formats and subclass API. Timings include OS page cache; no fsync/cold-read or power-loss durability claim.'))
 write(R/'status.json',dict(state='completed',completed=len(reports)))
except Exception as e:write(R/'status.json',dict(state='failed',completed=len(reports),error=repr(e)));raise
