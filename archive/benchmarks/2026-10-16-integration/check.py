import importlib.util,json,time,types
from pathlib import Path
import numpy as np
import torch
from embryo.optimized_mature_gpu import OptimizedWithdrawalGpu,provenance
from embryo.qualify_development_gpu import read,write,exact,digest
from embryo import fresh_moving_neighbors as q
R=Path(__file__).parent
spec=importlib.util.spec_from_file_location('isolated',Path('archive/benchmarks/2026-10-15-spatial/benchmark.py'));b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
torch.set_num_threads(1);torch.backends.cuda.matmul.allow_tf32=False
p=read('archive/benchmarks/2026-10-16-production-validation/protocol.json');b.LIMITS=p['physical_limits'];began=time.monotonic();reports=[]
for j in p['jobs']:
 folder=R/j['key'];folder.mkdir();source=Path(j['source']);assert digest(source)==p['input_sha256'][str(source)]
 # Benchmark and integrated backend start with the same untouched baseline checkpoint.
 a=b.Candidate.restore(source);c=OptimizedWithdrawalGpu.from_baseline(source)
 a._fixed_target=a.target.clone();c._fixed_target=c.target.clone();exact(a,c)
 for _ in range(200):b.checked_step(a);b.checked_step(c);exact(a,c)
 errors=b.compare(a,c)
 c.checkpoint(folder/'optimized.npz');clone=OptimizedWithdrawalGpu.restore(folder/'optimized.npz');clone._fixed_target=clone.target.clone();exact(c,clone)
 for _ in range(8):b.checked_step(c);b.checked_step(clone);exact(c,clone)
 assert clone.backend_origin==c.backend_origin and clone.withdrawal==c.withdrawal
 try:q.WithdrawalGpu.restore(folder/'optimized.npz')
 except ValueError:pass
 else:raise AssertionError('Legacy backend accepted optimized checkpoint')
 # Restore the baseline state explicitly, then independently exercise CPU-prefix checks.
 del a,c,clone;torch.cuda.empty_cache();c=OptimizedWithdrawalGpu.from_baseline(source)
 fn=types.FunctionType(q.prefix.__code__,dict(q.prefix.__globals__,WithdrawalGpu=OptimizedWithdrawalGpu),q.prefix.__name__)
 fn(folder,j,p,c)
 reports.append(dict(case=j['key'],source_sha256=digest(source),steps_bitwise_equal=200,errors=errors,exact_restart_steps=8,cpu_prefix=read(folder/'prefix.json'),legacy_rejected=True));write(R/'progress.json',reports)
 del c;torch.cuda.empty_cache();print(j['key'],'PASS',flush=True)
write(R/'report.json',dict(passed=True,reports=reports,provenance=provenance(),seconds=time.monotonic()-began,scope='Integrated vs isolated candidate, four 200-step comparisons with exact replay and CPU prefixes. Does not extend six-unit scientific qualification.'))
print('INTEGRATION PASS',flush=True)
