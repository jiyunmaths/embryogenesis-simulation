import importlib.util,json,tempfile,time
from pathlib import Path
import torch
from embryo.qualify_development_gpu import read,write,digest,exact
from embryo.fresh_moving_neighbors import WithdrawalGpu
spec=importlib.util.spec_from_file_location('spatial_benchmark',Path(__file__).with_name('benchmark.py'));b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
b.LIMITS=read('output/studies/fresh-moving-neighbors-long/protocol.json')['physical_limits'];torch.set_num_threads(1)
review=read('archive/study-reviews/2026-10-15-fresh-moving-neighbors-qualification/review.json');results=[]
for key in ['h1102_intact_high_fine','h1103_ramp10_low_fine']:
 source=Path('output/studies/fresh-moving-neighbors-qualification')/key/'prepared.npz'
 if digest(source)!=review['original_files_sha256'][str(source.resolve())]:raise ValueError('Source changed')
 a=WithdrawalGpu.restore(source);c=b.Candidate.restore(source);a._fixed_target=a.target.clone();c._fixed_target=c.target.clone()
 for _ in range(200):b.checked_step(a);b.checked_step(c)
 errors=b.compare(a,c)
 with tempfile.TemporaryDirectory(prefix='embryo-spatial-restart-') as temp:
  path=Path(temp)/'candidate.npz';c.checkpoint(path);clone=b.Candidate.restore(path);clone._fixed_target=clone.target.clone();exact(c,clone)
  for _ in range(8):b.checked_step(c);b.checked_step(clone);exact(c,clone)
  if c.withdrawal!=clone.withdrawal:raise ValueError('Restart schedule changed')
 results.append(dict(case=key,source_sha256=digest(source),steps=200,errors=errors,exact_restart_steps=8,passed=True))
 write(Path(__file__).with_name('additional_checks.json'),results);print(results[-1],flush=True)
 del a,c,clone;torch.cuda.empty_cache()
