import json,torch
from pathlib import Path
from embryo.fresh_moving_neighbors import WithdrawalGpu
s=WithdrawalGpu.restore('output/studies/fresh-moving-neighbors-refinement/h1101_abrupt_low_refined/restart.npz');torch.set_num_threads(1)
for _ in range(3):s.step();s.audit()
torch.cuda.synchronize()
with torch.profiler.profile(activities=[torch.profiler.ProfilerActivity.CPU,torch.profiler.ProfilerActivity.CUDA]) as prof:
 for _ in range(20):s.step();s.audit()
 torch.cuda.synchronize()
rows={}
for e in prof.events():
 if e.device_type.name=='CUDA':
  r=rows.setdefault(e.name,dict(calls=0,total_us=0.));r['calls']+=1;r['total_us']+=e.time_range.elapsed_us()
ordered=sorted([dict(name=k,**v,ms_per_step=v['total_us']/20000) for k,v in rows.items()],key=lambda x:-x['total_us'])
p=Path('archive/benchmarks/2026-10-15-spatial');(p/'profile.json').write_text(json.dumps(ordered,indent=2)+'\n');prof.export_chrome_trace(str(p/'trace.json'))
print(json.dumps(ordered[:15],indent=2))
