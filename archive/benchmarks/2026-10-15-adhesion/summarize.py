import json,hashlib
from pathlib import Path
from datetime import datetime
from zoneinfo import ZoneInfo
import numpy as np
paths=[Path('archive/benchmarks/2026-10-15-adhesion'),Path('archive/benchmarks/2026-10-15-adhesion-fused')]
data=[json.loads((p/'report.json').read_text()) for p in paths]
rows=[];records=[]
for name,p,r in zip(['PyTorch sum/subtract','Fused CUDA sum/subtract'],paths,data):
 assert r['passed'] and not r['production_changed']
 for f,h in r['source_sha256'].items():
  hh=hashlib.sha256()
  with Path(f).open('rb') as stream:
   for block in iter(lambda:stream.read(1048576),b''):hh.update(block)
  assert hh.hexdigest()==h,f
 ratios=[t['samples']['baseline']['wall_ms_per_call']/t['samples']['candidate']['wall_ms_per_call'] for t in r['trials']]
 rows.append(f"| {name} | {r['micro_speedup']:.3f}× | {r['step_baseline_ms']:.2f} → {r['step_candidate_ms']:.2f} | {r['step_speedup']:.3f}× | {100*(1-1/r['step_speedup']):.2f}% |")
 records.append(dict(candidate=name,report=str(p/'report.json'),report_sha256=hashlib.sha256((p/'report.json').read_bytes()).hexdigest(),step_speedup=r['step_speedup'],individual_trial_speedup_range=[min(ratios),max(ratios)],end_errors={k:max(t['endpoint_errors'][k] for t in r['trials']) for k in r['trials'][0]['endpoint_errors']}))
components={k:float(np.median([x['wall_ms_per_call'] for x in v])) for k,v in data[1]['components'].items()}
text='''# Isolated GPU adhesion speed benchmarks

Two candidates were measured on the spare GTX 1080 (8 GB), while the registered scientific experiment continued on the GTX 1080 Ti. Production solver files and scientific checkpoints were not modified. These are engineering benchmarks, not scientific qualification or a demonstrated production-study speedup.

## Measured results

| Candidate | Adhesion-only speedup | Full-step median milliseconds, baseline → candidate | Full-step speedup | Full-step time saved |
| --- | ---: | ---: | ---: | ---: |
'''+ '\n'.join(rows)+'''\n
Both variants exploit constant adhesion in the current polarity-only branch: attraction_i = A (sum_j shell_j - shell_i). The PyTorch candidate uses a reduction followed by subtraction. The fused CUDA candidate loads the 16 shell values per voxel once, computes the sum, and writes all 16 outputs. Neither changes the timestep, chemical method, precision/carry scheme, polarity graph, physical gates, or conservative transport. The candidate rejects nonconstant activity-dependent adhesion.

## Benchmark design and numerical scope

The source is the reviewed history-1101 abrupt-low refined checkpoint at elapsed three, close to the sensitive chemical excursion. The grid is 120 cubed with 16 cells. Each candidate is compared with the original qualified step implementation on the same GPU, at dt=0.0009375. The candidate step is an isolated copy of the original method with exactly the attraction expression replaced; the original source and modified text are saved for inspection. No global monkeypatch or production-source edit is used.

Adhesion microtiming uses seven alternating-order batches of 30 calls after warmup. Full-step timing uses three alternating-order paired trials, each with five equal warmup steps and 200 timed steps. Both arms retain the original per-step audits, positivity and target checks. GPU events and synchronized wall timings are recorded. Restoration, checkpoint I/O, whole-study observation work, and CPU reference prefixes are excluded from full-step timing. The display GPU has background load, so the small PyTorch gain should be treated as marginal rather than a reliable improvement.

For both candidates, all recorded endpoint discrepancies in visible phase, chemical state, polarity, volumes and transport are zero in these short trajectories. The maximum difference in represented phase (visible plus carry) is about 1.11e-16. This is short-window agreement at one checkpoint, not bitwise equivalence of the carry or evidence of full-horizon equivalence. The finer clock reaches elapsed 3.1921875 after warmup plus timed steps. All physical checks pass.

## Where to optimize next

Fixed-state component microtimings on the same GTX 1080 are:

'''
for k,v in components.items():text+=f'* {k.replace("_"," ")}: {v:.2f} ms per call.\n'
text+='''
These isolated timings are not an additive full-step profiler breakdown. Nevertheless, they show that chemistry is a small part of the measured cost, and geometry refresh is substantially more expensive. The fused adhesion result is useful but cannot by itself deliver a large overall speedup. Next, profile the mechanics/geometry kernels and memory traffic, then test spatial-work reduction or kernel fusion while preserving per-step failure checks. Audit fusion may save additional work but has not been benchmarked or qualified here.

Before adopting the fused candidate scientifically: test additional states and the full six-unit transition window, exact restart, paired timesteps, and performance/agreement on the production GTX 1080 Ti once the ongoing study finishes. Broader feedback branches require a separately verified formula. Do not infer a full-study ETA reduction directly from the spare-GPU step ratio.

Raw benchmark code, original/modified step text, timings, correctness records, and CUDA source are in [PyTorch benchmark](../archive/benchmarks/2026-10-15-adhesion/report.json) and [fused CUDA benchmark](../archive/benchmarks/2026-10-15-adhesion-fused/report.json). Source hashes were rechecked when this summary was generated.
'''
Path('docs/adhesion_speed_benchmark.md').write_text(text)
Path('docs/adhesion_speed_benchmark.json').write_text(json.dumps(dict(benchmarks=records,components_ms=components,production_changed=False,scientifically_qualified=False),indent=2)+'\n')
now=datetime.now(ZoneInfo('America/New_York'));p=Path('docs/lab_notebook.md');s=p.read_text();marker='| --- | --- | --- |\n';entry=f'| {now.isoformat(timespec="seconds")} | [Isolated adhesion speed benchmarks](adhesion_speed_benchmark.md) | Spare GTX 1080; production GTX 1080 Ti study continues unchanged. Plain PyTorch full-step speedup {data[0]["step_speedup"]:.3f}×; fused CUDA {data[1]["step_speedup"]:.3f}×. Three paired short trials each retain existing numerical checks; visible fields and chemistry match, effective carry differs at roundoff. One checkpoint only; no scientific backend qualification or full-study speedup claim. |\n';p.write_text(s.replace(marker,marker+entry,1));print(json.dumps(records,indent=2));print(components)
