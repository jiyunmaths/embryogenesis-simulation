import json
from pathlib import Path
import numpy as np
base=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/whole-generation-feedback-h1203-optimized-resume')
a=json.load(open(base/'assessment.json'));d=json.load(open(Path(__file__).with_name('endpoint_review.json')))
assert a['complete'] and a['aggregate_accepted'] and a['primary_resolved']
ref_count=sum(len(r['reference_errors']) for group in d['rows'].values() for r in group.values())
assert ref_count==32
assert all(not r['pending_references'] for group in d['rows'].values() for r in group.values())
for c in ('fine','refined'):
 for arm,v in d['primary_values'][c].items():assert abs(v-a['primary_values'][c][arm])<1e-14
 assert abs(d['interaction'][c]-a['primary_interaction'][c])<1e-14
 for arm,v in d['reference_uncertainties'][c].items():assert abs(v-a['reference_metric_errors'][c][arm])<1e-14
solver=max(sum(v.values()) for v in d['reference_uncertainties'].values());time=d['timestep_uncertainty'];threshold=max(.01,5*max(solver,time))
assert abs(solver-a['conservative_solver_uncertainty'])<1e-14
assert time==a['conservative_timestep_uncertainty']
assert threshold==a['primary_threshold']
assert min(d['interaction'].values())>threshold
old=json.load(open('/home/sji/Documents/Programming/Python/embryogenesis-simulation/archive/study-reviews/2026-11-06-division-feedback/review.json'))['registered_assessment']
summary=dict(passed=True,independent_reference_endpoints=ref_count,primary_interaction=d['interaction'],timestep_uncertainty=time,solver_uncertainty_explicit_double_sum=solver,solver_uncertainty_registered=a['conservative_solver_uncertainty'],threshold=threshold,maximum_endpoint_implementation_error=max(r['explicit_error'] for g in d['rows'].values() for r in g.values()),history1202={k:old[k] for k in ('primary_values','primary_interaction','primary_threshold','conservative_solver_uncertainty','conservative_timestep_uncertainty','decision')},history1203_decision=a['decision'],registered_baseline_overlap_maximum=a['baseline_overlap_maximum'],qualification=a['numerical_acceptance'])
print(json.dumps(summary,indent=2))
