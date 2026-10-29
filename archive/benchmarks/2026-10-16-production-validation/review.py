"""Read-only saved-data audit, independent metric recomputation; no GPU replay."""
import hashlib,json,time,statistics
from pathlib import Path
import numpy as np
R=Path(__file__).parent
read=lambda p:json.loads(Path(p).read_text())
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def check(x,msg):
 if not x:raise ValueError(msg)
def errors(a,b):
 check(len(a)==len(b)==41,'Observation count');e=dict(chemical_log_max=0.,polarity_abs_max=0.,relative_volume_max=0.,relative_transport_max=0.,unmatched_observations_max=0)
 for x,y in zip(a,b):
  check(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10,'Correspondence')
  u,v=np.array(x['chemistry']),np.array(y['chemistry']);d,f=np.array(x['delta']),np.array(y['delta'])
  cur=dict(chemical_log_max=float(abs(np.log(u/v)).max()),polarity_abs_max=float(abs(np.array(x['polarity'])-y['polarity']).max()),relative_volume_max=float(abs(np.array(x['volumes'])/y['volumes']-1).max()),relative_transport_max=float(np.linalg.norm(d-f)/np.linalg.norm(f)))
  for k,v in cur.items():e[k]=max(e[k],v)
 return e
def gate(e,limits,record):
 for k,v in e.items():check(v<=limits[k] and abs(v-record[k])<1e-14,'Metric discrepancy '+k)
began=time.monotonic();p=read(R/'protocol.json');report=read(R/'report.json');s=read(R/'status.json');check(s['state']=='completed_pending_review' and s['completed']==8 and report['passed'],'Incomplete');pins={}
for f,h in {**p['source_sha256'],**p['input_sha256']}.items():check(digest(f)==h,'Source/input drift '+f)
hist={};physical=[]
for result in report['results']:
 key=result['job']['key']+'_'+result['arm'];d=R/key;check(result==read(d/'result.json'),'Result mismatch');pre=read(d/'prefix.json');check(pre['passed'] and pre['exact_restore'] and pre['steps']==8 and result['exact_restart_steps']==8,'Recorded checks')
 for k,v in pre['errors'].items():check(v<=p['prefix_limits'][k],'CPU prefix')
 for f,h in result['evidence_sha256'].items():check(digest(f)==h,'Output drift '+f);pins[f]=h
 h=read(d/'history.json');hist[key]=h;check(len(h)==41,'Length')
 for i,x in enumerate(h):
  check(abs(x['time']-(258+.15*i))<1e-10,'Clock');u=np.array(x['chemistry']);check(np.isfinite(u).all() and (u>0).all(),'Chemistry');vol=np.array(x['volumes']);delta=np.array(x['delta']);g=vol[:,None]*delta
  check(abs(vol@delta).max()<=1e-10 and abs(delta.sum(1)).max()<=1e-10 and abs(g-g.T).max()<=1e-10,'Transport')
  check(x['boundary_occupancy']<.01 and all(n==1 for n in x['nondividing_components']) and not x['dividing_ids'],'Geometry')
 a=result['audit'];check(a['max_volume_error']<.05 and a['min_radius']>=4 and a['max_clipping']==0 and a['dilution_amount_error']<=2e-14,'Physical gates');physical.append(a)
 print(key,'PASS',flush=True)
comparisons=[]
for j,record in zip(p['jobs'],report['comparisons']):
 e=errors(hist[j['key']+'_baseline'],hist[j['key']+'_candidate']);gate(e,p['candidate_limits'],record['errors'])
 # Independently recompute endpoint visible and represented phase without loading both full checkpoints.
 with np.load(R/(j['key']+'_baseline')/'final.npz') as z:
  phi=z['phi'].copy();effective=phi.astype(float)+z['phase_carry']
 with np.load(R/(j['key']+'_candidate')/'final.npz') as z:
  cp=z['phi'];phase=float(abs(phi-cp).max());eff=float(abs(effective-cp.astype(float)-z['phase_carry']).max())
 check(phase<=2e-5 and eff<=2e-5 and abs(phase-record['endpoint']['phase_abs'])<1e-15 and abs(eff-record['endpoint']['effective_phase_abs'])<1e-15,'Endpoint phase')
 comparisons.append(dict(case=j['key'],errors=e,phase_abs=phase,effective_phase_abs=eff))
 del phi,effective,cp
for seed in [1101,1102]:
 for arm in ['baseline','candidate']:
  e=errors(hist[f'h{seed}_abrupt_low_fine_{arm}'],hist[f'h{seed}_abrupt_low_refined_{arm}']);gate(e,p['timestep_limits'],read(R/f'h{seed}_{arm}_timestep.json'))
trials=report['timing_trials'];base=statistics.median(x['timing']['baseline']['wall_ms_per_call'] for x in trials);candidate=statistics.median(x['timing']['candidate']['wall_ms_per_call'] for x in trials)
full=[]
for j in p['jobs']:
 a,b=[next(x for x in report['results'] if x['job']['key']==j['key'] and x['arm']==arm) for arm in ['baseline','candidate']]
 full.append(dict(case=j['key'],step_speedup=a['step_ms']/b['step_ms'],full_path_speedup=a['seconds']/b['seconds'],baseline_seconds=a['seconds'],candidate_seconds=b['seconds']))
for f in [R/'protocol.json',R/'report.json',R/'status.json',R/'backend-comparisons.json',*R.glob('*timestep.json')]:pins[str(f)]=digest(f)
out=dict(passed=True,comparisons=comparisons,baseline_step_ms=base,candidate_step_ms=candidate,step_speedup=base/candidate,step_time_saved_percent=100*(1-candidate/base),paired_trial_speedups=[x['timing']['baseline']['wall_ms_per_call']/x['timing']['candidate']['wall_ms_per_call'] for x in trials],full_paths=full,evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began,limitation='Recorded CPU prefixes and exact GPU replays checked, not rerun. Numerical scope: two mature 16-cell constant-adhesion abrupt-low histories, six units, two clocks. Full path timings include CPU prefix/observations/checkpoint/replay, not evidence hashing. Not full-development or 72-unit qualification; no production integration.')
(R/'review.json').write_text(json.dumps(out,indent=2)+'\n');print('REVIEW PASS',out['step_speedup'],flush=True)
