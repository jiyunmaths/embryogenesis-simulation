import json,hashlib,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
R=Path('output/studies/fresh-moving-neighbors-refinement');P=Path('output/studies/fresh-moving-neighbors-qualification');O=Path('archive/study-reviews/2026-10-15-fresh-moving-neighbors-refinement')
def read(p):return json.loads(Path(p).read_text())
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def check(v,msg):
 if not v:raise ValueError(msg)
p=read(R/'protocol.json');s=read(R/'status.json');check(s['state']=='completed_pending_review' and s['completed']==2,'Incomplete')
started=time.monotonic();pins={};reports=[]
for f,h in {**p['input_sha256'],**p['source_sha256']}.items():check(digest(f)==h,'Changed input '+f)
for j in p['jobs']:
 d=R/j['key'];r=read(d/'result.json');pre=read(d/'prefix.json');cmp=read(R/(j['key']+'-comparison.json'))
 check(r['passed'] and pre['passed'] and pre['steps']==8 and pre['exact_restore'],'Execution gate')
 for k,v in pre['errors'].items():check(v<=p['prefix_limits'][k],'Prefix limit')
 for f,h in r['evidence_sha256'].items():check(digest(f)==h,'Changed arrays '+f);pins[f]=h
 # Independently establish identical prepared arrays, including all carry fields.
 with np.load(j['prepared_source']) as a,np.load(d/'prepared.npz') as b:
  check(set(a.files)==set(b.files),'Checkpoint fields changed')
  fields=[]
  for k in a.files:
   if k=='metadata':continue
   x,y=a[k],b[k];check(x.dtype==y.dtype and x.shape==y.shape and x.tobytes()==y.tobytes(),'Prepared array drift '+k);fields.append(k)
  x,y=[json.loads(str(z['metadata'])) for z in [a,b]]
  ca,cb=x.pop('config'),y.pop('config');x.pop('step_number');y.pop('step_number');check(x==y,'Prepared metadata drift')
  for k in ca:
   if k not in ['dt','steps','save_every']:check(ca[k]==cb[k],'Model config drift')
  check(cb['dt']==.0009375 and cb['steps']*cb['dt']==264. and cb['save_every']*cb['dt']==.15,'Refined clock')
 a=read(P/j['reference_case']/'history.json');b=read(d/'history.json');check(len(a)==len(b)==41,'Observations')
 errors=dict.fromkeys(p['homologous_limits'],0.);curve=[];max_conservation=0.
 with np.load(d/'chemistry.npz') as z:
  states=z['moving'].copy();frozen=z['frozen'].copy();times=z['times'].copy()
 for k,(x,y) in enumerate(zip(a,b)):
  check(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10,'Pair correspondence')
  check(abs(y['time']-258-times[k])<1e-10,'Timeline');np.testing.assert_array_equal(states[k],y['chemistry'])
  u,v=np.array(x['chemistry']),np.array(y['chemistry']);da,db=np.array(x['delta']),np.array(y['delta'])
  check(np.isfinite(v).all() and (v>0).all(),'Chemical validity')
  cur=dict(chemical_log_max=float(abs(np.log(u/v)).max()),polarity_abs_max=float(abs(np.array(x['polarity'])-np.array(y['polarity'])).max()),relative_volume_max=float(abs(np.array(x['volumes'])/np.array(y['volumes'])-1).max()),relative_transport_max=float(np.linalg.norm(da-db)/np.linalg.norm(db)))
  for key,value in cur.items():errors[key]=max(errors[key],value)
  curve.append(cur['chemical_log_max'])
  vol=np.array(y['volumes']);g=vol[:,None]*db
  res=float(abs(vol@db).max());max_conservation=max(max_conservation,res)
  check(res<1e-10 and abs(db.sum(1)).max()<1e-10 and abs(g-g.T).max()<1e-10,'Conservation/symmetry')
  check(y['boundary_occupancy']<.01 and all(n==1 for n in y['nondividing_components']) and not y['dividing_ids'],'Geometry gate')
 for key,v in errors.items():
  check(v<=p['homologous_limits'][key],'Refinement threshold');check(abs(v-cmp['errors'][key])<1e-14,'Recorded comparison mismatch')
 check(errors['chemical_log_max']<j['original_chemical_error'],'No improvement')
 # The constant abruptly reduced initial operator is the frozen reference.
 delta=np.array(b[0]['delta'])
 def fun(t,z):
  u,v=z.reshape(2,16)
  return np.array([u*u/v-u+.02*(delta@u),2*(u*u-v)+.55*(delta@v)]).ravel()
 sol=solve_ivp(fun,(0,6),np.array(j['initial']).ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=times)
 check(sol.success and (sol.y>0).all(),'BDF failure');be=float(abs(np.log(sol.y.T.reshape(41,2,16)/frozen)).max());check(be<1e-5,'Frozen agreement')
 cell=b[0]['ids'].index(j['cell_id'])
 reports.append(dict(history=j['seed'],passed=True,errors=errors,original_error=j['original_chemical_error'],improvement_factor=j['original_chemical_error']/errors['chemical_log_max'],peak_elapsed=float(times[int(np.argmax(curve))]),endpoint_log_error=curve[-1],target_endpoint=states[-1,:,cell].tolist(),bdf_log_error=be,conservation_residual=max_conservation,identical_prepared_array_fields=fields))
 for f in [d/'history.json',d/'prefix.json',d/'result.json',R/(j['key']+'-comparison.json')]:pins[str(f.resolve())]=digest(f)
 print(j['key'],'PASS',flush=True)
for f in [R/'protocol.json',R/'status.json',R/'comparisons.json']:pins[str(f.resolve())]=digest(f)
report=dict(passed=True,scope='Two same-initial-state six-unit abrupt-low refinement cases only',reports=reports,protocol_sha256=digest(R/'protocol.json'),evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-started,limitation='Exact GPU replay and every-step physical gates are recorded execution checks, not rerun by this saved-data audit.')
(O/'review.json').write_text(json.dumps(report,indent=2)+'\n');print('Review PASS',report['seconds'])
