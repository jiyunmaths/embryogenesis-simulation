"""Read-only review of saved qualification evidence; independent BDF controls."""
import json,hashlib,time
from pathlib import Path
from datetime import datetime,timezone
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path('output/studies/fresh-moving-neighbors-qualification')
OUT=Path('archive/study-reviews/2026-10-15-fresh-moving-neighbors-qualification')
def read(p):return json.loads(Path(p).read_text())
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def write(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def check(ok,message):
 if not ok:raise ValueError(message)
started=time.monotonic();p=read(ROOT/'protocol.json');st=read(ROOT/'status.json')
check(st['state']=='completed_pending_review' and st['completed']==36,'Incomplete study')
evidence={}
for file,expected in {**p['source_sha256'],**p['input_sha256']}.items():
 check(digest(file)==expected,'Input/source changed: '+file)
for f in [ROOT/'protocol.json',ROOT/'status.json',ROOT/'pairs.json']:
 evidence[str(f.resolve())]=digest(f)
results=[];histories={};prefix_max={};counts=0
maxima=dict(conservation=0.,row_sum=0.,weighted_symmetry=0.,spectrum=0.,bdf_log_error=0.,recorded_frozen_solver_error=0.,boundary=0.)
for j in p['jobs']:
 folder=ROOT/j['key'];result=read(folder/'result.json');prefix=read(folder/'prefix.json');hs=read(folder/'history.json')
 check(result['passed'] and prefix['passed'] and prefix['steps']==8 and prefix['exact_restore'],'Failed recorded gate')
 for k,v in prefix['errors'].items():
  check(v<=p['prefix_limits'][k],'Prefix tolerance');prefix_max[k]=max(prefix_max.get(k,0),v)
 for file,expected in result['evidence_sha256'].items():
  check(digest(file)==expected,'Checkpoint/chemistry bytes changed: '+file);evidence[file]=expected
 for f in [folder/'result.json',folder/'prefix.json',folder/'history.json']:
  evidence[str(f.resolve())]=digest(f)
 check(len(hs)==41,'Observation count')
 cell=hs[0]['ids'].index(j['cell_id']);histories[j['key']]=hs
 with np.load(folder/'chemistry.npz') as z:
  moving=z['moving'].copy();frozen=z['frozen'].copy();times=z['times'].copy()
 check(moving.shape==(41,2,16) and frozen.shape==moving.shape,'Chemistry shape')
 check(np.isfinite(moving).all() and np.isfinite(frozen).all() and (moving>0).all() and (frozen>0).all(),'Chemical validity')
 np.testing.assert_allclose(times,np.arange(41)*.15,rtol=0,atol=1e-12)
 np.testing.assert_array_equal(moving[0],np.array(j['initial']))
 for k,h in enumerate(hs):
  check(h['ids']==hs[0]['ids'] and h['parents']==hs[0]['parents'] and not h['dividing_ids'],'Correspondence')
  check(abs(h['time']-258-times[k])<1e-10,'Physical clock')
  np.testing.assert_array_equal(moving[k],h['chemistry'])
  check(all(x==1 for x in h['nondividing_components']) and h['boundary_occupancy']<.01,'Boundary/connectivity')
  maxima['boundary']=max(maxima['boundary'],h['boundary_occupancy'])
  v=np.array(h['volumes']);d=np.array(h['delta']);g=v[:,None]*d;np.fill_diagonal(g,0)
  check((v>0).all() and np.min(g)>=0,'Transport positivity')
  for name,value in [('conservation',abs(v@d).max()),('row_sum',abs(d.sum(1)).max()),('weighted_symmetry',abs(g-g.T).max())]:
   maxima[name]=max(maxima[name],float(value));check(value<1e-10,name)
  sym=-np.sqrt(v[:,None]/v[None,:])*d
  ev=np.linalg.eigvalsh(sym);err=float(abs(ev-np.array(h['spectrum'])).max())
  maxima['spectrum']=max(maxima['spectrum'],err);check(err<1e-9,'Spectrum mismatch')
 # Recover initial unmodulated symmetric conductances for an independent ODE.
 v=np.array(hs[0]['volumes']);g=v[:,None]*np.array(hs[0]['delta']);np.fill_diagonal(g,0)
 initial_scale=j['final_scale'] if j['duration']==0 else 1.
 g[cell,:]/=initial_scale;g[:,cell]/=initial_scale
 def fun(t,y):
  s=j['final_scale'] if j['duration']==0 else 1+(j['final_scale']-1)*min(max(t/j['duration'],0),1)
  gg=g.copy();gg[cell,:]*=s;gg[:,cell]*=s
  d=(gg-np.diag(gg.sum(1)))/v[:,None]
  a,b=y.reshape(2,16)
  return np.array([a*a/b-a+.02*(d@a),2*(a*a-b)+.55*(d@b)]).ravel()
 sol=solve_ivp(fun,(0,6),np.array(j['initial']).ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=times)
 check(sol.success and np.isfinite(sol.y).all() and (sol.y>0).all(),'Independent BDF failure')
 err=float(abs(np.log(sol.y.T.reshape(41,2,16)/frozen)).max());check(err<1e-5,'Independent frozen check')
 maxima['bdf_log_error']=max(maxima['bdf_log_error'],err)
 maxima['recorded_frozen_solver_error']=max(maxima['recorded_frozen_solver_error'],result['frozen_solver_error'])
 # Inspect correction-aware checkpoint timing and intervention metadata.
 for name,elapsed in [('prepared.npz',0.),('restart.npz',3.),('final.npz',6.)]:
  with np.load(folder/name) as z:
   m=json.loads(str(z['metadata']));w=json.loads(str(z['withdrawal']))
   check(m['time']==258+elapsed and abs(m['step_number']*m['config']['dt']-m['time'])<1e-10,'Checkpoint clock')
   check(w==dict(cell_id=j['cell_id'],origin=258.,duration=j['duration'],final_scale=j['final_scale']),'Checkpoint schedule')
   check(not m['divisions'] and len(json.loads(str(z['event_audits'])))==15,'Checkpoint cleavage')
   np.testing.assert_array_equal(z['ids'],hs[0]['ids'])
   u=np.stack([z['activator'],z['inhibitor']]);e=z['chemical_correction']
   check(np.isfinite(e).all() and (abs(e)<=2*np.spacing(u)).all(),'Chemical correction')
   if elapsed==0:np.testing.assert_array_equal(u,j['initial']);check(not np.any(e),'Prepared correction')
   if elapsed==6:np.testing.assert_array_equal(u,moving[-1])
 results.append(dict(case=j['key'],history=j['seed'],level=j['level'],schedule=j['schedule'],start_branch=j['start_branch'],
  bdf_log_error=err,seconds=result['seconds'],target_initial=moving[0,:,cell].tolist(),target_final=moving[-1,:,cell].tolist(),
  moving_frozen_log_max=float(abs(np.log(moving/frozen)).max()),moving_frozen_target_log_max=float(abs(np.log(moving[:,:,cell]/frozen[:,:,cell])).max())))
 counts+=1
 write(OUT/'progress.json',dict(reviewed=counts,total=36,seconds=time.monotonic()-started))
 print(j['key'],'reviewed',flush=True)
pairs=[];saved=read(ROOT/'pairs.json')
for i in range(0,36,2):
 jobs=p['jobs'][i:i+2];a,b=[histories[j['key']] for j in jobs]
 err=dict(chemical_log_max=0.,polarity_abs_max=0.,relative_volume_max=0.,relative_transport_max=0.,unmatched_observations_max=0)
 for x,y in zip(a,b):
  check(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10,'Pair alignment')
  d,e=np.array(x['delta']),np.array(y['delta'])
  cur=dict(chemical_log_max=float(abs(np.log(np.array(x['chemistry'])/np.array(y['chemistry']))).max()),
   polarity_abs_max=float(abs(np.array(x['polarity'])-np.array(y['polarity'])).max()),
   relative_volume_max=float(abs(np.array(x['volumes'])/np.array(y['volumes'])-1).max()),
   relative_transport_max=float(np.linalg.norm(d-e)/np.linalg.norm(e)))
  for k,v in cur.items():err[k]=max(err[k],v)
 for k,v in err.items():
  check(v<=p['homologous_limits'][k],'Paired limit')
  check(abs(v-saved[i//2]['errors'][k])<1e-14,'Saved pair mismatch')
 pairs.append(dict(cases=[j['key'] for j in jobs],errors=err))
contrasts=[]
for seed in [1101,1102,1103]:
 for schedule in ['intact','abrupt','ramp10']:
  a,b=[next(x for x in results if x['history']==seed and x['schedule']==schedule and x['level']=='fine' and x['start_branch']==branch) for branch in ['low','high']]
  contrasts.append(dict(history=seed,schedule=schedule,target_low=a['target_final'],target_high=b['target_final'],
    target_log_rms_separation=float(np.sqrt(np.mean(np.log(np.array(a['target_final'])/np.array(b['target_final']))**2))),
    moving_frozen_log_max=max(a['moving_frozen_log_max'],b['moving_frozen_log_max'])))
report=dict(passed=True,scope='Six-unit moving-neighbor qualification only; no long persistence or identity acceptance',
 reviewed_utc=datetime.now(timezone.utc).isoformat(),independent_histories=3,paths=36,pairs=pairs,results=results,contrasts=contrasts,
 maxima=maxima,prefix_maxima=prefix_max,protocol_sha256=digest(ROOT/'protocol.json'),original_files_sha256=evidence,
 review_source_sha256=digest(__file__),seconds=time.monotonic()-started,
 limitation='Every-step physical checks and exact replay are execution checks verified through pinned runner and passing reports, not rerun here; saved transport, spectra, paired errors and frozen BDF controls are independently recomputed.')
write(OUT/'review.json',report)
print('PASS',report['seconds'],flush=True)
