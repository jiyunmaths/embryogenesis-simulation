import json,hashlib,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
R=Path('output/studies/fresh-moving-neighbors-long');O=Path(__file__).parent
read=lambda p:json.loads(Path(p).read_text())
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def check(x,msg):
 if not x:raise ValueError(msg)
p=read(R/'protocol.json');s=read(R/'status.json');check(s['completed']==36 and s['state']=='completed_pending_review','Incomplete')
began=time.monotonic();pins={};reports=[];histories={};arrays={}
for f,h in {**p['input_sha256'],**p['source_sha256']}.items():check(digest(f)==h,'Source drift '+f)
for j in p['jobs']:
 d=R/j['key'];r=read(d/'result.json');pre=read(d/'prefix.json');h=read(d/'history.json');histories[j['key']]=h
 check(r['passed'] and pre['passed'] and pre['exact_restore'] and pre['steps']==8,'Execution checks')
 check(r['exact_restart_elapsed']==[12.,36.] and r['final_time']==330.,'Restarts/horizon')
 check(r['protocol_sha256']==digest(R/'protocol.json'),'Protocol drift')
 for k,v in pre['errors'].items():check(v<=p['prefix_limits'][k],'Prefix error')
 a=r['audit'];check(a['max_volume_error']<.05 and a['min_radius']>=4 and a['max_clipping']==0 and a['dilution_amount_error']<=2e-14,'Physical audit')
 for f,v in r['evidence_sha256'].items():check(digest(f)==v,'Evidence drift '+f);pins[f]=v
 with np.load(d/'chemistry.npz') as z:t=z['times'].copy();u=z['moving'].copy();frozen=z['frozen'].copy()
 arrays[j['key']]=(t,u,frozen);check(len(h)==481 and u.shape==(481,2,16),'Observation count');np.testing.assert_allclose(t,np.arange(481)*.15,rtol=0,atol=1e-10)
 maxres=0.
 for k,row in enumerate(h):
  np.testing.assert_array_equal(u[k],row['chemistry']);check(abs(row['time']-258-t[k])<1e-10 and row['ids']==h[0]['ids'] and row['parents']==h[0]['parents'],'Correspondence')
  check(np.isfinite(u[k]).all() and (u[k]>0).all(),'Positive chemistry')
  v=np.array(row['volumes']);delta=np.array(row['delta']);g=v[:,None]*delta
  res=max(abs(v@delta).max(),abs(delta.sum(1)).max(),abs(g-g.T).max());maxres=max(maxres,float(res));check(res<=1e-10,'Conservation')
  check(row['boundary_occupancy']<.01 and all(n==1 for n in row['nondividing_components']) and not row['dividing_ids'],'Geometry')
 cell=h[0]['ids'].index(j['cell_id']);delta=np.array(h[0]['delta']);mask=np.zeros((16,16),bool);mask[cell,:]=True;mask[:,cell]=True;np.fill_diagonal(mask,False)
 # Initial ramp/intact transport is raw; abrupt initial transport already has the fixed 1% scaling.
 def fun(t,y):
  dd=delta.copy()
  if j['duration']>0:
   scale=1-(1-j['final_scale'])*min(max(t/j['duration'],0),1);dd[mask]*=scale;np.fill_diagonal(dd,0);np.fill_diagonal(dd,-dd.sum(1))
  aa,bb=y.reshape(2,16)
  return np.array([aa*aa/bb-aa+.02*(dd@aa),2*(aa*aa-bb)+.55*(dd@bb)]).ravel()
 cuts=[0.,10.,72.] if j['duration'] else [0.,72.];state=np.array(j['initial']).ravel();bdf=np.empty_like(u);bdf[0]=state.reshape(2,16)
 for lo,hi in zip(cuts[:-1],cuts[1:]):
  ix=np.flatnonzero((t>lo)&(t<=hi));ev=np.unique(np.r_[lo,t[ix],hi]);sol=solve_ivp(fun,(lo,hi),state,method='BDF',rtol=1e-12,atol=1e-14,t_eval=ev);check(sol.success and (sol.y>0).all(),'BDF failure');bdf[ix]=sol.y[:,np.searchsorted(ev,t[ix])].T.reshape(-1,2,16);state=sol.y[:,-1]
 be=float(abs(np.log(bdf/frozen)).max());check(be<1e-5 and r['frozen_solver_log_error']<1e-5,'Frozen control')
 if j['duration']:
  c=r['ramp_crossing'];check(len(c)==2 and c[0]['elapsed']<=10<c[1]['elapsed'] and abs(c[1]['scale']-.01)<1e-14,'Ramp endpoint')
 reports.append(dict(case=j['key'],passed=True,bdf_log_error=be,conservation_error=maxres,population_final_log_activator_sd=float(np.std(np.log(u[-1,0]))),audit=a))
 pins[str(d/'result.json')]=digest(d/'result.json');print(j['key'],'PASS',flush=True)
pairs=[]
for i in range(0,36,2):
 x,y=[histories[j['key']] for j in p['jobs'][i:i+2]];e=dict.fromkeys(p['homologous_limits'],0.)
 for a,b in zip(x,y):
  check(a['ids']==b['ids'] and a['parents']==b['parents'] and abs(a['time']-b['time'])<1e-10,'Pair matching')
  da,db=np.array(a['delta']),np.array(b['delta']);cur=dict(chemical_log_max=float(abs(np.log(np.array(a['chemistry'])/b['chemistry'])).max()),polarity_abs_max=float(abs(np.array(a['polarity'])-b['polarity']).max()),relative_volume_max=float(abs(np.array(a['volumes'])/b['volumes']-1).max()),relative_transport_max=float(np.linalg.norm(da-db)/np.linalg.norm(db)))
  for k,v in cur.items():e[k]=max(e[k],v)
 recorded=read(R/(p['jobs'][i]['key']+'-comparison.json'))
 for k,v in e.items():check(v<=p['homologous_limits'][k] and abs(v-recorded['errors'][k])<1e-14,'Pair mismatch '+k)
 pairs.append(e)
outcomes=[]
for seed in [1101,1102,1103]:
 for schedule in ['intact','abrupt','ramp10']:
  levels=[]
  for level in ['fine','refined']:
   keys=[f'h{seed}_{schedule}_{b}_{level}' for b in ['low','high']];cell=histories[keys[0]][0]['ids'].index(next(j['cell_id'] for j in p['jobs'] if j['key']==keys[0]));out=dict(level=level)
   for arm,idx in [('moving',1),('frozen',2)]:
    lo,hi=[arrays[k][idx] for k in keys];gap=np.sqrt(np.mean(np.log(lo[:,:,cell]/hi[:,:,cell])**2,axis=1));late=gap[320:];label='sustained-late-separation' if late.min()>.1 else 'late-target-convergence' if late.max()<=.001 else 'unresolved'
    out[arm]=dict(classification=label,late_min=float(late.min()),late_max=float(late.max()),endpoint=float(gap[-1]),other_cells_endpoint_log_rms=float(np.sqrt(np.mean(np.delete(np.log(lo[-1]/hi[-1]),cell,axis=1)**2))))
   levels.append(out)
  check(all(levels[0][a]['classification']==levels[1][a]['classification'] for a in ['moving','frozen']),'Outcome timestep change');outcomes.append(dict(history=seed,schedule=schedule,levels=levels))
recorded=read(R/'state-comparisons.json')
for a,b in zip(outcomes,recorded):
 check(a['history']==b['history'] and a['schedule']==b['schedule'],'Outcome correspondence')
 for x,y in zip(a['levels'],b['levels']):
  for arm in ['moving','frozen']:
   check(x[arm]['classification']==y[arm]['classification'] and abs(x[arm]['endpoint']-y[arm]['endpoint'])<1e-12,'Recorded outcome mismatch')
for f in [R/'protocol.json',R/'status.json',R/'state-comparisons.json',R/'pairs.json']:pins[str(f)]=digest(f)
report=dict(passed=True,protocol_sha256=digest(R/'protocol.json'),reports=reports,pairs=pairs,outcomes=outcomes,evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began,limitation='Saved-data audit with independent BDF controls. GPU replay and every-step checks are verified execution records, not rerun. Three existing histories; mature interventions, finite window, residual coupling 1%; not autonomous cell identity.')
(O/'review.json').write_text(json.dumps(report,indent=2)+'\n');print('REVIEW PASS',report['seconds'],flush=True)
