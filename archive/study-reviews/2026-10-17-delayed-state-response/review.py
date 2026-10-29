"""Saved-data audit with independent RHS, BDF and factorial reconstruction."""
import json,hashlib,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,trapezoid
R=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/delayed-state-response');O=Path(__file__).parent
read=lambda f:json.loads(Path(f).read_text())
def digest(f):return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def check(ok,msg):
 if not ok:raise ValueError(msg)
def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))
p=read(R/'protocol.json');s=read(R/'summary.json');check(read(R/'status.json')['state']=='completed_pending_review','Incomplete');began=time.monotonic();pins={};data={};reports=[];maxwave=0.;maxlog=0.
for f,h in {**p['source_sha256'],**p['input_sha256']}.items():check(digest(f)==h,'Input drift '+f)
a=read('docs/crossed_state_response_assessment.json');parent=read(Path(a['root'])/'protocol.json')
for seed in [1101,1102,1103]:
 cs=[c for c in p['contexts'] if c['history']==seed];check(len(cs)==4,'Factorial cells');reference=.1*min(c['transfer_initial'][0][c['cell']]*c['volumes'][c['cell']] for c in cs)
 for c in cs:
  folder=R/c['key'];record=read(folder/'result.json');f=folder/'paths.npz';check(digest(f)==record['paths_sha256'],'Array drift');pins[str(f)]=digest(f);pins[str(folder/'result.json')]=digest(folder/'result.json')
  original=next(x for x in parent['contexts'] if x['key']==c['key']);cell=c['cell'];v=np.array(c['volumes']);d=np.array(c['delta']);start=np.array(original['initial']);np.testing.assert_array_equal(start,c['transfer_initial']);check(c['dose']==original['dose']==reference,'Dose changed')
  np.testing.assert_array_equal(d,original['delta']);np.testing.assert_array_equal(v,original['volumes'])
  check(abs(v@d).max()<1e-10 and abs(d.sum(1)).max()<1e-10,'Conservation')
  with np.load(c['relaxation_source']) as relax:
   u=relax['control_dop'][-1].copy();np.testing.assert_array_equal(u,c['initial'])
  def relax_rhs(t,y):
   aa,bb=y.reshape(2,16);return np.array([aa*aa/bb-aa+.02*(d@aa),2*(aa*aa-bb)+.55*(d@bb)]).ravel()
  delay=solve_ivp(relax_rhs,(0,24),start.ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=np.arange(161)*.15);check(delay.success and np.isfinite(delay.y).all() and (delay.y>0).all(),'Relaxation BDF');independent_initial=delay.y[:,-1].reshape(2,16)
  with np.load(c['relaxation_source']) as relax:check(abs(np.log(delay.y.T.reshape(161,2,16)/relax['control_dop'])).max()<=1e-5,'Delay error')
  with np.load(f) as z:z={k:z[k].copy() for k in z.files}
  t=z['times'];np.testing.assert_array_equal(t,np.arange(161)*.15)
  for sign,key in [(0,'control'),(-1,'minus'),(1,'plus')]:
   initial=u.copy();initial[0,cell]+=sign*reference/v[cell];trial=next(x for x in record['trials'] if x['sign']==sign);check(abs((initial[0,cell]-u[0,cell])*v[cell]-trial['delivered'])<1e-20,'Dose record')
   check(abs(trial['delivered']-sign*reference)<=1e-10*reference,'Delivered amount')
   def fun(t,y):
    aa,bb=y.reshape(2,16);return np.array([aa*aa/bb-aa+.02*(d@aa),2*(aa*aa-bb)+.55*(d@bb)]).ravel()
   bdf_start=independent_initial.copy();bdf_start[0,cell]+=sign*reference/v[cell]
   sol=solve_ivp(fun,(0,24),bdf_start.ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=t);check(sol.success and np.isfinite(sol.y).all() and (sol.y>0).all(),'BDF');z[key+'_bdf']=sol.y.T.reshape(161,2,16)
   for m in ['dop','radau']:
    np.testing.assert_array_equal(z[key+'_'+m][0],initial);check(np.isfinite(z[key+'_'+m]).all() and (z[key+'_'+m]>0).all(),'Saved positivity')
   err=float(abs(np.log(z[key+'_dop']/z[key+'_bdf'])).max());maxlog=max(maxlog,err);check(err<=1e-5,'BDF log');check(abs(np.log(z[key+'_dop']/z[key+'_radau'])).max()<=1e-5,'Production log');reports.append(dict(case=c['key'],sign=sign,bdf_log_error=err))
  data[c['key']]=z
comparisons=[]
for seed in [1101,1102,1103]:
 cs=[c for c in p['contexts'] if c['history']==seed]
 for context in ['low','high']:
  ca,cb=[next(c for c in cs if c['context']==context and c['state']==state) for state in ['low','high']];cell=ca['cell'];x,y=[data[c['key']]['control_dop'] for c in [ca,cb]];dist=[float(np.sqrt(np.mean(np.log(x[k,:,cell]/y[k,:,cell])**2))) for k in [0,40,160]];rec=next(x for x in s['relaxation'] if x['history']==seed and x['context']==context);np.testing.assert_allclose(dist,rec['target_log_rms_at_0_6_24'],rtol=0,atol=1e-14)
 for sign,key in [(-1,'minus'),(1,'plus')]:
  w={m:{} for m in ['dop','radau','bdf']}
  for c in cs:
   z=data[c['key']];cell=c['cell'];pair=(c['context'],c['state'])
   for m in w:w[m][pair]=(z[key+'_'+m][:,:,cell]-z['control_'+m][:,:,cell])*c['volumes'][cell]/c['dose']
   error=float(abs(w['dop'][pair]-w['bdf'][pair]).max());maxwave=max(maxwave,error);check(error<=1e-5,'BDF waveform');check(abs(w['dop'][pair]-w['radau'][pair]).max()<=1e-5,'Production waveform')
  e={}
  for m,x in w.items():
   ll,lh,hl,hh=[x[k] for k in [('low','low'),('low','high'),('high','low'),('high','high')]]
   e[m]=dict(state_in_low=lh-ll,state_in_high=hh-hl,context_at_low=hl-ll,context_at_high=hh-lh,interaction=(hh-hl)-(lh-ll))
  for window in [6.,24.]:
   keep=t<=window+1e-10;ts=t[keep]
   for effect in e['dop']:
    distances={m:rms(x[effect][keep],ts) for m,x in e.items()};threshold=max(.01,5*rms((e['dop'][effect]-e['radau'][effect])[keep],ts));rec=next(x for x in s['comparisons'] if (x['history'],x['sign'],x['window'],x['effect'])==(seed,sign,window,effect));check(abs(rec['threshold']-threshold)<1e-14,'Threshold');check(all((value>threshold)==rec['resolved'] for value in distances.values()),'Classification')
    for m in ['dop','radau']:check(abs(distances[m]-rec['distances'][m])<1e-14,'Distance')
    comparisons.append(dict(history=seed,sign=sign,window=window,effect=effect,distances=distances,resolved=rec['resolved']))
check(len(reports)==36 and len(comparisons)==60,'Completeness')
for f in [R/'protocol.json',R/'status.json',R/'summary.json']:pins[str(f)]=digest(f)
result=dict(passed=True,protocol_sha256=digest(R/'protocol.json'),reports=reports,comparisons=comparisons,max_bdf_log_error=maxlog,max_bdf_waveform_error=maxwave,evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began)
(O/'review.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({k:result[k] for k in ['passed','max_bdf_log_error','max_bdf_waveform_error','seconds']}))
