"""Independent input, amount, finite-network BDF and factorial waveform audit."""
import json,hashlib,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,trapezoid
R=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/crossed-age-response');O=Path(__file__).parent
read=lambda p:json.loads(Path(p).read_text())
digest=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
def check(x,msg):
 if not x:raise ValueError(msg)
def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))
began=time.monotonic();p=read(R/'protocol.json');s=read(R/'status.json');summary=read(R/'summary.json');check(s['state']=='completed_pending_review' and s['completed']==48,'Incomplete')
for f,h in {**p['source_sha256'],**p['input_sha256']}.items():check(digest(f)==h,'Input drift '+f)
check(len(p['contexts'])==48 and len(summary['comparisons'])==216,'Counts');ts=np.arange(161)*.15;data={};bdfs={};pins={};maxlog=0.;reused=0
for c in p['contexts']:
 d=R/c['key'];r=read(d/'result.json');check(r['context']==c and digest(d/'paths.npz')==r['paths_sha256'],'Result drift')
 pins[str(d/'paths.npz')]=digest(d/'paths.npz');pins[str(d/'result.json')]=digest(d/'result.json')
 recipient=read(c['recipient_source'])[0];donor=read(c['donor_source'])[0];cell=recipient['ids'].index(c['cell_id']);dc=donor['ids'].index(c['donor_cell_id'])
 check(recipient['time']==c['environment_age'] and donor['time']==c['state_age'],'Source ages')
 check(recipient['ids']==donor['ids']==c['ids'],'IDs');v=np.array(recipient['volumes']);delta=np.array(recipient['delta']);u=np.array(recipient['chemistry']);u[:,cell]=np.array(donor['chemistry'])[:,dc]
 np.testing.assert_array_equal(u,c['initial']);np.testing.assert_array_equal(v,c['volumes']);np.testing.assert_array_equal(delta,c['delta']);np.testing.assert_array_equal((u-np.array(recipient['chemistry']))*v[None,:],c['transfer_amounts'])
 check(c['dose']>0 and c['dose']<=.1*v[cell]*u[0,cell],'Dose safety')
 check(max(abs(v@delta).max(),abs(delta.sum(1)).max(),abs(v[:,None]*delta-(v[:,None]*delta).T).max())<1e-10,'Conservation')
 with np.load(d/'paths.npz') as z:arrays={k:z[k].copy() for k in z.files}
 np.testing.assert_allclose(arrays['times'],ts,rtol=0,atol=1e-12)
 def fun(t,y):
  a,b=y.reshape(2,16);return np.stack((a*a/b-a+.02*(delta@a),2*(a*a-b)+.55*(delta@b))).ravel()
 trial_data={}
 for trial in c['trials']:
  initial=np.array(trial['initial']);sign=trial['sign'];label=trial['label'];change=(initial-u)*v[None,:];expected=np.zeros_like(u);expected[0,cell]=sign*c['dose'];check(abs(change-expected).max()<=1e-10*c['dose'],'Unaccounted dose')
  check(abs(trial['delivered']-change[0,cell])<=1e-10*c['dose'],'Delivered amount')
  if trial['reuse']:
   with np.load(trial['reuse']) as z:np.testing.assert_array_equal(arrays[label+'_dop'],z['frozen'])
   check(c['environment_age']==c['state_age'],'Cross-age reuse');reused+=1
  else:check(c['environment_age']!=c['state_age'],'Missing reuse')
  sol=solve_ivp(fun,(0,24),initial.ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=ts)
  check(sol.success and (sol.y>0).all(),'Independent integration');bf=sol.y.T.reshape(161,2,16);trial_data[label]=bf
  for m in ['dop','radau']:
   a=arrays[label+'_'+m];check(a.shape==(161,2,16) and np.isfinite(a).all() and (a>0).all(),'Chemical validity');np.testing.assert_array_equal(a[0],initial)
   err=float(abs(np.log(bf/a)).max());maxlog=max(maxlog,err);check(err<=1e-5,'BDF trajectory error')
 data[c['key']]=arrays;bdfs[c['key']]=trial_data
 print(c['key'],'PASS',flush=True)
# Reconstruct each contrast explicitly; no simulation analysis functions are imported.
comparisons=[];maxwave=0.
for seed in [1101,1102,1103]:
 for pos in ['low','high']:
  cs=[c for c in p['contexts'] if c['history']==seed and c['position']==pos];check(len(cs)==8,'Factorial completeness');check(len(set(c['dose'] for c in cs))==1,'Unmatched doses')
  for sign,label in [(-1,'minus'),(1,'plus')]:
   waves={m:{} for m in ['dop','radau','bdf']}
   for c in cs:
    k=c['key'];pair=(c['environment_age'],c['state_age'],c['state']);cell=c['cell'];scale=c['volumes'][cell]/c['dose']
    for m in waves:
     z=bdfs[k] if m=='bdf' else data[k];suffix='' if m=='bdf' else '_'+m
     w=(z[label+suffix][:,:,cell]-z['control'+suffix][:,:,cell])*scale;waves[m][pair]=w;np.testing.assert_allclose(w[0],[sign,0],rtol=0,atol=1e-9)
    maxwave=max(maxwave,float(abs(waves['bdf'][pair]-waves['dop'][pair]).max()),float(abs(waves['bdf'][pair]-waves['radau'][pair]).max()))
   es={}
   for m,w in waves.items():
    e={(a,b):w[a,b,'high']-w[a,b,'low'] for a in [18,78] for b in [18,78]}
    es[m]={**{f'state_separation_env{a}_state{b}':val for (a,b),val in e.items()},**{f'state_age_at_env{a}':e[a,78]-e[a,18] for a in [18,78]},**{f'environment_age_at_state{b}':e[78,b]-e[18,b] for b in [18,78]},'age_interaction':e[78,78]-e[78,18]-e[18,78]+e[18,18]}
   for window in [6.,24.]:
    keep=ts<=window+1e-10;t=ts[keep]
    for name in es['dop']:
     rec=next(x for x in summary['comparisons'] if (x['history'],x['position'],x['sign'],x['window'],x['effect'])==(seed,pos,sign,window,name));threshold=max(.01,5*rms((es['dop'][name]-es['radau'][name])[keep],t));check(abs(threshold-rec['threshold'])<1e-12,'Threshold')
     vals={m:rms(e[name][keep],t) for m,e in es.items()}
     for m in ['dop','radau']:check(abs(vals[m]-rec['distances'][m])<1e-10,'Recorded contrast')
     check(all((v>threshold)==rec['resolved'] for v in vals.values()),'Independent classification')
     comparisons.append(dict(rec,bdf_distance=vals['bdf']))
check(maxwave<=1e-5 and reused==72 and len(comparisons)==216,'Final audit gates')
for f in [R/'protocol.json',R/'summary.json',R/'status.json']:pins[str(f)]=digest(f)
out=dict(passed=True,contexts=48,trajectories=144,reused=72,new_trajectories=72,comparisons=comparisons,max_bdf_log_error=maxlog,max_bdf_waveform_error=maxwave,protocol_sha256=digest(R/'protocol.json'),evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began)
(O/'review.json').write_text(json.dumps(out,indent=2)+'\n');print('REVIEW PASS',out['seconds'],flush=True)
