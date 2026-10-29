import json,hashlib,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,trapezoid
R=Path('/mnt/data2/Documents/Python/embryogenesis-simulation/output/studies/equal-amount-state-response')
read=lambda p:json.loads(Path(p).read_text())
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def check(v,msg):
 if not v:raise ValueError(msg)
def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))
p=read(R/'protocol.json');summary=read(R/'summary.json');check(read(R/'status.json')['state']=='completed_pending_review','Not done');start=time.monotonic();data={};reports=[];pins={}
for f,h in {**p['source_sha256'],**p['input_sha256']}.items():check(digest(f)==h,'Source drift '+f)
for result in summary['results']:
 c=result['context'];folder=R/c['key'];check(digest(folder/'paths.npz')==result['paths_sha256'],'Array drift');pins[str(folder/'paths.npz')]=digest(folder/'paths.npz');source=read(c['source'])[0]
 np.testing.assert_array_equal(source['chemistry'],c['initial']);np.testing.assert_array_equal(source['delta'],c['delta']);np.testing.assert_array_equal(source['volumes'],c['volumes']);check(source['ids'][c['cell']]==c['cell_id'],'Target')
 with np.load(folder/'paths.npz') as z:payload={k:z[k].copy() for k in z.files}
 u=np.array(c['initial']);v=np.array(c['volumes']);d=np.array(c['delta']);t=payload['times'];np.testing.assert_array_equal(t,np.arange(161)*.15);cell=c['cell'];check(abs(v@d).max()<1e-10 and abs(d.sum(1)).max()<1e-10,'Conservation')
 for trial in result['trials']:
  key=trial['key'];initial=u.copy();Q=trial['reference_fraction']*c['reference_amount'];initial[0,cell]+=Q/v[cell];check((initial>0).all(),'Positivity');delivered=(initial[0,cell]-u[0,cell])*v[cell];check(abs(delivered-Q)<=max(1e-30,1e-10*abs(Q)),'Dose match');check(abs(delivered-trial['delivered'])<1e-20,'Dose record')
  for m in ['dop','radau']:np.testing.assert_array_equal(payload[key+'_'+m][0],initial)
  def fun(t,y):
   a,b=y.reshape(2,16);return np.array([a*a/b-a+.02*(d@a),2*(a*a-b)+.55*(d@b)]).ravel()
  sol=solve_ivp(fun,(0,24),initial.ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=t);check(sol.success and np.isfinite(sol.y).all() and (sol.y>0).all(),'BDF failure');bf=sol.y.T.reshape(161,2,16);payload[key+'_bdf']=bf;error=float(abs(np.log(bf/payload[key+'_dop'])).max());check(error<=1e-5,'BDF disagreement');reports.append(dict(case=c['key'],pulse=key,bdf_log_error=error,amount=Q))
 data[c['key']]=payload
comparisons=[];maxwave=0.
for seed in [1101,1102,1103]:
 cs=[next(c for c in p['contexts'] if c['history']==seed and c['branch']==b) for b in ['low','high']];reference=min(c['initial'][0][c['cell']]*c['volumes'][c['cell']] for c in cs)
 check(all(c['reference_amount']==reference for c in cs),'Reference amount')
 for f in p['fractions']:
  waves={}
  for c in cs:
   z=data[c['key']];cell=c['cell'];Q=f*reference
   for m in ['dop','radau','bdf']:waves[c['branch'],m]=c['volumes'][cell]*(z[f'p{int(round(f*100))}_{m}'][:,:,cell]-z['control_'+m][:,:,cell])/abs(Q)
   error=float(abs(waves[c['branch'],'dop']-waves[c['branch'],'bdf']).max());maxwave=max(maxwave,error);check(error<=1e-5,'BDF normalized response')
  for window in p['windows']:
   keep=t<=window+1e-10;ts=t[keep];dist={m:rms((waves['low',m]-waves['high',m])[keep],ts) for m in ['dop','radau','bdf']};unc=sum(rms((waves[b,'dop']-waves[b,'radau'])[keep],ts) for b in ['low','high']);threshold=max(.01,5*unc);rec=next(x for x in summary['comparisons'] if (x['history'],x['reference_fraction'],x['window'])==(seed,f,window));check(abs(threshold-rec['threshold'])<1e-14,'Threshold')
   for m in ['dop','radau']:check(abs(dist[m]-rec['distances'][m])<1e-14,'Distance')
   check(all((distance>threshold)==rec['resolved_difference'] for distance in dist.values()),'Classification');comparisons.append(dict(history=seed,fraction=f,window=window,distances=dist,resolved_difference=rec['resolved_difference']))
for file in [R/'protocol.json',R/'summary.json',R/'status.json',*R.glob('*/result.json')]:pins[str(file)]=digest(file)
out=dict(passed=True,reports=reports,comparisons=comparisons,max_bdf_waveform_error=maxwave,protocol_sha256=digest(R/'protocol.json'),evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-start,scope='Frozen equal-amount response in three existing histories; no moving, common-context, autonomous identity or lineage claim.')
(R/'review.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'passed':True,'seconds':out['seconds'],'max_bdf_waveform_error':maxwave,'max_bdf_log_error':max(x['bdf_log_error'] for x in reports)}))
