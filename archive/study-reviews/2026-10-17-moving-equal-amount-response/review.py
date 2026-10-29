"""Independent saved-data and BDF audit of moving equal-amount response."""
import json,hashlib,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,trapezoid
R=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/moving-equal-amount-response');O=Path(__file__).parent
read=lambda p:json.loads(Path(p).read_text())
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def check(x,msg):
 if not x:raise ValueError(msg)
def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))
p=read(R/'protocol.json');s=read(R/'status.json');check(s['state']=='completed_pending_review' and s['completed']==24,'Incomplete');began=time.monotonic();pins={};hist={};arrays={};bdfs={};reports=[]
for f,h in {**p['input_sha256'],**p['source_sha256']}.items():check(digest(f)==h,'Input/source drift '+f)
for j in p['jobs']:
 d=R/j['key'];r=read(d/'result.json');pre=read(d/'prefix.json');h=read(d/'history.json');hist[j['key']]=h;check(r['passed'] and r['protocol_sha256']==digest(R/'protocol.json'),'Execution')
 check(pre['passed'] and pre['exact_restore'] and pre['steps']==8 and r['exact_restart_elapsed']==[6.,12.] and r['final_time']==354.,'Prefix/restart/horizon')
 for k,v in pre['errors'].items():check(v<=p['prefix_limits'][k],'CPU discrepancy')
 for f,v in r['evidence_sha256'].items():check(digest(f)==v,'Output drift '+f);pins[f]=v
 a=r['audit'];check(a['max_volume_error']<.05 and a['min_radius']>=4 and a['max_clipping']==0 and a['dilution_amount_error']<=2e-14,'Physical gate')
 with np.load(d/'chemistry.npz') as z:t=z['times'].copy();u=z['moving'].copy();f=z['frozen'].copy()
 check(len(h)==161 and u.shape==f.shape==(161,2,16),'Shape');np.testing.assert_allclose(t,np.arange(161)*.15,rtol=0,atol=1e-10)
 maximum=0.
 for k,x in enumerate(h):
  check(x['ids']==h[0]['ids'] and x['parents']==h[0]['parents'] and abs(x['time']-330-t[k])<1e-10,'Correspondence');np.testing.assert_array_equal(u[k],x['chemistry']);check(np.isfinite(u[k]).all() and (u[k]>0).all(),'Positive chemistry')
  v=np.array(x['volumes']);delta=np.array(x['delta']);g=v[:,None]*delta;res=max(abs(v@delta).max(),abs(delta.sum(1)).max(),abs(g-g.T).max());maximum=max(maximum,float(res));check(res<1e-10,'Conservation')
  check(x['boundary_occupancy']<.01 and all(n==1 for n in x['nondividing_components']) and not x['dividing_ids'],'Geometry')
 cell=h[0]['ids'].index(j['cell_id'])
 with np.load(j['source']) as z:before=np.stack((z['activator'],z['inhibitor']));correction=z['chemical_correction'].copy()
 np.testing.assert_allclose(u[0],np.array(j['initial']),rtol=0,atol=0)
 with np.load(d/'prepared.npz') as z:
  after=np.stack((z['activator'],z['inhibitor']));ec=z['chemical_correction']
 np.testing.assert_array_equal(after,u[0]);np.testing.assert_array_equal(ec,j['initial_correction'])
 actual=np.asarray(((after.astype(np.longdouble)-ec.astype(np.longdouble))-(before.astype(np.longdouble)-correction.astype(np.longdouble)))*np.array(h[0]['volumes'],dtype=np.longdouble),dtype=float)
 expected=np.zeros_like(actual);expected[0,cell]=j['amount'];check(abs(actual-expected).max()<=1e-10*abs(j['amount']),'Amount mismatch')
 dose=read(d/'dose.json');check(dose['source_sha256']==digest(j['source']) and dose['amount']==j['amount'],'Dose source')
 np.testing.assert_array_equal(actual,dose['delivered'])
 delta=np.array(h[0]['delta'])
 def fun(t,y):
  aa,bb=y.reshape(2,16);return np.array([aa*aa/bb-aa+.02*(delta@aa),2*(aa*aa-bb)+.55*(delta@bb)]).ravel()
 sol=solve_ivp(fun,(0,24),u[0].ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=t);check(sol.success and (sol.y>0).all(),'BDF failed');bf=sol.y.T.reshape(u.shape);be=float(abs(np.log(bf/f)).max());check(be<1e-5 and r['frozen_solver_log_error']<1e-5,'Frozen disagreement')
 arrays[j['key']]=(t,u,f);bdfs[j['key']]=bf
 reports.append(dict(case=j['key'],passed=True,bdf_log_error=be,conservation_error=maximum,audit=a,target_activator_amount_change=float(np.array(dose['delivered'])[0,cell])))
 for file in [d/'result.json',d/'dose.json']:pins[str(file)]=digest(file)
 print(j['key'],'PASS',flush=True)
pairs=[]
for i in range(0,24,2):
 js=p['jobs'][i:i+2];e=dict.fromkeys(p['homologous_limits'],0.);a,b=[hist[j['key']] for j in js]
 for x,y in zip(a,b):
  check(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10,'Pair mismatch');d,f=np.array(x['delta']),np.array(y['delta'])
  cur=dict(chemical_log_max=float(abs(np.log(np.array(x['chemistry'])/y['chemistry'])).max()),polarity_abs_max=float(abs(np.array(x['polarity'])-y['polarity']).max()),relative_volume_max=float(abs(np.array(x['volumes'])/y['volumes']-1).max()),relative_transport_max=float(np.linalg.norm(d-f)/np.linalg.norm(f)))
  for k,v in cur.items():e[k]=max(e[k],v)
 recorded=read(R/(js[1]['key']+'-timestep.json'));check(not recorded['missing'],'Unmatched')
 for k,v in e.items():check(v<=p['homologous_limits'][k] and abs(v-recorded['errors'][k])<1e-14,'Timestep metric')
 pairs.append(e)

# Reconstruct controls, independently integrate frozen controls, and rebuild amount waveforms.
controls={};cbdf={};controlhist={}
for j in p['jobs']:
 key=j['control']
 if key in controls:continue
 folder=Path(key);h=read(folder/'history.json');controlhist[key]=h
 with np.load(folder/'chemistry.npz') as z:controls[key]=(z['times'].copy(),z['moving'].copy(),z['frozen'].copy())
 t,u,f=controls[key];delta=np.array(h[0]['delta'])
 def fun(t,y):
  aa,bb=y.reshape(2,16);return np.array([aa*aa/bb-aa+.02*(delta@aa),2*(aa*aa-bb)+.55*(delta@bb)]).ravel()
 sol=solve_ivp(fun,(0,24),u[0].ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=t);check(sol.success and (sol.y>0).all(),'Control BDF');cbdf[key]=sol.y.T.reshape(u.shape)
 check(abs(np.log(cbdf[key]/f)).max()<1e-5,'Control frozen mismatch')
outcomes=[];recorded=read(R/'responses.json');max_bdf_wave=0.;moving_frozen=[]
for seed in [1101,1102,1103]:
 for sign in [-1,1]:
  waves={};neighbors={};logs={}
  js=[j for j in p['jobs'] if j['seed']==seed and j['sign']==sign]
  check(len(set(j['amount'] for j in js))==1,'Unequal doses')
  for j in js:
   key=j['key'];ck=j['control'];t,u,f=arrays[key];ct,cu,cf=controls[ck];h=hist[key];ch=controlhist[ck];cell=j['cell'];Q=j['amount'];v=np.array([x['volumes'] for x in h]);cv=np.array([x['volumes'] for x in ch]);b=j['start_branch'];l=j['level']
   np.testing.assert_array_equal(t,ct)
   check(all(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10 for x,y in zip(h,ch)),'Control correspondence')
   full=(u*v[:,None,:]-cu*cv[:,None,:])/abs(Q);waves['moving',b,l]=full[:,:,cell];waves['frozen',b,l]=(f[:,:,cell]-cf[:,:,cell])*v[0,cell]/abs(Q)
   neighbors[b,l]=np.sqrt(np.mean(np.delete(full,cell,axis=2)**2,axis=(1,2)));logs[b,l]=np.log(u[:,:,cell]/cu[:,:,cell])
   np.testing.assert_allclose(waves['moving',b,l][0],[sign,0],rtol=0,atol=1e-9)
   bw=(bdfs[key][:,:,cell]-cbdf[ck][:,:,cell])*v[0,cell]/abs(Q);max_bdf_wave=max(max_bdf_wave,float(abs(bw-waves['frozen',b,l]).max()))
  for b in ['low','high']:moving_frozen.append(dict(history=seed,sign=sign,branch=b,max_waveform_difference=float(abs(waves['moving',b,'refined']-waves['frozen',b,'refined']).max())))
  for arm in ['moving','frozen']:
   wm=max(float(abs(waves[arm,b,'fine']-waves[arm,b,'refined']).max()) for b in ['low','high']);check(wm<=.01,'Waveform gate')
   for window in [6.,24.]:
    keep=t<=window+1e-10;ts=t[keep];unc=sum(rms((waves[arm,b,'fine']-waves[arm,b,'refined'])[keep],ts) for b in ['low','high']);threshold=max(.01,5*unc);dist={l:rms((waves[arm,'low',l]-waves[arm,'high',l])[keep],ts) for l in ['fine','refined']}
    rec=next(x for x in recorded if (x['history'],x['sign'],x['arm'],x['window'])==(seed,sign,arm,window));check(all((v>threshold)==rec['resolved_difference'] for v in dist.values()),'Classification')
    check(abs(rec['threshold']-threshold)<1e-14 and abs(rec['waveform_timestep_max']-wm)<1e-14,'Uncertainty')
    for l,v in dist.items():check(abs(v-rec['distances'][l])<1e-14,'Distance')
    for b in ['low','high']:
     w=waves[arm,b,'refined'][keep]
     for field,value in [('peak_absolute_gain',abs(w).max(0)),('absolute_area',trapezoid(abs(w),ts,axis=0)),('endpoint',w[-1]),('moving_raw_log_peak',abs(logs[b,'refined'][keep]).max(0))]:np.testing.assert_allclose(rec[field][b],value,rtol=0,atol=1e-14)
     check(abs(rec['moving_neighbor_peak'][b]-neighbors[b,'refined'][keep].max())<1e-14,'Neighbor response')
    outcomes.append(rec)
check(len(outcomes)==24 and max_bdf_wave<1e-5,'Incomplete/BDF waveform')
for file in [R/'protocol.json',R/'status.json',R/'responses.json',*R.glob('*-timestep.json')]:pins[str(file)]=digest(file)
report=dict(passed=True,protocol_sha256=digest(R/'protocol.json'),reports=reports,pairs=pairs,outcomes=outcomes,moving_frozen=moving_frozen,max_bdf_normalized_wave_error=max_bdf_wave,evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began,limitation='Saved-data audit with independent frozen BDF integrations; CPU-prefix, exact GPU restart and every-step checks verified as records, not rerun. Three existing mature histories; state and context remain confounded. No autonomous identity or lineage claim.')
(O/'review.json').write_text(json.dumps(report,indent=2)+'\n');print('REVIEW PASS',report['seconds'],flush=True)
