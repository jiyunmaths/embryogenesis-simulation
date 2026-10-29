"""Independent saved-data and BDF audit of matched current-context response."""
import json,hashlib,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,trapezoid
R=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/reciprocal-current-context-response');O=Path(__file__).parent
read=lambda p:json.loads(Path(p).read_text())
_hash_cache={}
def digest(p):
 path=Path(p);st=path.stat();key=(str(path.resolve()),st.st_size,st.st_mtime_ns)
 if key in _hash_cache:return _hash_cache[key]
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 value=h.hexdigest();_hash_cache[key]=value;return value
def check(x,msg):
 if not x:raise ValueError(msg)
def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))
p=read(R/'protocol.json');s=read(R/'status.json');check(s['state']=='completed_pending_review' and s['completed']==24,'Incomplete');began=time.monotonic();pins={};hist={};arrays={};bdfs={};reports=[]
for f,h in {**p['input_sha256'],**p['source_sha256']}.items():check(digest(f)==h,'Input/source drift '+f)
jobs=p['jobs'];check(len(jobs)==24,'Job count')
for j in jobs:
 d=R/j['key'];r=read(d/'result.json');pre=read(d/'prefix.json');h=read(d/'history.json');hist[j['key']]=h;check(r['passed'] and r['protocol_sha256']==digest(R/'protocol.json'),'Execution')
 check(pre['passed'] and pre['exact_restore'] and pre['steps']==8 and r['exact_restart_elapsed']==[6.,12.] and r['final_time']==j['origin']+24.,'Prefix/restart/horizon')
 for k,v in pre['errors'].items():check(v<=p['prefix_limits'][k],'CPU discrepancy')
 for f,v in r['evidence_sha256'].items():check(digest(f)==v,'Output drift '+f);pins[f]=v
 a=r['audit'];check(a['max_volume_error']<.05 and a['min_radius']>=4 and a['max_clipping']==0 and a['dilution_amount_error']<=2e-14,'Physical gate')
 with np.load(d/'chemistry.npz') as z:t=z['times'].copy();u=z['moving'].copy();f=z['frozen'].copy()
 check(len(h)==161 and u.shape==f.shape==(161,2,16),'Shape');np.testing.assert_allclose(t,np.arange(161)*.15,rtol=0,atol=1e-10)
 maximum=0.
 for k,x in enumerate(h):
  check(x['ids']==h[0]['ids'] and x['parents']==h[0]['parents'] and abs(x['time']-j['origin']-t[k])<1e-10,'Correspondence');np.testing.assert_array_equal(u[k],x['chemistry']);check(np.isfinite(u[k]).all() and (u[k]>0).all(),'Positive chemistry')
  v=np.array(x['volumes']);delta=np.array(x['delta']);g=v[:,None]*delta;res=max(abs(v@delta).max(),abs(delta.sum(1)).max(),abs(g-g.T).max());maximum=max(maximum,float(res));check(res<1e-10,'Conservation')
  check(x['boundary_occupancy']<.01 and all(n==1 for n in x['nondividing_components']) and not x['dividing_ids'],'Geometry')
 cell=h[0]['ids'].index(j['cell_id'])
 with np.load(j['source']) as z:before=np.stack((z['activator'],z['inhibitor']));correction=z['chemical_correction'].copy()
 np.testing.assert_allclose(u[0],np.array(j['initial']),rtol=0,atol=0)
 with np.load(d/'prepared.npz') as z:
  after=np.stack((z['activator'],z['inhibitor']));ec=z['chemical_correction']
 np.testing.assert_array_equal(after,u[0]);np.testing.assert_array_equal(ec,j['initial_correction'])
 actual=np.asarray(((after.astype(np.longdouble)-ec.astype(np.longdouble))-(before.astype(np.longdouble)-correction.astype(np.longdouble)))*np.array(h[0]['volumes'],dtype=np.longdouble),dtype=float)
 check(digest(j['source'])==j['source_sha256'],'Source checkpoint changed')
 np.testing.assert_array_equal(j,r['job'])
 check(digest(j['donor'])==j['donor_sha256'],'Donor drift')
 with np.load(j['donor']) as z:donor=np.stack((z['activator'],z['inhibitor']));de=z['chemical_correction'].copy()
 transferred=before.copy();te=correction.copy();transferred[:,cell]=donor[:,cell];te[:,cell]=de[:,cell]
 volume=np.array(h[0]['volumes'],dtype=np.longdouble)
 transfer_amount=np.asarray(((transferred.astype(np.longdouble)-te.astype(np.longdouble))-(before.astype(np.longdouble)-correction.astype(np.longdouble)))*volume,dtype=float)
 pulse=np.asarray(((after.astype(np.longdouble)-ec.astype(np.longdouble))-(transferred.astype(np.longdouble)-te.astype(np.longdouble)))*volume,dtype=float)
 expected=np.zeros_like(pulse);expected[0,cell]=j['sign']*j['dose']
 check(j['pulse_amount']==expected[0,cell] and abs(pulse-expected).max()<=1e-10*j['dose'],'Pulse amount')
 np.testing.assert_array_equal(transfer_amount,j['transfer_amounts']);np.testing.assert_array_equal(pulse,j['delivered'])
 np.testing.assert_array_equal(np.delete(after,cell,axis=1),np.delete(before,cell,axis=1))
 np.testing.assert_array_equal(np.delete(ec,cell,axis=1),np.delete(correction,cell,axis=1))
 np.testing.assert_array_equal(after[1],transferred[1]);np.testing.assert_array_equal(ec[1],te[1])
 if j['sign']==0:np.testing.assert_array_equal(after,transferred);np.testing.assert_array_equal(ec,te)
 with np.load(j['source']) as z,np.load(d/'prepared.npz') as cp:
  for field in z.files:
   if field not in ['activator','inhibitor','chemical_correction','metadata']:np.testing.assert_array_equal(z[field],cp[field])
  zm=json.loads(str(z['metadata']));cm=json.loads(str(cp['metadata']));zm['config']['steps']=cm['config']['steps'];check(zm==cm,'Nonchemical metadata changed')
  check(str(cp['numerical_backend'])=='optimized-mature-withdrawal-v1' and json.loads(str(cp['backend_provenance']))==p['backend_provenance'],'Backend provenance')
 delta=np.array(h[0]['delta'])
 def fun(t,y):
  aa,bb=y.reshape(2,16);return np.array([aa*aa/bb-aa+.02*(delta@aa),2*(aa*aa-bb)+.55*(delta@bb)]).ravel()
 sol=solve_ivp(fun,(0,24),u[0].ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=t);check(sol.success and (sol.y>0).all(),'BDF failed');bf=sol.y.T.reshape(u.shape);be=float(abs(np.log(bf/f)).max());check(be<1e-5 and r['frozen_solver_log_error']<1e-5,'Frozen disagreement')
 arrays[j['key']]=(t,u,f);bdfs[j['key']]=bf
 reports.append(dict(case=j['key'],passed=True,bdf_log_error=be,conservation_error=maximum,audit=a,target_activator_amount_change=float(actual[0,cell])))
 for file in [d/'result.json']:pins[str(file)]=digest(file)
 print(j['key'],'PASS',flush=True)

for seed in [1101,1103]:
 for level in ['fine','refined']:
  group=[j for j in jobs if (j['seed'],j['level'])==(seed,level)]
  check(len(group)==6 and len({j['source'] for j in group})==1,'Common source')
  check(f'h{seed}_low_high_wait_{level}' in group[0]['source'],'Wrong recipient')
  check(len({j['dose'] for j in group})==1,'Dose matching')
  initial=[hist[j['key']][0] for j in group];cell=group[0]['cell']
  for x in initial[1:]:
   for field in ['ids','parents','volumes','delta','polarity']:np.testing.assert_array_equal(x[field],initial[0][field])
   np.testing.assert_array_equal(np.delete(x['chemistry'],cell,axis=1),np.delete(initial[0]['chemistry'],cell,axis=1))

pairs=[]
for i in range(0,24,2):
 js=jobs[i:i+2];e=dict.fromkeys(p['homologous_limits'],0.);a,b=[hist[j['key']] for j in js]
 for x,y in zip(a,b):
  check(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10,'Pair mismatch');d,f=np.array(x['delta']),np.array(y['delta'])
  cur=dict(chemical_log_max=float(abs(np.log(np.array(x['chemistry'])/y['chemistry'])).max()),polarity_abs_max=float(abs(np.array(x['polarity'])-y['polarity']).max()),relative_volume_max=float(abs(np.array(x['volumes'])/y['volumes']-1).max()),relative_transport_max=float(np.linalg.norm(d-f)/np.linalg.norm(f)))
  for k,v in cur.items():e[k]=max(e[k],v)
 recorded=read(R/(js[1]['key']+'-timestep.json'));check(not recorded['missing'],'Unmatched')
 for k,v in e.items():check(v<=p['homologous_limits'][k] and abs(v-recorded['errors'][k])<1e-14,'Timestep metric')
 pairs.append(e)



outcomes=[];max_bdf_wave=0.;max_backend_wave=0.
for seed in [1101,1103]:
 recorded=read(R/f'h{seed}-responses.json')
 for sign,label in [(-1,'minus'),(1,'plus')]:
  waves={};maximum=0.
  for state in ['low','high']:
   for level in ['fine','refined']:
    key=f'h{seed}_high_{state}_{label}_{level}';ck=f'h{seed}_high_{state}_control_{level}';j=next(j for j in jobs if j['key']==key);cell=j['cell'];Q=abs(j['pulse_amount']);t,u,f=arrays[key];ct,cu,cf=arrays[ck];h,ch=hist[key],hist[ck];v=np.array([x['volumes'][cell] for x in h]);cv=np.array([x['volumes'][cell] for x in ch]);np.testing.assert_array_equal(t,ct)
    check(all(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10 for x,y in zip(h,ch)),'Control correspondence')
    w=(u[:,:,cell]*v[:,None]-cu[:,:,cell]*cv[:,None])/Q;waves[state,level]=w;np.testing.assert_allclose(w[0],[sign,0],rtol=0,atol=1e-9)
    fw=(f[:,:,cell]-cf[:,:,cell])*v[0]/Q;bw=(bdfs[key][:,:,cell]-bdfs[ck][:,:,cell])*v[0]/Q;max_bdf_wave=max(max_bdf_wave,float(abs(bw-fw).max()))
  clock=max(float(abs(waves[b,'fine']-waves[b,'refined']).max()) for b in ['low','high']);check(clock<=p['waveform_max_error'],'Waveform clock')
  e={l:waves['high',l]-waves['low',l] for l in ['fine','refined']}
  for window in [6.,24.]:
   keep=t<=window+1e-10;tt=t[keep];threshold=max(.01,5*rms((e['fine']-e['refined'])[keep],tt));dist={l:rms(x[keep],tt) for l,x in e.items()};rec=next(x for x in recorded if x['label']==label and x['window']==window)
   check(all((v>threshold)==rec['resolved'] for v in dist.values()),'Outcome mismatch');check(abs(threshold-rec['threshold'])<1e-14 and abs(clock-rec['clock_waveform_max'])<1e-14,'Error records')
   for l,v in dist.items():check(abs(v-rec['distances'][l])<1e-14,'Distance')
   outcomes.append(rec)
check(len(reports)==24 and len(pairs)==12 and len(outcomes)==8 and max_bdf_wave<=1e-5,'Incomplete/BDF')
for f in [R/'protocol.json',R/'status.json',*R.glob('h*-responses.json'),*R.glob('*-timestep.json'),*R.glob('*-backend.json')]:pins[str(f)]=digest(f)
out=dict(passed=True,protocol_sha256=digest(R/'protocol.json'),reports=reports,pairs=pairs,outcomes=outcomes,max_bdf_normalized_wave_error=max_bdf_wave,evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began,scope='Two histories 1101/1103, same current high-state recipient context, both states/clocks/signs, t354-378. Independent saved-data/BDF audit; recorded CPU prefixes/replays verified, mechanics not independently rerun. Immediate response, not autonomous identity.')
(O/'review.json').write_text(json.dumps(out,indent=2)+'\n');print('REVIEW PASS',out['seconds'],flush=True)
