"""Independent saved-data and BDF audit of matched current-context response."""
import json,hashlib,time,zipfile,sys,fcntl,io
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,trapezoid
origin=float(sys.argv[1]);assert origin in (18.,78.)
BASE=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/development-response-timing');R=BASE/f't{int(origin)}';O=Path(__file__).parent/f't{int(origin)}';O.mkdir(exist_ok=True)
read=lambda p:json.loads(Path(p).read_text())
_hash_cache={}
prepared_blobs={}
def digest(p):
 path=Path(p);st=path.stat();key=(str(path.resolve()),st.st_size,st.st_mtime_ns)
 if key in _hash_cache:return _hash_cache[key]
 h=hashlib.sha256()
 with open('/tmp/development-response-review-io.lock','a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  with path.open('rb') as f:
   if path.name=='prepared.npz':
    data=f.read();prepared_blobs[str(path)]=data;h.update(data)
   else:
    for b in iter(lambda:f.read(4194304),b''):h.update(b)
 value=h.hexdigest();_hash_cache[key]=value;return value
def check(x,msg):
 if not x:raise ValueError(msg)
def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))
p=read(R/'protocol.json');s=read(R/'status.json');check(s['state']=='completed_pending_review' and s['completed']==72,'Incomplete');began=time.monotonic();pins={};hist={};arrays={};bdfs={};reports=[]
for f,h in {**p['input_sha256'],**p['source_sha256']}.items():check(digest(f)==h,'Input/source drift '+f)
jobs=p['jobs'];check(len(jobs)==72 and all(j['origin']==origin for j in jobs),'Job count/origin')
master=read(BASE/'protocol.json');check(read(BASE/'status.json')['completed']==144,'Master incomplete')
for f,h in master['stages_sha256'].items():check(digest(f)==h,'Stage drift')
check(digest(master['late_reference'])==master['late_reference_sha256'],'Late protocol drift');late=read(master['late_reference'])

def member_hash(z,name):
 h=hashlib.sha256()
 with z.open(name) as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
native={}
for seed in [1101,1102,1103]:
 j=next(x for x in jobs if x['seed']==seed);source=Path(j['native_source']);history=read(source.parent/'gpu-history.json');first=history[-1];last=next(x for x in history if x['time']==origin);ids=first['ids'];aa=first['chemistry'][0]
 selected=dict(low=min(zip(aa,ids))[1],high=min(zip(aa,ids),key=lambda x:(-x[0],x[1]))[1]);check(first['time']==78. and last['time']==origin and ids==last['ids'],'Native ancestry')
 with zipfile.ZipFile(source) as z,zipfile.ZipFile(j['source']) as wrapper:
  check(set(wrapper.namelist())-set(z.namelist())=={'withdrawal.npy'},'Wrapper fields')
  members={name:member_hash(z,name) for name in z.namelist()}
  for name,h in members.items():check(member_hash(wrapper,name)==h,'Wrapper changed native bytes')
 with np.load(source) as z:
  meta=json.loads(str(z['metadata']));np.testing.assert_array_equal(np.stack((z['activator'],z['inhibitor'])),last['chemistry']);check(digest(source)==j['native_source_sha256'],'Native checkpoint hash')
 v=last['volumes'];u=last['chemistry'];idx={k:ids.index(i) for k,i in selected.items()};safe=.1*min(v[idx[c]]*u[0][idx[d]] for c in ['low','high'] for d in ['low','high']);selection=next(x for x in late['selection'] if x['history']==seed);dose=selection['dose'];check(selected==selection['ids'] and 0<dose<=safe,'Matched late dose/IDs')
 native[seed]=dict(metadata=meta,volumes=v,selected=selected,dose=dose,unchanged_members={k:h for k,h in members.items() if k not in ['activator.npy','inhibitor.npy','chemical_correction.npy','metadata.npy']})
 print(seed,'NATIVE SOURCE PASS',flush=True)
def worker(j):
 prepared_blobs.clear()
 localpins={}
 d=R/j['key'];r=read(d/'result.json');pre=read(d/'prefix.json');h=read(d/'history.json');check(r['passed'] and r['protocol_sha256']==digest(R/'protocol.json'),'Execution')
 check(pre['passed'] and pre['exact_restore'] and pre['steps']==8 and r['exact_restart_elapsed']==[6.,12.] and r['final_time']==j['origin']+24.,'Prefix/restart/horizon')
 for k,v in pre['errors'].items():check(v<=p['prefix_limits'][k],'CPU discrepancy')
 for f,v in r['evidence_sha256'].items():check(digest(f)==v,'Output drift '+f);localpins[f]=v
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
 donor=before.copy();de=correction.copy();donor[:,cell]=before[:,j['donor_cell']];de[:,cell]=correction[:,j['donor_cell']]
 transferred=before.copy();te=correction.copy();transferred[:,cell]=donor[:,cell];te[:,cell]=de[:,cell]
 volume=np.array(native[j['seed']]['volumes'],dtype=np.longdouble)
 transfer_amount=np.asarray(((transferred.astype(np.longdouble)-te.astype(np.longdouble))-(before.astype(np.longdouble)-correction.astype(np.longdouble)))*volume,dtype=float)
 pulse=np.asarray(((after.astype(np.longdouble)-ec.astype(np.longdouble))-(transferred.astype(np.longdouble)-te.astype(np.longdouble)))*volume,dtype=float)
 expected=np.zeros_like(pulse);expected[0,cell]=j['sign']*j['dose']
 check(j['pulse_amount']==expected[0,cell] and abs(pulse-expected).max()<=1e-10*j['dose'],'Pulse amount')
 np.testing.assert_array_equal(transfer_amount,j['transfer_amounts']);np.testing.assert_array_equal(pulse,j['delivered'])
 np.testing.assert_array_equal(np.delete(after,cell,axis=1),np.delete(before,cell,axis=1))
 np.testing.assert_array_equal(np.delete(ec,cell,axis=1),np.delete(correction,cell,axis=1))
 np.testing.assert_array_equal(after[1],transferred[1]);np.testing.assert_array_equal(ec[1],te[1])
 if j['sign']==0:np.testing.assert_array_equal(after,transferred);np.testing.assert_array_equal(ec,te)
 with zipfile.ZipFile(io.BytesIO(prepared_blobs[str(d/'prepared.npz')])) as z:
  for name,expected_hash in native[j['seed']]['unchanged_members'].items():
   check(member_hash(z,name)==expected_hash,'Changed nonchemical array '+name)
 with np.load(d/'prepared.npz') as cp:
  zm=json.loads(json.dumps(native[j['seed']]['metadata']));cm=json.loads(str(cp['metadata']))
  zm['config'].update(dt=j['dt'],steps=round((origin+24)/j['dt']),save_every=round(.15/j['dt']));zm['step_number']=round(origin/j['dt'])
  check(zm==cm,'Nonchemical metadata changed')
  check(json.loads(str(cp['withdrawal']))==dict(cell_id=j['cell_id'],origin=origin,duration=0.,final_scale=1.),'Nonneutral schedule')
  check(str(cp['numerical_backend'])=='optimized-mature-withdrawal-v1' and json.loads(str(cp['backend_provenance']))==p['backend_provenance'],'Backend provenance')
 check(j['cell_id']==native[j['seed']]['selected'][j['recipient_context']] and j['donor_cell_id']==native[j['seed']]['selected'][j['state']],'Wrong early selection')
 check(j['dose']==native[j['seed']]['dose'],'Dose rule')
 delta=np.array(h[0]['delta'])
 def fun(t,y):
  aa,bb=y.reshape(2,16);return np.array([aa*aa/bb-aa+.02*(delta@aa),2*(aa*aa-bb)+.55*(delta@bb)]).ravel()
 sol=solve_ivp(fun,(0,24),u[0].ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=t);check(sol.success and (sol.y>0).all(),'BDF failed');bf=sol.y.T.reshape(u.shape);be=float(abs(np.log(bf/f)).max());check(be<1e-5 and r['frozen_solver_log_error']<1e-5,'Frozen disagreement')
 localpins[str(d/'result.json')]=digest(d/'result.json')
 report=dict(case=j['key'],passed=True,bdf_log_error=be,conservation_error=maximum,audit=a)
 return j['key'],h,(t,u,f),bf,report,localpins

with ProcessPoolExecutor(4,mp_context=multiprocessing.get_context('fork')) as pool:
 for key,h,z,bf,report,localpins in pool.map(worker,jobs):
  hist[key]=h;arrays[key]=z;bdfs[key]=bf;reports.append(report);pins.update(localpins);print(key,'PASS',flush=True)
for seed in [1101,1102,1103]:
 for context in ['low','high']:
  for level in ['fine','refined']:
   group=[j for j in jobs if (j['seed'],j['recipient_context'],j['level'])==(seed,context,level)];check(len(group)==6,'Group size');initial=[hist[j['key']][0] for j in group];cell=group[0]['cell']
   for x in initial[1:]:
    for field in ['ids','parents','volumes','delta','polarity']:np.testing.assert_array_equal(x[field],initial[0][field])
    np.testing.assert_array_equal(np.delete(x['chemistry'],cell,axis=1),np.delete(initial[0]['chemistry'],cell,axis=1))
pairs=[]
for i in range(0,72,2):
 js=jobs[i:i+2];e=dict.fromkeys(p['homologous_limits'],0.);a,b=[hist[j['key']] for j in js]
 for x,y in zip(a,b):
  check(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10,'Pair mismatch');d,f=np.array(x['delta']),np.array(y['delta'])
  cur=dict(chemical_log_max=float(abs(np.log(np.array(x['chemistry'])/y['chemistry'])).max()),polarity_abs_max=float(abs(np.array(x['polarity'])-y['polarity']).max()),relative_volume_max=float(abs(np.array(x['volumes'])/y['volumes']-1).max()),relative_transport_max=float(np.linalg.norm(d-f)/np.linalg.norm(f)))
  for k,v in cur.items():e[k]=max(e[k],v)
 recorded=read(R/(js[1]['key']+'-timestep.json'));check(not recorded['missing'],'Unmatched')
 for k,v in e.items():check(v<=p['homologous_limits'][k] and abs(v-recorded['errors'][k])<1e-14,'Timestep metric')
 pairs.append(e)



outcomes=[];max_bdf_wave=0.;max_backend_wave=0.
for seed in [1101,1102,1103]:
 for context in ['low','high']:
  recorded=read(R/f'h{seed}-{context}-responses.json')
  for sign,label in [(-1,'minus'),(1,'plus')]:
   waves={};maximum=0.
   for state in ['low','high']:
    for level in ['fine','refined']:
     key=f'h{seed}_{context}_{state}_{label}_{level}';ck=f'h{seed}_{context}_{state}_control_{level}';j=next(j for j in jobs if j['key']==key);cell=j['cell'];Q=abs(j['pulse_amount']);t,u,f=arrays[key];ct,cu,cf=arrays[ck];h,ch=hist[key],hist[ck];v=np.array([x['volumes'][cell] for x in h]);cv=np.array([x['volumes'][cell] for x in ch]);np.testing.assert_array_equal(t,ct)
     check(all(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10 for x,y in zip(h,ch)),'Control correspondence')
     w=(u[:,:,cell]*v[:,None]-cu[:,:,cell]*cv[:,None])/Q;waves[state,level]=w;np.testing.assert_allclose(w[0],[sign,0],rtol=0,atol=1e-9)
     fw=(f[:,:,cell]-cf[:,:,cell])*v[0]/Q;bw=(bdfs[key][:,:,cell]-bdfs[ck][:,:,cell])*v[0]/Q;max_bdf_wave=max(max_bdf_wave,float(abs(bw-fw).max()))
   clock=max(float(abs(waves[b,'fine']-waves[b,'refined']).max()) for b in ['low','high']);check(clock<=p['waveform_max_error'],'Waveform clock')
   e={l:waves['high',l]-waves['low',l] for l in ['fine','refined']}
   for window in [6.,24.]:
    keep=t<=window+1e-10;tt=t[keep];threshold=max(.01,5*rms((e['fine']-e['refined'])[keep],tt));dist={l:rms(x[keep],tt) for l,x in e.items()};rec=next(x for x in recorded if x['label']==label and x['window']==window)
    check(all((v>threshold)==rec['resolved'] for v in dist.values()),'Outcome mismatch');check(abs(threshold-rec['threshold'])<1e-14 and abs(clock-rec['clock_waveform_max'])<1e-14,'Error records')
    for l,v in dist.items():check(abs(v-rec['distances'][l])<1e-14,'Distance')
    outcomes.append(dict(rec,recipient_context=context))
check(len(reports)==72 and len(pairs)==36 and len(outcomes)==24 and max_bdf_wave<=1e-5,'Incomplete/BDF')
for f in [R/'protocol.json',R/'status.json',*R.glob('h*-responses.json'),*R.glob('*-timestep.json'),*R.glob('*-backend.json')]:pins[str(f)]=digest(f)
out=dict(passed=True,protocol_sha256=digest(R/'protocol.json'),reports=reports,pairs=pairs,outcomes=outcomes,max_bdf_normalized_wave_error=max_bdf_wave,evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began,scope='Three existing polarity-branch histories; native t18/t78 states selected by t78 extrema, fixed doses matching accepted t258 reference, both recipient positions/signs/clocks. Independent saved-data/BDF audit; CPU prefix/replay records checked, full mechanics not rerun. Retrospective extreme selection, no autonomy or onset-time claim.')
(O/'review.json').write_text(json.dumps(out,indent=2)+'\n');print('REVIEW PASS',out['seconds'],flush=True)
