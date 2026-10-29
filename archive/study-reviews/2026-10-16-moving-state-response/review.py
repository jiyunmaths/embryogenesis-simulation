"""Independent saved-data and BDF audit of moving state response."""
import json,hashlib,time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp,trapezoid
R=Path('output/studies/moving-state-response');O=Path(__file__).parent
read=lambda p:json.loads(Path(p).read_text())
def digest(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4194304),b''):h.update(b)
 return h.hexdigest()
def check(x,msg):
 if not x:raise ValueError(msg)
def rms(w,t):return float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))
p=read(R/'protocol.json');s=read(R/'status.json');check(s['state']=='completed_pending_review' and s['completed']==36,'Incomplete');began=time.monotonic();pins={};hist={};arrays={};bdfs={};reports=[]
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
 expected=before.copy();expected[0,cell]*=j['factor'];np.testing.assert_allclose(u[0],expected,rtol=2e-15,atol=0)
 dose=read(d/'dose.json');check(dose['source_sha256']==digest(j['source']),'Dose source')
 nominal=(expected-before)*np.array(h[0]['volumes']);np.testing.assert_allclose(dose['species_amount_change'],nominal,rtol=1e-12,atol=1e-14)
 delta=np.array(h[0]['delta'])
 def fun(t,y):
  aa,bb=y.reshape(2,16);return np.array([aa*aa/bb-aa+.02*(delta@aa),2*(aa*aa-bb)+.55*(delta@bb)]).ravel()
 sol=solve_ivp(fun,(0,24),u[0].ravel(),method='BDF',rtol=1e-12,atol=1e-14,t_eval=t);check(sol.success and (sol.y>0).all(),'BDF failed');bf=sol.y.T.reshape(u.shape);be=float(abs(np.log(bf/f)).max());check(be<1e-5 and r['frozen_solver_log_error']<1e-5,'Frozen disagreement')
 arrays[j['key']]=(t,u,f);bdfs[j['key']]=bf
 reports.append(dict(case=j['key'],passed=True,bdf_log_error=be,conservation_error=maximum,audit=a,target_activator_amount_change=float(np.array(dose['species_amount_change'])[0,cell])))
 for file in [d/'result.json',d/'dose.json']:pins[str(file)]=digest(file)
 print(j['key'],'PASS',flush=True)
pairs=[]
for i in range(0,36,2):
 js=p['jobs'][i:i+2];e=dict.fromkeys(p['homologous_limits'],0.);a,b=[hist[j['key']] for j in js]
 for x,y in zip(a,b):
  check(x['ids']==y['ids'] and x['parents']==y['parents'] and abs(x['time']-y['time'])<1e-10,'Pair mismatch');d,f=np.array(x['delta']),np.array(y['delta'])
  cur=dict(chemical_log_max=float(abs(np.log(np.array(x['chemistry'])/y['chemistry'])).max()),polarity_abs_max=float(abs(np.array(x['polarity'])-y['polarity']).max()),relative_volume_max=float(abs(np.array(x['volumes'])/y['volumes']-1).max()),relative_transport_max=float(np.linalg.norm(d-f)/np.linalg.norm(f)))
  for k,v in cur.items():e[k]=max(e[k],v)
 recorded=read(R/(js[1]['key']+'-timestep.json'));check(not recorded['missing'],'Unmatched')
 for k,v in e.items():check(v<=p['homologous_limits'][k] and abs(v-recorded['errors'][k])<1e-14,'Timestep metric')
 pairs.append(e)
outcomes=[];recorded=read(R/'responses.json');max_bdf_wave=0.
for seed in [1101,1102,1103]:
 cellid=next(j['cell_id'] for j in p['jobs'] if j['seed']==seed);cell=hist[f'h{seed}_low_p100_fine'][0]['ids'].index(cellid)
 for factor in [.9,1.1]:
  for arm,idx in [('moving',1),('frozen',2)]:
   waves={};other={}
   for branch in ['low','high']:
    for level in ['fine','refined']:
     ck=f'h{seed}_{branch}_p100_{level}';pk=f'h{seed}_{branch}_p{int(round(factor*100))}_{level}';t=arrays[ck][0];u=arrays[pk][idx];control=arrays[ck][idx];full=np.log(u/control)/abs(np.log(factor));waves[branch,level]=full[:,:,cell];other[branch,level]=np.sqrt(np.mean(np.delete(full,cell,axis=2)**2,axis=(1,2)))
     if arm=='frozen':
      bw=np.log(bdfs[pk][:,:,cell]/bdfs[ck][:,:,cell])/abs(np.log(factor));max_bdf_wave=max(max_bdf_wave,float(abs(bw-waves[branch,level]).max()))
   wm=max(float(abs(waves[b,'fine']-waves[b,'refined']).max()) for b in ['low','high']);check(wm<=.01,'Waveform error')
   for window in [6.,24.]:
    keep=t<=window+1e-10;ts=t[keep];unc=sum(rms((waves[b,'fine']-waves[b,'refined'])[keep],ts) for b in ['low','high']);threshold=max(.01,5*unc);dist={l:rms((waves['low',l]-waves['high',l])[keep],ts) for l in ['fine','refined']};check((dist['fine']>threshold)==(dist['refined']>threshold),'Resolution change')
    rec=next(x for x in recorded if (x['history'],x['factor'],x['arm'],x['window'])==(seed,factor,arm,window))
    check(rec['resolved_difference']==(dist['refined']>threshold) and abs(rec['threshold']-threshold)<1e-14 and abs(rec['waveform_timestep_max']-wm)<1e-14,'Recorded classification')
    for l,distance in dist.items():check(abs(distance-rec['distances'][l])<1e-14,'Distance mismatch')
    for b in ['low','high']:
     np.testing.assert_allclose(rec['peak_absolute_gain'][b],abs(waves[b,'refined'][keep]).max(0),rtol=0,atol=1e-14)
     np.testing.assert_allclose(rec['target_endpoint_waveform'][b],waves[b,'refined'][keep][-1],rtol=0,atol=1e-14)
     check(abs(rec['other_cells_peak_normalized_log_rms'][b]-other[b,'refined'][keep].max())<1e-14,'Neighbor response')
    outcomes.append(rec)
check(len(outcomes)==24 and max_bdf_wave<1e-5,'Incomplete outcomes/BDF waveform')
for file in [R/'protocol.json',R/'status.json',R/'responses.json',*R.glob('*-timestep.json')]:pins[str(file)]=digest(file)
report=dict(passed=True,protocol_sha256=digest(R/'protocol.json'),reports=reports,pairs=pairs,outcomes=outcomes,max_bdf_normalized_wave_error=max_bdf_wave,evidence_sha256=pins,review_source_sha256=digest(__file__),seconds=time.monotonic()-began,limitation='Saved-data audit; original CPU-prefix/GPU restart and every-step checks verified as records, not rerun. Three existing mature histories, intact coupling, unequal absolute doses and potentially differing geometry. No autonomous or lineage identity claim.')
(O/'review.json').write_text(json.dumps(report,indent=2)+'\n');print('REVIEW PASS',report['seconds'],flush=True)
