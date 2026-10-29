"""Independent frozen-endpoint saved-array audit with a third BDF integration."""
from pathlib import Path
import json,hashlib,time
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path('output/studies/fresh-zygote-endpoint-coexistence');HERE=Path(__file__).resolve().parent
EXPECTED='d77ae1f3a0f572bfe5e303baf674ee8394320397862fba6582499ec8b43f19c4'
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):return json.loads(Path(p).read_text())
def run():
 start=time.monotonic();assert not (HERE/'independent_review.json').exists()
 p=read(ROOT/'protocol.json');assert sha(ROOT/'protocol.json')==EXPECTED
 status=read(ROOT/'status.json');summary=read(ROOT/'summary.json')
 assert status['state']=='completed_provisional' and status['completed']==24 and status['pairs_completed']==12
 pins={**p['source_sha256'],**p['input_sha256']}
 for name,h in pins.items():assert sha(name)==h,name
 assert p['horizons']==[240.,960.] and p['noise_seeds']==[0,1] and p['independent_histories']==3
 results=[];decision_by_key={};max_bdf_error=0.
 for job in p['jobs']:
  folder=ROOT/job['job_key'];r=read(folder/'result.json');assert r['protocol_sha256']==EXPECTED and sha(folder/'paths.npz')==r['paths_sha256']
  pins[str(folder/'paths.npz')]=r['paths_sha256'];pins[str(folder/'result.json')]=sha(folder/'result.json')
  with np.load(job['source']) as z:base=z['trajectories'][0,-1];delta=z['delta'];v=z['volumes'];ids=z['ids']
  n=len(v);assert n==16 and (v>0).all();g=v[:,None]*delta
  np.testing.assert_allclose(g,g.T,rtol=0,atol=1e-12);assert np.max(abs(delta.sum(1)))<1e-10
  assert np.min(g-np.diag(np.diag(g)))>=-1e-12
  beta,da,db=job['beta'],job['da'],job['db'];assert (beta,da,db)==(2.,.02,.55)
  def rhs(t,y):
   a,b=y[:n],y[n:]
   return np.r_[a*a/b-a+da*delta@a,beta*(a*a-b)+db*delta@b]
  def jac(t,y):
   a,b=y[:n],y[n:]
   j=np.zeros((2*n,2*n));j[:n,:n]=da*delta+np.diag(2*a/b-1);j[:n,n:]=np.diag(-a*a/b**2)
   j[n:,:n]=np.diag(2*beta*a);j[n:,n:]=db*delta-beta*np.eye(n);return j
  uniform_growth=float(np.linalg.eigvals(jac(0,np.ones(2*n))).real.max())
  np.testing.assert_allclose(uniform_growth,r['spectrum']['uniform_jacobian_max_real'],rtol=0,atol=1e-10)
  starts=[base]
  for b,scale in [(base,.01),(np.ones_like(base),.001)]:
   for seed in [0,1]:
    u=b*np.exp(scale*np.random.default_rng(seed).normal(size=b.shape));u*=((b@v)/(u@v))[:,None];starts.append(u)
  reconstructed=[]
  with np.load(folder/'paths.npz') as z:
   np.testing.assert_array_equal(z['initial_states'],starts);np.testing.assert_array_equal(z['ids'],ids)
   for k,row in enumerate(r['trials']):
    path=z[f'path_{k}'];times=z[f'times_{k}'];assert times[-1] in p['horizons'] and np.allclose(np.diff(times),2.)
    np.testing.assert_array_equal(path[0],starts[k]);assert np.isfinite(path).all() and (path>0).all()
    end=path[-1];res=float(abs(rhs(0,end.ravel())).max());growth=float(np.linalg.eigvals(jac(0,end.ravel())).real.max())
    sd=float(np.log(end[0]).std());dev=float(abs(np.log(end)).max());kind='unresolved'
    if res<1e-6 and growth< -1e-8:
     if sd>.1:kind='patterned'
     elif dev<1e-4:kind='uniform'
    distance=float(np.sqrt(np.sum((np.log(end)-np.log(z['path_0'][-1]))**2*v)/(2*v.sum())))
    for name,val in [('rhs_max',res),('jacobian_max_real',growth),('log_activator_sd',sd),('uniform_log_max',dev),('pattern_return_log_rms',distance)]:
     np.testing.assert_allclose(val,row[name],rtol=1e-8,atol=1e-11)
    assert kind==row['endpoint_kind'] and row['solver_pass'] and row['solver_log_error']<1e-5
    reference=solve_ivp(rhs,(0,times[-1]),np.asarray(starts[k]).ravel(),t_eval=times,method='BDF',jac=jac,rtol=5e-13,atol=5e-15)
    assert reference.success and np.isfinite(reference.y).all() and (reference.y>0).all()
    error=float(abs(np.log(path/reference.y.T.reshape(path.shape))).max());assert error<1e-5;max_bdf_error=max(max_bdf_error,error)
    reconstructed.append(dict(label=row['label'],endpoint_kind=kind,horizon=float(times[-1]),rhs_max=res,jacobian_max_real=growth,log_activator_sd=sd,uniform_log_max=dev,pattern_return_log_rms=distance,bdf_log_error=error))
  maintenance=all(x['endpoint_kind']=='patterned' and x['pattern_return_log_rms']<1e-4 for x in reconstructed[:3])
  settled=all(x['endpoint_kind']!='unresolved' for x in reconstructed);stable=uniform_growth< -1e-8;returned=all(x['endpoint_kind']=='uniform' for x in reconstructed[3:])
  coexist=maintenance and settled and stable and returned
  initiation=uniform_growth>1e-8 and all(x['endpoint_kind']=='patterned' for x in reconstructed[3:])
  phase='unresolved' if not settled else 'coexistence' if coexist else 'initiation_and_maintenance' if initiation and maintenance else 'uniform_from_sampled_starts' if all(x['endpoint_kind']=='uniform' for x in reconstructed) else 'mixed_sampled_basins'
  dec=dict(numerical_pass=True,all_trials_settled=settled,maintenance_supported=maintenance,uniform_stable=stable,uniform_perturbations_return=returned,local_coexistence_supported=coexist,initiation_supported=initiation,phase=phase)
  decision_by_key[job['job_key']]=dec
  results.append(dict(case=job['job_key'],history=job['seed'],branch=job['branch'],level=job['level'],decision=dec,uniform_growth=uniform_growth,trials=reconstructed))
  print(job['job_key'],phase,flush=True)
 for pair in p['time_pairs']:
  saved=read(ROOT/f"pair-h{pair['seed']}-{pair['branch']}.json")
  decisions=[decision_by_key[k] for k in pair['cases']]
  assert decisions[0]==decisions[1] and saved['decisions']==decisions and saved['passed']
  assert saved==next(x for x in summary['pairs'] if x['cases']==pair['cases'])
 for name,h in pins.items():assert sha(name)==h,name
 out=dict(review_completed=True,scoped_numerical_acceptance=True,protocol_sha256=EXPECTED,independent_histories=3,new_scientific_histories=0,endpoint_contexts=24,trials=120,max_independent_bdf_log_error=max_bdf_error,results=results,seconds=time.monotonic()-start,input_hashes=pins,scope='Frozen actual endpoints, five starts each; independent saved-array metrics and 120 BDF reference trajectories. Unsettled cases remain unresolved; no new moving simulation or identity acceptance.')
 (HERE/'independent_review.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS',max_bdf_error,flush=True)
if __name__=='__main__':run()
