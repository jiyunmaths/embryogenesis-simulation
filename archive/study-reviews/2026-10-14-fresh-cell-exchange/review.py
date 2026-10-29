"""Independent equations and metrics; third solver for control and both swaps."""
from pathlib import Path
import json,hashlib,time
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path('archive/study-runs/2026-10-14-fresh-cell-exchange');HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
t=time.monotonic();p=json.loads((ROOT/'protocol.json').read_text());summary=json.loads((ROOT/'summary.json').read_text())
assert json.loads((ROOT/'status.json').read_text())['state']=='completed_pending_review'
assert len(summary['results'])==24
errors=[];counts={};inputs={**p['input_sha256'],**p['source_sha256']}
for f,h in inputs.items():assert sha(f)==h
for r in summary['results']:
 j=r['job'];f=ROOT/j['job_key']/'paths.npz';assert sha(f)==r['paths_sha256'];assert r['controls_pass']
 with np.load(j['source']) as z:u=z['trajectories'][0,0];d=z['delta'];v=z['volumes'];ids=z['ids']
 pair=[list(ids).index(i) for i in j['selection']['ids']];n=len(v);beta=j['beta'];da=j['da'];db=j['db']
 def rhs(t,y):
  a,b=y[:n],y[n:];return np.r_[a*a/b-a+da*d@a,beta*(a*a-b)+db*d@b]
 def jac(t,y):
  a,b=y[:n],y[n:];return np.block([[np.diag(2*a/b-1)+da*d,np.diag(-a*a/b**2)],[np.diag(2*beta*a),-beta*np.eye(n)+db*d]])
 with np.load(f) as z:
  times=z['times'];assert np.array_equal(times,np.arange(0,962,2));late=times>=720;control=z['untouched'];assert np.array_equal(z['sham'],control)
  for arm in p['arms']:
   x=z[arm];start=u.copy()
   if arm in ['exact','conservative']:
    start[:,pair]=u[:,pair[::-1]]
    if arm=='conservative':start[:,pair]*=((u[:,pair]@v[pair])/(start[:,pair]@v[pair]))[:,None]
   elif arm.startswith('noise'):
    start*=np.exp(.01*np.random.default_rng(int(arm[-1])).normal(size=start.shape));start*=((u@v)/(start@v))[:,None]
   assert np.array_equal(start,x[0]);assert np.isfinite(x).all() and (x>0).all()
   row=r['records'][arm];res=float(abs(rhs(960,x[-1].ravel())).max());growth=float(np.linalg.eigvals(jac(960,x[-1].ravel())).real.max());settled=res<1e-6 and growth< -1e-8
   assert settled==row['settled'];assert abs(res-row['rhs_max'])<1e-10;assert abs(growth-row['jacobian_max_real'])<1e-10
   assert np.allclose(start@v-u@v,row['initial_amount_change'],atol=1e-12,rtol=1e-12)
   if arm in ['untouched','exact','conservative']:
    sol=solve_ivp(rhs,(0,960),start.ravel(),t_eval=times,method='BDF',jac=jac,rtol=5e-13,atol=5e-15)
    assert sol.success and (sol.y>0).all();error=float(abs(np.log(sol.y.T.reshape(x.shape)/x)).max());assert error<1e-5;errors.append(error)
   if arm in ['exact','conservative']:
    for item,(i,k) in zip(r['comparisons'][arm],[pair,pair[::-1]]):
     rec=np.linalg.norm(np.log(x[late,:,i]/control[late,:,i]),axis=1)/np.sqrt(2);don=np.linalg.norm(np.log(x[late,:,i]/control[late,:,k]),axis=1)/np.sqrt(2);sep=np.linalg.norm(np.log(control[late,:,i]/control[late,:,k]),axis=1)/np.sqrt(2)
     result='mixed-or-ambiguous'
     if not (settled and r['records']['untouched']['settled']):result='unsettled'
     elif sep.min()<=.1:result='uninformative'
     elif (don-rec).min()>.01:result='recipient-nearer'
     elif (rec-don).min()>.01:result='donor-nearer'
     assert result==item['classification'];assert abs(rec[-1]-item['recipient_distance_final'])<1e-12
     assert abs(don[-1]-item['donor_distance_final'])<1e-12
     counts[result]=counts.get(result,0)+1
for f,h in inputs.items():assert sha(f)==h
out=dict(passed=True,contexts=24,histories=3,third_solver_trials=len(errors),max_bdf_log_error=max(errors),nested_cellwise_classifications=counts,seconds=time.monotonic()-t,protocol_sha256=sha(ROOT/'protocol.json'),summary_sha256=sha(ROOT/'summary.json'),source_sha256=sha(__file__))
(HERE/'review.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
