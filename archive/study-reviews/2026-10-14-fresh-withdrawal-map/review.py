"""Independent segmented BDF verification of withdrawal schedules."""
from pathlib import Path
import json,hashlib,time
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path('archive/study-runs/2026-10-14-fresh-withdrawal-map');HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def run():
    started=time.monotonic();p=json.loads((ROOT/'protocol.json').read_text());pins={**p['source_sha256'],**p['input_sha256']}
    def wait_json(path):
        while True:
            status=json.loads((ROOT/'status.json').read_text())
            if status['state']=='stopped':raise RuntimeError('Production stopped; acceptance blocked')
            try:return json.loads(path.read_text())
            except (FileNotFoundError,json.JSONDecodeError):
                if time.monotonic()-started>1800:raise TimeoutError(path)
                time.sleep(2)
    reviewed=[]
    for f,h in pins.items():assert sha(f)==h
    errors=[]
    for job in p['jobs']:
        r=wait_json(ROOT/job['job_key']/'result.json');reviewed.append(r)
        j=r['job'];file=ROOT/j['job_key']/'paths.npz';assert sha(file)==r['paths_sha256']
        with np.load(j['intact_source']) as z:state=z['untouched_control'][0];d=z['delta'];ids=z['ids']
        cell=list(ids).index(r['context_id']);beta=j['beta'];da=j['da'];db=j['db']
        def rhs(y,scale):
            u=state.copy();u[:,cell]=y;a,b=y;return np.array([a*a/b-a+scale*da*(d[cell]@u[0]),beta*(a*a-b)+scale*db*(d[cell]@u[1])])
        def jac(y,scale):
            a,b=y;return np.array([[2*a/b-1+scale*da*d[cell,cell],-a*a/b**2],[2*beta*a,-beta+scale*db*d[cell,cell]]])
        with np.load(file) as z:
            for tr in r['trials']:
                key=tr['key'];duration=tr['duration'];sf=tr['final_scale'];initial=np.array(tr['initial']);pre=z[key+'_pre'];post=z[key+'_post'];ta=z[key+'_pre_times'];tb=z[key+'_post_times'];assert np.array_equal(pre[0],initial) and np.array_equal(pre[-1],post[0]);assert tb[-1]==960
                if duration:
                    assert np.array_equal(ta,np.linspace(0,duration,201))
                    def schedule(t):return 1.-(1.-sf)*t/duration
                    sol=solve_ivp(lambda t,y:rhs(y,schedule(t)),(0,duration),initial,t_eval=ta,method='BDF',jac=lambda t,y:jac(y,schedule(t)),rtol=5e-13,atol=5e-15);assert sol.success and (sol.y>0).all();refpre=sol.y.T
                else:refpre=initial[None]
                sol=solve_ivp(lambda t,y:rhs(y,sf),(0,960),refpre[-1],t_eval=tb,method='BDF',jac=lambda t,y:jac(y,sf),rtol=5e-13,atol=5e-15);assert sol.success and (sol.y>0).all();refpost=sol.y.T
                error=max(float(abs(np.log(refpre/pre)).max()),float(abs(np.log(refpost/post)).max()));assert error<1e-5;errors.append(error)
                end=refpost[-1];res=abs(rhs(end,sf)).max();growth=np.linalg.eigvals(jac(end,sf)).real.max();dist=[float(np.linalg.norm(np.log(end/e['state']))/np.sqrt(2)) for e in r['final_stable_roots'][str(sf)]];idx=int(np.argmin(dist));label=['low','high'][idx] if res<1e-6 and growth< -1e-8 and dist[idx]<1e-4 else 'unresolved';assert label==tr['outcome']
                assert np.allclose(pre[-1],tr['ramp_end'],rtol=1e-12,atol=1e-12);assert np.allclose(post[-1],tr['endpoint'],rtol=1e-12,atol=1e-12)
    for f,h in pins.items():assert sha(f)==h
    assert len(errors)==504
    while json.loads((ROOT/'status.json').read_text())['state']=='running':time.sleep(1)
    assert json.loads((ROOT/'status.json').read_text())['state']=='completed_pending_review'
    s=json.loads((ROOT/'summary.json').read_text());assert s['results']==reviewed
    out=dict(passed=True,histories=3,contexts=6,bdf_trajectories=len(errors),max_bdf_log_error=max(errors),all_bdf_outcomes_agree=True,seconds=time.monotonic()-started,protocol_sha256=sha(ROOT/'protocol.json'),summary_sha256=sha(ROOT/'summary.json'),source_sha256=sha(__file__))
    (HERE/'review.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
