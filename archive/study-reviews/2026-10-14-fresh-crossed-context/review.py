"""Independent BDF trajectories and bracketed equilibria for fixed contexts."""
from pathlib import Path
import json,time,hashlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT=Path('archive/study-runs/2026-10-14-fresh-crossed-context');HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def bracket_roots(coef):
    a,b,c,d=coef;upper=1+max(abs(x/a) for x in [b,c,d]);cuts=[0.,upper];disc=(2*b)**2-12*a*c
    if disc>=0:
        cuts.extend(x for x in [(-2*b+np.sqrt(disc))/(6*a),(-2*b-np.sqrt(disc))/(6*a)] if 0<x<upper)
    cuts=sorted(cuts);roots=[]
    for left,right in zip(cuts,cuts[1:]):
        if np.polyval(coef,left)*np.polyval(coef,right)<0:roots.append(brentq(lambda x:np.polyval(coef,x),left,right,xtol=1e-13))
    return roots

def run():
    started=time.monotonic();p=json.loads((ROOT/'protocol.json').read_text());s=json.loads((ROOT/'summary.json').read_text());assert json.loads((ROOT/'status.json').read_text())['state']=='completed_pending_review';assert len(s['results'])==24;pins={**p['source_sha256'],**p['input_sha256']}
    for f,h in pins.items():assert sha(f)==h
    errors=[];root_errors=[];contexts=0
    for result in s['results']:
        j=result['job'];file=ROOT/j['job_key']/'paths.npz';assert sha(file)==result['paths_sha256']
        with np.load(j['intact_source']) as z:states={a:z[a+'_control'][0] for a in p['arms']};delta=z['delta'];ids=z['ids']
        pair=[list(ids).index(i) for i in j['selection']['ids']];beta=j['beta'];da=j['da'];db=j['db']
        with np.load(file) as z:
            times=z['times'];assert np.array_equal(times,p['times'])
            for ctx in result['contexts']:
                contexts+=1;arm=ctx['arm'];state=states[arm];cell=list(ids).index(ctx['context_id']);pos=pair.index(cell);n=len(ids)
                def rhs(t,y):
                    u=state.copy();u[:,cell]=y;a,b=y;return np.array([a*a/b-a+da*sum(delta[cell,k]*u[0,k] for k in range(n)),beta*(a*a-b)+db*sum(delta[cell,k]*u[1,k] for k in range(n))])
                def jac(t,y):
                    a,b=y;return np.array([[2*a/b-1+da*delta[cell,cell],-a*a/b**2],[2*beta*a,-beta+db*delta[cell,cell]]])
                k=-delta[cell,cell];pi=da*sum(delta[cell,h]*state[0,h] for h in range(n) if h!=cell);qi=db*sum(delta[cell,h]*state[1,h] for h in range(n) if h!=cell);A=1+da*k;B=beta+db*k;coef=[-A*beta,B+pi*beta,-A*qi,pi*qi]
                assert np.allclose(coef,ctx['equilibria']['coefficients'],rtol=1e-12,atol=1e-12)
                roots=bracket_roots(coef);assert len(roots)==len(ctx['equilibria']['roots'])
                for a,rec in zip(roots,ctx['equilibria']['roots']):
                    y=np.array([a,(beta*a*a+qi)/B]);err=float(abs(np.log(y/rec['state'])).max());root_errors.append(err);assert err<1e-8;assert abs(rhs(0,y)).max()<1e-7;assert (np.linalg.eigvals(jac(0,y)).real.max()< -1e-8)==rec['stable']
                refs=[]
                for startidx,startcell in enumerate(pair):
                    initial=state[:,startcell];saved=z[f'{arm}_{pos}_{startidx}'];assert np.array_equal(saved[0],initial);assert np.isfinite(saved).all() and (saved>0).all()
                    sol=solve_ivp(rhs,(0,960),initial,t_eval=times,method='BDF',jac=jac,rtol=5e-13,atol=5e-15);assert sol.success and (sol.y>0).all();ref=sol.y.T;err=float(abs(np.log(ref/saved)).max());assert err<1e-5;errors.append(err);refs.append(ref)
                    trial=ctx['trials'][startidx];res=float(abs(rhs(960,saved[-1])).max());growth=float(np.linalg.eigvals(jac(960,saved[-1])).real.max());assert (res<1e-6 and growth< -1e-8)==trial['settled'];assert abs(res-trial['rhs_max'])<1e-10
                    assert np.allclose(saved[-1],trial['endpoint'],rtol=1e-12,atol=1e-12)
                settled=all(abs(rhs(960,x[-1])).max()<1e-6 and np.linalg.eigvals(jac(960,x[-1])).real.max()< -1e-8 for x in refs);separation=float(np.linalg.norm(np.log(refs[0][-1]/refs[1][-1]))/np.sqrt(2))
                label='unsettled' if not settled else 'sampled-convergence' if separation<=1e-4 else 'distinct-stable-outcomes' if separation>.1 else 'intermediate-separation';assert label==ctx['classification']
    for f,h in pins.items():assert sha(f)==h
    out=dict(passed=True,histories=3,contexts_checked=contexts,bdf_trajectories=len(errors),max_bdf_log_error=max(errors),max_bracketed_root_log_error=max(root_errors),all_bdf_classifications_agree=True,seconds=time.monotonic()-started,protocol_sha256=sha(ROOT/'protocol.json'),summary_sha256=sha(ROOT/'summary.json'),review_source_sha256=sha(__file__))
    (HERE/'review.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
