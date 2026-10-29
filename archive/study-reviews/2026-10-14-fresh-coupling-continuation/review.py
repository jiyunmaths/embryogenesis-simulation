"""Independent bracketed equilibrium scan and BDF withdrawal trajectories."""
from pathlib import Path
import json,hashlib,time,math
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
ROOT=Path('archive/study-runs/2026-10-14-fresh-coupling-continuation');HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def roots(coef):
    a,b,c,d=coef;upper=1+max(abs(x/a) for x in [b,c,d]);disc=4*b*b-12*a*c;cuts=[0.,upper]
    if disc>=0:cuts+= [x for x in [(-2*b+np.sqrt(disc))/(6*a),(-2*b-np.sqrt(disc))/(6*a)] if 0<x<upper]
    cuts=sorted(cuts);out=[]
    for l,r in zip(cuts,cuts[1:]):
        if np.polyval(coef,l)*np.polyval(coef,r)<0:out.append(brentq(lambda x:np.polyval(coef,x),l,r,xtol=1e-22,rtol=1e-14))
    return out

def run():
    started=time.monotonic();p=json.loads((ROOT/'protocol.json').read_text());s=json.loads((ROOT/'summary.json').read_text());assert json.loads((ROOT/'status.json').read_text())['state']=='completed_pending_review';assert sha(ROOT/'paths.npz')==s['paths_sha256'];pins={**p['source_sha256'],**p['input_sha256']}
    for f,h in pins.items():assert sha(f)==h
    jobs={j['job_key']:j for j in p['jobs']};errors=[];rooterrors=[];checked=0;lookup={};bernstein_positive=0
    for ctx in s['contexts']:
        name=ctx['key'];j=next(j for key,j in jobs.items() if name.startswith(key+'_'))
        with np.load(j['intact_source']) as z:state=z[ctx['arm']+'_control'][0];ids=z['ids'];d=z['delta']
        cell=list(ids).index(ctx['context_id']);beta=j['beta'];da=j['da'];db=j['db'];k=-d[cell,cell];pi=da*sum(d[cell,h]*state[0,h] for h in range(len(ids)) if h!=cell);qi=db*sum(d[cell,h]*state[1,h] for h in range(len(ids)) if h!=cell)
        lookup[name]=(state,d,cell,beta,da,db)
        coefdisc=ctx['discriminant']['deflated_coefficients'];n=len(coefdisc)-1
        bern=[sum(coefdisc[i]*math.comb(kk,i)/math.comb(n,i) for i in range(kk+1)) for kk in range(n+1)]
        if min(bern)>0:bernstein_positive+=1
        for row in ctx['scan']:
            scale=row['scale'];A=1+scale*da*k;B=beta+scale*db*k;pp=scale*pi;qq=scale*qi;coef=[-A*beta,B+pp*beta,-A*qq,pp*qq]
            candidates=roots(coef) if scale>0 else [1.]
            assert len(candidates)==len(row['roots']),(name,scale)
            for a,stored in zip(candidates,row['roots']):
                b=(beta*a*a+qq)/B;y=np.array([a,b]);err=float(abs(np.log(y/stored['state'])).max());assert err<1e-7;rooterrors.append(err)
                J=np.array([[2*a/b-1-scale*da*k,-a*a/b**2],[2*beta*a,-beta-scale*db*k]])
                assert (np.linalg.eigvals(J).real.max()< -1e-8)==stored['stable'];checked+=1
            if scale>0:
                a,b,c,e=coef;disc=b*b*c*c-4*a*c**3-4*b**3*e-27*a*a*e*e+18*a*b*c*e
                assert np.isclose(disc/scale**2,np.polynomial.polynomial.polyval(scale,coefdisc),rtol=1e-8,atol=1e-12)
        assert np.isclose(qi-4*beta*pi,ctx['small_scale_margin'],rtol=1e-12)
    with np.load(ROOT/'paths.npz') as z:
        times=z['times']
        for tr in s['trials']:
            state,d,cell,beta,da,db=lookup[tr['context']];scale=tr['scale'];initial=np.array(tr['initial']);saved=z[tr['key']];assert np.array_equal(saved[0],initial)
            def fun(t,y):
                u=state.copy();u[:,cell]=y;a,b=y;return np.array([a*a/b-a+scale*da*(d[cell]@u[0]),beta*(a*a-b)+scale*db*(d[cell]@u[1])])
            def jac(t,y):
                a,b=y;return np.array([[2*a/b-1+scale*da*d[cell,cell],-a*a/b**2],[2*beta*a,-beta+scale*db*d[cell,cell]]])
            sol=solve_ivp(fun,(0,960),initial,t_eval=times,method='BDF',jac=jac,rtol=5e-13,atol=5e-15);assert sol.success and (sol.y>0).all();error=float(abs(np.log(sol.y.T/saved)).max());assert error<1e-5;errors.append(error)
            res=abs(fun(960,sol.y[:,-1])).max();growth=np.linalg.eigvals(jac(960,sol.y[:,-1])).real.max();assert (res<1e-6 and growth< -1e-8)==tr['settled']
    for f,h in pins.items():assert sha(f)==h
    out=dict(passed=True,histories=3,contexts=len(s['contexts']),bracketed_roots_checked=checked,max_root_log_error=max(rooterrors),discriminant_positive_bernstein_certificates=bernstein_positive,bdf_trajectories=len(errors),max_bdf_log_error=max(errors),seconds=time.monotonic()-started,protocol_sha256=sha(ROOT/'protocol.json'),summary_sha256=sha(ROOT/'summary.json'),source_sha256=sha(__file__))
    (HERE/'review.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
