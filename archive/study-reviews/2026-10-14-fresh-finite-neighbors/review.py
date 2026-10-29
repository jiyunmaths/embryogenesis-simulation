"""Independent conductance construction, BDF solves and endpoint measurements."""
from pathlib import Path
import json,time,hashlib
import numpy as np
from scipy.integrate import solve_ivp
ROOT=Path('archive/study-runs/2026-10-14-fresh-finite-neighbors');HERE=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def run():
    started=time.monotonic();p=json.loads((ROOT/'protocol.json').read_text());s=json.loads((ROOT/'summary.json').read_text());assert json.loads((ROOT/'status.json').read_text())['state']=='completed_pending_review';assert len(s['results'])==6;pins={**p['source_sha256'],**p['input_sha256']}
    for f,h in pins.items():assert sha(f)==h
    errors=[];mass_errors=[];all_endpoints={};bdf_ends={}
    for r in s['results']:
        j=r['job'];clamp=json.loads(Path(j['clamped_result']).read_text());file=ROOT/j['job_key']/'paths.npz';assert sha(file)==r['paths_sha256']
        with np.load(j['intact_source']) as z:state=z['untouched_control'][0];d=z['delta'];v=z['volumes'];ids=z['ids']
        n=len(ids);cell=list(ids).index(r['context_id']);base=v[:,None]*d;np.fill_diagonal(base,0);beta=j['beta'];da=j['da'];db=j['db']
        def graph(scale):
            g=base.copy();g[cell,:]*=scale;g[:,cell]*=scale
            dd=g/v[:,None];np.fill_diagonal(dd,-dd.sum(axis=1));assert np.max(abs(v@dd))<1e-10
            return dd
        def fun(y,scale):
            a,b=y[:n],y[n:];dd=graph(scale);return np.r_[a*a/b-a+da*dd@a,beta*(a*a-b)+db*dd@b]
        def jac(y,scale):
            a,b=y[:n],y[n:];dd=graph(scale);return np.block([[np.diag(2*a/b-1)+da*dd,np.diag(-a*a/b**2)],[np.diag(2*beta*a),-beta*np.eye(n)+db*dd]])
        endpoints={};bdf_ends={}
        with np.load(file) as z:
            for tr in r['trials']:
                key=tr['key'];dur=tr['duration'];sf=tr['final_scale'];ref=next(x for x in clamp['trials'] if x['key']==key);initial=state.copy();initial[:,cell]=ref['initial'];pre=z[key+'_pre'];post=z[key+'_post'];ta=z[key+'_pre_times'];tb=z[key+'_post_times'];assert np.array_equal(pre[0],initial) and np.array_equal(pre[-1],post[0]);assert tb[-1]==960
                assert np.allclose((initial-state)@v,tr['initial_amount_change'],atol=1e-12)
                if dur:
                    sol=solve_ivp(lambda t,y:fun(y,1-(1-sf)*t/dur),(0,dur),initial.ravel(),t_eval=ta,method='BDF',jac=lambda t,y:jac(y,1-(1-sf)*t/dur),rtol=5e-13,atol=5e-15);assert sol.success and (sol.y>0).all();refpre=sol.y.T.reshape(pre.shape)
                else:refpre=initial[None]
                sol=solve_ivp(lambda t,y:fun(y,sf),(0,960),refpre[-1].ravel(),t_eval=tb,method='BDF',jac=lambda t,y:jac(y,sf),rtol=5e-13,atol=5e-15);assert sol.success and (sol.y>0).all();refpost=sol.y.T.reshape(post.shape);error=max(float(abs(np.log(refpre/pre)).max()),float(abs(np.log(refpost/post)).max()));assert error<1e-5;errors.append(error);bdf_ends[key]=refpost[-1]
                end=post[-1];endpoints[key]=end;res=float(abs(fun(end.ravel(),sf)).max());growth=float(np.linalg.eigvals(jac(end.ravel(),sf)).real.max());assert (res<1e-6 and growth< -1e-8)==tr['settled'];assert abs(res-tr['rhs_max'])<1e-9
                refs=clamp['final_stable_roots'][str(sf)];sep=np.linalg.norm(np.log(np.array(refs[0]['state'])/refs[1]['state']))/np.sqrt(2);ds=[float(np.linalg.norm(np.log(end[:,cell]/x['state']))/np.sqrt(2)) for x in refs];label='ambiguous' if sep<=.1 or abs(ds[0]-ds[1])<=.01 else ['low-reference-nearer','high-reference-nearer'][int(np.argmin(ds))];assert label==tr['reference_descriptor'];assert np.allclose(ds,tr['reference_distances'],atol=1e-12)
                by=refpost[-1];bds=[float(np.linalg.norm(np.log(by[:,cell]/x['state']))/np.sqrt(2)) for x in refs];blabel='ambiguous' if sep<=.1 or abs(bds[0]-bds[1])<=.01 else ['low-reference-nearer','high-reference-nearer'][int(np.argmin(bds))];assert blabel==label
                assert (abs(fun(by.ravel(),sf)).max()<1e-6 and np.linalg.eigvals(jac(by.ravel(),sf)).real.max()< -1e-8)==tr['settled']
                for concentrations in [initial,end]:mass_errors.append(float(abs((concentrations@graph(sf).T)@v).max()))
            for item in r['comparisons']:
                sf=item['final_scale'];dur=item['duration'];prefix=f's{sf}_t{int(dur)}_';a=endpoints[prefix+'0'];b=endpoints[prefix+'1'];gap=float(np.linalg.norm(np.log(a[:,cell]/b[:,cell]))/np.sqrt(2));net=float(np.sqrt(np.sum(np.log(a/b)**2*v)/(2*v.sum())));assert abs(gap-item['target_log_separation'])<1e-12;assert abs(net-item['network_log_distance'])<1e-12
                settled=all(abs(fun(x.ravel(),sf)).max()<1e-6 and np.linalg.eigvals(jac(x.ravel(),sf)).real.max()< -1e-8 for x in [a,b]);label='unsettled' if not settled else 'target-convergence' if gap<=1e-4 else 'distinct-stable-target-states' if gap>.1 else 'intermediate-separation';assert label==item['classification']
                aa=bdf_ends[prefix+'0'];bb=bdf_ends[prefix+'1'];bgap=float(np.linalg.norm(np.log(aa[:,cell]/bb[:,cell]))/np.sqrt(2));bsettled=all(abs(fun(x.ravel(),sf)).max()<1e-6 and np.linalg.eigvals(jac(x.ravel(),sf)).real.max()< -1e-8 for x in [aa,bb]);blabel='unsettled' if not bsettled else 'target-convergence' if bgap<=1e-4 else 'distinct-stable-target-states' if bgap>.1 else 'intermediate-separation';assert blabel==label
    for f,h in pins.items():assert sha(f)==h
    assert len(errors)==108
    out=dict(passed=True,histories=3,contexts=6,bdf_trajectories=len(errors),max_bdf_log_error=max(errors),max_net_transport_amount_rate=max(mass_errors),seconds=time.monotonic()-started,protocol_sha256=sha(ROOT/'protocol.json'),summary_sha256=sha(ROOT/'summary.json'),source_sha256=sha(__file__))
    (HERE/'review.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':run()
