"""Independent saved-data and concentration-coordinate numerical audit.

No imports from embryo or the qualification driver.
"""
from pathlib import Path
import hashlib,json
from datetime import datetime,timezone
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq

root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-amount-qualification')
sha=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
p=json.loads((root/'protocol.json').read_text());s=json.loads((root/'summary.json').read_text());c=p['config'];lim=c['limits']
assert sha(root/'protocol.json')==s['protocol_sha256']
for group in ['source_sha256','input_sha256']:
    for f,h in p[group].items():assert sha(f)==h,f
hashes={};failures=[]

def load(rec):
    assert sha(rec['path'])==rec['sha256'];hashes[rec['path']]=rec['sha256']
    return dict(np.load(rec['path']))


def logerr(a,b):
    a=np.asarray(a);b=np.asarray(b);assert np.isfinite(a).all() and np.isfinite(b).all() and np.all(a>0) and np.all(b>0)
    return float(np.max(abs(np.log(a/b))))


def gate(name,passed,**values):
    if not passed:failures.append(dict(name=name,**values))


def classify(y,n,alpha,K):
    x=brentq(lambda x:alpha/(1+(x*x/(K*K*(1+x*x)))**2)-x,1e-12,alpha)
    gs=x/(1+x*x);xm=alpha/(1+(2*K)**-4)
    N,G=y[:n],y[n:2*n]
    return np.where((N>.8*xm)&(G<gs),1,np.where((N<.2*xm)&(G>gs),-1,0))


max_frozen=0.;max_solver=0.;max_clock=0.;frozen_lookup={}
assert len(s['frozen'])==54
for rec in s['frozen']:
    z=load(rec);old=dict(np.load(rec['source']));job=next(j for j in p['jobs'] if j['key']==rec['key'])
    n=len(old['ids']);scale=np.r_[old['volumes'],old['volumes'],old['extracellular_capacities']]
    np.testing.assert_array_equal(z['scale'],scale);np.testing.assert_array_equal(z['times'],old['times'])
    np.testing.assert_array_equal(z['initial'],old['initial']*scale)
    for method in ['Radau','BDF']:
        np.testing.assert_array_equal(z[method][0],z['initial'])
        err=logerr(z[method]/scale,old[method]);max_frozen=max(max_frozen,err)
        assert abs(err-rec['replay_log'][method])<1e-13
        labels=np.array_equal(classify(z[method][-1]/scale,n,job['alpha'],job['K']),classify(old[method][-1],n,job['alpha'],job['K']))
        assert bool(labels)==rec['labels_agree'][method]
        gate('frozen',err<lim['frozen_log'] and labels,key=rec['key'],method=method,error=err)
    err=logerr(z['Radau'],z['BDF']);max_solver=max(max_solver,err);assert abs(err-rec['solver_log'])<1e-13
    gate('frozen_solver',err<lim['solver_log'],key=rec['key'],error=err)
    assert rec['passed']==bool(max(rec['replay_log'].values())<lim['frozen_log'] and err<lim['solver_log'] and all(rec['labels_agree'].values()))
    frozen_lookup[rec['key']]=z
assert {q['history'] for q in s['frozen']}=={1101,1102,1103}
for rec in s['clocks']:
    a=frozen_lookup[rec['fine']];b=frozen_lookup[rec['fine'].replace('_fine','_coarse')]
    err=logerr(a['Radau']/a['scale'],b['Radau']/b['scale']);max_clock=max(max_clock,err)
    assert abs(err-rec['max_log'])<1e-13 and rec['passed']==bool(err<lim['source_clock_log'])
    gate('source_clock',err<lim['source_clock_log'],key=rec['fine'],error=err)


exact_error=0.;closed_drift=0.
for rec in s['exact']:
    z=load(rec);E=np.array([.2,.35,.25]);g=np.array([[0.,1,.3],[1,0,.6],[.3,.6,0]])
    np.testing.assert_array_equal(z['g'],g);Q0=np.array([.6,2.8,.5]);np.testing.assert_array_equal(z['Q0'],Q0)
    A=-(np.diag(g.sum(1))-g)*.5/E[None,:];t=z['times']
    if rec['name']=='switch':
        g2=np.array([[0.,0,.7],[0,0,.8],[.7,.8,0]]);np.testing.assert_array_equal(z['g_after'],g2)
        A2=-(np.diag(g2.sum(1))-g2)*.5/E[None,:]
        reference=np.array([expm(A*x)@Q0 if x<=2 else expm(A2*(x-2))@expm(A*2)@Q0 for x in t])
    else:
        r={'expand':.3,'fixed':0.,'contract':-.3}[rec['name']];assert float(z['r'])==r
        np.testing.assert_allclose(z['capacities'],E[None,:]*np.exp(r*t[:,None]),atol=1e-14)
        rate=.1-r;reference=np.array([expm(A*np.expm1(rate*x)/rate)@Q0 for x in t])
    np.testing.assert_allclose(z['exact'],reference,rtol=1e-13,atol=1e-14)
    error=max(float(np.max(abs(z[m]-reference))/np.max(abs(reference))) for m in ['Radau','BDF'])
    drift=max(float(np.max(abs(z[m].sum(1)-Q0.sum()))/Q0.sum()) for m in ['Radau','BDF'])
    assert all(np.isfinite(z[m]).all() and np.all(z[m]>0) for m in ['Radau','BDF'])
    assert abs(error-rec['relative_error'])<1e-13 and abs(drift-rec['amount_drift'])<1e-13
    gate('analytical',error<lim['analytic_relative'] and drift<lim['amount_relative'],case=rec['name'],error=error,drift=drift)
    exact_error=max(exact_error,error);closed_drift=max(closed_drift,drift)


moving=s['coupled'];refs=[load(rec) for rec in moving['references']]
geometry_keys=['volumes','capacities','conductance','sites','secretion','uptake','bulk_decay','length_squared','alpha','K','tau_g','tau_f','v_rate','e_rate']
np.testing.assert_array_equal(refs[0]['volumes'],[1,1.4]);np.testing.assert_array_equal(refs[0]['capacities'],[.2,.35,.25])
np.testing.assert_array_equal(refs[0]['sites'],[0,2]);np.testing.assert_array_equal(refs[0]['secretion'],[.2,.25]);np.testing.assert_array_equal(refs[0]['uptake'],[.1,.125])
np.testing.assert_array_equal(refs[0]['v_rate'],[.04,-.03]);np.testing.assert_array_equal(refs[0]['e_rate'],[.15,-.1,.08])
np.testing.assert_array_equal(refs[0]['Radau'][0],np.r_[np.array([2,7])*[1,1.4],np.array([.8,.1])*[1,1.4],np.array([3,8,2])*[.2,.35,.25]])


def geom(z,t):
    u=t-z['times'][0];V=z['volumes']*np.exp(z['v_rate']*u);E=z['capacities']*np.exp(z['e_rate']*u)
    g=z['conductance']*(1+.3*np.sin(1.1*u))
    return V,E,g,np.r_[V,V,E]


def rhs_concentration(t,state,z):
    n=len(z['volumes']);m=len(z['capacities']);V,E,g,scale=geom(z,t)
    N,G,F=state[:n],state[n:2*n],state[2*n:2*n+m];S=F[z['sites']]
    # Explicit concentration dilution; independently reconstruct source/loss amounts.
    dN=z['alpha']/(1+(S*G/z['K']**2)**2)-N-z['v_rate']*N
    dG=(S/(1+N*N)-G)/z['tau_g']-z['v_rate']*G
    prod=np.zeros(m);up=np.zeros(m);prod[z['sites']]=z['secretion']*N;up[z['sites']]=z['uptake']*S
    bulk=E*z['bulk_decay']*F
    exchange=np.sum(g*(F[None,:]-F[:,None]),axis=1)*z['length_squared']
    dF=(prod-up-bulk+exchange)/(E*z['tau_f'])-z['e_rate']*F
    rates=np.array([prod.sum(),bulk.sum(),up.sum()])/z['tau_f']
    return np.r_[dN,dG,dF,rates]


coordinate_error=0.;independent_error=0.;continuous_budget=0.
for z in refs:
    scales=np.array([geom(z,t)[3] for t in z['times']]);n=len(z['volumes'])
    for method in ['Radau','BDF','concentration']:
        assert np.isfinite(z[method]).all() and np.all(z[method]>0)
        coordinate_error=max(coordinate_error,logerr(z['Radau']/scales,z[method]/scales))
    # Integrate separate source, bulk-loss and uptake budgets in an independent
    # concentration system with tighter tolerance; none uses the new kernel.
    initial=np.r_[z['Radau'][0]/scales[0],[0.,0.,0.]]
    fit=solve_ivp(lambda t,y:rhs_concentration(t,y,z),(z['times'][0],z['times'][-1]),initial,
        method='DOP853',rtol=1e-12,atol=1e-14,t_eval=z['times'])
    assert fit.success
    independent_error=max(independent_error,logerr(fit.y[:-3].T,z['Radau']/scales))
    Qend=(fit.y[:-3,-1]*scales[-1])[2*n:].sum();Qstart=z['Radau'][0,2*n:].sum()
    budget=fit.y[-3,-1]-fit.y[-2,-1]-fit.y[-1,-1]
    continuous_budget=max(continuous_budget,float(abs(Qend-Qstart-budget)/max(1,abs(Qstart),abs(budget))))
assert abs(coordinate_error-moving['coordinate_log'])<1e-12
gate('coordinates',max(coordinate_error,independent_error)<lim['coordinate_log'],saved_error=coordinate_error,independent_error=independent_error)
gate('continuous_amount_budget',continuous_budget<lim['amount_relative'],error=continuous_budget)


# Check event maps against the registered rules, not only their total sums.
event_error=0.;roundtrip_error=0.;events={}
for rec in moving['events']:
    z=load(rec);name=Path(rec['path']).stem;events[name]=z
    n=len(z['old_volumes']);nn=len(z['new_volumes']);m=len(z['old_capacities']);stage=int(name.rsplit('_',1)[-1]) if name.startswith('event_coupled') else int(name.split('_')[2])
    if stage==0:
        T=np.eye(n);W=np.array([[.8,.2,0],[.2,.7,.1],[0,.1,.9]])
    else:
        T=np.vstack([np.eye(n),np.zeros(n)]);T[0,0]=.4;T[-1,0]=.6
        W=np.vstack([np.eye(m),np.zeros(m)]);W[0,0]=.65;W[-1,0]=.35
    np.testing.assert_allclose(z['cell_transfer'],T,atol=1e-14);np.testing.assert_allclose(z['extracellular_transfer'],W,atol=1e-14)
    expected=np.r_[T@z['before'][:n],T@z['before'][n:2*n],W@z['before'][2*n:]]
    np.testing.assert_allclose(z['after'],expected,rtol=1e-13,atol=1e-14)
    for field in ['volumes','secretion','uptake']:
        np.testing.assert_allclose(z['new_'+field],T@z['old_'+field],atol=1e-14)
    np.testing.assert_allclose(z['new_capacities'],W@z['old_capacities'],atol=1e-14)
    for old,new in [(z['before'][:n],z['after'][:nn]),(z['before'][n:2*n],z['after'][nn:2*nn]),(z['before'][2*n:],z['after'][2*nn:])]+[(z['old_'+k],z['new_'+k]) for k in ['volumes','capacities','secretion','uptake']]:
        event_error=max(event_error,float(abs(new.sum()-old.sum())/max(1.,abs(old.sum()))))
    ref=refs[stage];V,E,g,scale=geom(ref,ref['times'][-1]);nxt=refs[stage+1]
    np.testing.assert_allclose(z['old_volumes'],V,atol=1e-14);np.testing.assert_allclose(z['old_capacities'],E,atol=1e-14)
    np.testing.assert_allclose(nxt['volumes'],T@V,atol=1e-14);np.testing.assert_allclose(nxt['capacities'],W@E,atol=1e-14)
    expected_g=g if stage==0 else W@g@W.T
    if stage==1:expected_g[0,-1]=expected_g[-1,0]=.5
    np.testing.assert_allclose(nxt['conductance'],expected_g,atol=1e-14)
    np.testing.assert_allclose(nxt['secretion'],T@ref['secretion'],atol=1e-14);np.testing.assert_allclose(nxt['uptake'],T@ref['uptake'],atol=1e-14)
    expected_vr=ref['v_rate'] if stage==0 else np.r_[ref['v_rate'],ref['v_rate'][0]]
    expected_er=ref['e_rate'] if stage==0 else np.r_[ref['e_rate'],ref['e_rate'][0]]
    np.testing.assert_array_equal(nxt['v_rate'],expected_vr);np.testing.assert_array_equal(nxt['e_rate'],expected_er)
    np.testing.assert_array_equal(nxt['sites'],ref['sites'] if stage==0 else np.r_[ref['sites'],m])
    np.testing.assert_array_equal(nxt['bulk_decay'],np.full(len(nxt['capacities']),.5))
    if name.startswith('event_reference'):
        method=name.split('_')[-1];np.testing.assert_array_equal(z['before'],ref[method][-1])
        expected=z['after']
        if method=='concentration':
            # The independent concentration solver explicitly divides by the new
            # capacities and converts back for storage; verify that exact route.
            scale=np.r_[nxt['volumes'],nxt['volumes'],nxt['capacities']]
            expected=(expected/scale)*scale
            roundtrip_error=max(roundtrip_error,float(np.max(abs(expected-z['after']))))
        np.testing.assert_array_equal(expected,nxt[method][0])
assert len(events)==14 and abs(event_error-moving['event_amount_error'])<1e-13
gate('events',event_error<lim['amount_relative'],error=event_error)


errors=[]
for rec in moving['refinement']:
    worst=0.;dt=rec['dt'];previous=None
    for stage,f in enumerate(rec['files']):
        z=load(f);ref=refs[stage]
        for key in geometry_keys:np.testing.assert_array_equal(z[key],ref[key])
        np.testing.assert_allclose(z['times'],ref['times'],atol=1e-13,rtol=0)
        worst=max(worst,logerr(z['amounts'],ref['Radau']))
        if stage==0:np.testing.assert_array_equal(z['amounts'][0],ref['Radau'][0])
        else:np.testing.assert_array_equal(z['amounts'][0],events[f'event_coupled_{dt:g}_{stage-1}']['after'])
        if stage<2:np.testing.assert_array_equal(z['amounts'][-1],events[f'event_coupled_{dt:g}_{stage}']['before'])
    assert abs(worst-rec['max_log'])<1e-12;errors.append(worst)
ratios=[errors[i]/errors[i+1] for i in range(3)];np.testing.assert_allclose(ratios,moving['error_ratios'],atol=1e-12)
gate('refinement',errors[-1]<lim['finest_coupling_log'] and all(lim['minimum_refinement_ratio']<x<lim['maximum_refinement_ratio'] for x in ratios),errors=errors,ratios=ratios)
assert len(hashes)==len(list(root.glob('*.npz')))==87
supplement=root/'kernel_reference_check';sp=json.loads((supplement/'protocol.json').read_text());ss=json.loads((supplement/'summary.json').read_text())
assert ss['protocol_sha256']==sha(supplement/'protocol.json')
for group in ['source_sha256','input_sha256']:
    for f,h in sp[group].items():assert sha(f)==h,f
kernel_error=0.;kernel_drift=0.
for rec in ss['results']:
    z=load(rec);reference=dict(np.load(rec['reference_path']))
    assert any(r['name']==rec['name'] and r['path']==rec['reference_path'] for r in s['exact'])
    np.testing.assert_array_equal(z['times'],reference['times'])
    # The exact arrays were independently regenerated and checked above.
    err=max(float(np.max(abs(z[m]-reference['exact']))/np.max(abs(reference['exact']))) for m in ['Radau','BDF'])
    drift=max(float(np.max(abs(z[m].sum(1)-reference['Q0'].sum()))/reference['Q0'].sum()) for m in ['Radau','BDF'])
    assert all(np.isfinite(z[m]).all() and np.all(z[m]>0) for m in ['Radau','BDF'])
    assert abs(err-rec['relative_error'])<1e-13 and abs(drift-rec['amount_drift'])<1e-13
    gate('direct_kernel_analytical',err<lim['analytic_relative'] and drift<lim['amount_relative'],case=rec['name'],error=err,drift=drift)
    kernel_error=max(kernel_error,err);kernel_drift=max(kernel_drift,drift)
assert len(ss['results'])==4 and len(hashes)==91
result=dict(saved_data_consistent=True,all_gates_passed=bool(s['passed'] and not failures),reviewed_utc=datetime.now(timezone.utc).isoformat(),
    protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),review_source_sha256=sha(__file__),supplement_protocol_sha256=sha(supplement/'protocol.json'),supplement_summary_sha256=sha(supplement/'summary.json'),
    independent_histories=[1101,1102,1103],new_histories=0,saved_paths=len(hashes),frozen_replays=54,
    frozen_max_log=max_frozen,solver_max_log=max_solver,source_clock_max_log=max_clock,
    analytic_relative_max=exact_error,direct_kernel_analytic_relative_max=kernel_error,direct_kernel_amount_drift_max=kernel_drift,closed_amount_drift_max=closed_drift,event_amount_error=event_error,concentration_roundtrip_absolute_max=roundtrip_error,
    coordinate_log=coordinate_error,independent_concentration_log=independent_error,continuous_amount_budget_error=continuous_budget,
    coupling_steps=c['coupling_steps'],coupling_errors=errors,coupling_error_ratios=ratios,failures=failures,arrays_sha256=hashes)
Path(__file__).with_name('review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='arrays_sha256'},indent=2))
