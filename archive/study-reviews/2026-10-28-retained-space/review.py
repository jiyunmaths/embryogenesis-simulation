"""Independent saved-data reconstruction; no simulation package imports."""
from collections import Counter
from datetime import datetime,timezone
import hashlib,json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,linprog
from scipy.spatial.distance import cdist

root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/retained-extracellular-space')
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
p=json.loads((root/'protocol.json').read_text());summary=json.loads((root/'summary.json').read_text());base=p['config'];parent=Path(base['parent'])
assert summary['protocol_sha256']==sha(root/'protocol.json')
for category in ['source_sha256','input_sha256']:
    for path,h in p[category].items():assert sha(path)==h,path
x=brentq(lambda x:base['alpha']/(1+(x*x/(base['K']**2*(1+x*x)))**2)-x,1e-12,base['alpha'])
gs=x/(1+x*x);xm=base['alpha']/(1+(2*base['K'])**-4)


def labels(y,n,band=(.2,.8)):
    N,G=y[...,:n],y[...,n:2*n]
    return np.where((N>band[1]*xm)&(G<gs),1,np.where((N<band[0]*xm)&(G>gs),-1,0))


def progenitors(y,n):
    return (y[:n]>=.2*xm)&(y[:n]<=.8*xm)&(y[n:2*n]>=.5*gs)


def logerr(a,b):
    both_zero=(a==0)&(b==0)
    assert np.all(a[~both_zero]>0) and np.all(b[~both_zero]>0)
    return float(np.max(abs(np.log(a[~both_zero]/b[~both_zero])),initial=0.))


lp_count=0;max_lp_residual=0.
def distance(a,b):
    global lp_count,max_lp_residual
    n,m=len(a),len(b);cost=cdist(a,b)/np.sqrt(2)
    A=np.vstack([np.kron(np.eye(n),np.ones((1,m))),np.kron(np.ones((1,n)),np.eye(m))])
    masses=np.r_[np.full(n,1/n),np.full(m,1/m)]
    fit=linprog(cost.ravel(),A_eq=A,b_eq=masses,bounds=(0,None),method='highs-ds',
                options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    assert fit.success
    residual=float(np.max(abs(A@fit.x-masses)));assert residual<1e-9
    assert np.min(cost.ravel()-A.T@fit.eqlin.marginals)>-1e-7
    np.testing.assert_allclose(fit.fun,masses@fit.eqlin.marginals,atol=1e-8)
    lp_count+=1;max_lp_residual=max(max_lp_residual,residual)
    return float(fit.fun)


def marginal(a,b):
    z=np.unique(np.r_[a,b]);f=np.searchsorted(np.sort(a),z[:-1],side='right')/len(a)
    g=np.searchsorted(np.sort(b),z[:-1],side='right')/len(b)
    return float(np.sum(abs(f-g)*np.diff(z)))


def expression(z,method,ep,sham,ids,c):
    n=len(z['ids']);ns=len(ids);mapping=[list(ids).index(i) for i in z['origin_ids']]
    y=z[method];ref=sham[method]
    a=np.stack([np.log(y[:,:n]),np.log(y[:,n:2*n])],axis=-1)
    b=np.stack([np.log(ref[:,:ns]),np.log(ref[:,ns:2*ns])],axis=-1);null=b[:,mapping]
    d0=distance(null[-1],b[-1]);d1=distance(a[-1],b[-1]);late=z['times']>=z['times'][-1]-c['late_window']-1e-9
    rms=np.sqrt(np.mean((a-null)**2,axis=(1,2)));drift=float(np.max(abs(a[late]-a[-1])))
    return dict(null_distance=d0,final_distance=d1,distance_reduction=d0-d1,
                marginal_reductions=[marginal(null[-1,:,j],b[-1,:,j])-marginal(a[-1,:,j],b[-1,:,j]) for j in range(2)],
                final_cell_rms=float(rms[-1]),peak_cell_rms=float(rms.max()),late_drift_log=drift,
                stationary=bool(ep['residual']<c['limits']['residual'] and ep['growth']<c['limits']['growth'] and drift<c['continuous_limits']['late_drift']))


def check_measures(actual,recorded):
    for name,value in actual.items():
        if name=='stationary':assert value==recorded[name]
        else:np.testing.assert_allclose(value,recorded[name],rtol=1e-8,atol=1e-9,err_msg=name)


def decision(values,qualified,c):
    reductions=[v['distance_reduction'] for v in values];guard=c['continuous_limits']['effect_guard']
    if not qualified:label='numerically_excluded'
    elif not all(v['stationary'] for v in values):label='unsettled'
    elif min(reductions)>guard:label='closer'
    elif max(reductions)<-guard:label='farther'
    else:label='small_or_uncertain'
    return dict(classification=label,reduction_range=[min(reductions),max(reductions)])


def field_measures(y,z,c):
    n=len(z['ids']);E=z['extracellular_capacities'];m=len(E);sites=z['cell_sites'];N,G,F=y[:n],y[n:2*n],y[2*n:]
    R=np.eye(m)[sites];S=F[sites];D=z['extracellular_delta'];length=float(z['length_squared'])
    u=S*G/c['K']**2;a=-2*c['alpha']*u/(1+u*u)**2/c['K']**2
    rhs=np.r_[c['alpha']/(1+u*u)-N,(S/(1+N*N)-G)/c['tau_g'],(R.T@N-F+length*(D@F))/c['tau_f']]
    I=np.eye(n)
    J=np.block([[-I,np.diag(a*S),np.diag(a*G)@R],
                [np.diag(-2*S*N/(1+N*N)**2/c['tau_g']),-I/c['tau_g'],np.diag(1/(1+N*N)/c['tau_g'])@R],
                [R.T/c['tau_f'],np.zeros((m,n)),(-np.eye(m)+length*D)/c['tau_f']]])
    np.testing.assert_allclose(E@rhs[2*n:],(E[sites]@N-E@F)/c['tau_f'],atol=1e-10,rtol=1e-10)
    return dict(residual=float(np.max(abs(rhs))),growth=float(np.linalg.eigvals(J).real.max()))


max_solver=0.;max_clock=0.;max_replay=0.;max_amount=0.;checked=0;failed=[];hashes={};panels=[];parent_panels=[];differences=[];new_lookup={}
for family in summary['results']:
    job=next(j for j in p['jobs'] if j['key']==family['key']);c=dict(base,**job['overrides']);folder=root/job['key'];source=parent/job['key']
    old=json.loads((source/'result.json').read_text());ids=np.array(job['sources']['fine']['ids']);ns=len(ids)
    forms={clock:dict(np.load(source/f'formation_{clock}.npz')) for clock in ['coarse','fine']}
    shams={(stage,clock):dict(np.load(source/stage/f'sham_{clock}.npz')) for stage,info in old['stages'].items()
           if info['eligible'] for clock in ['coarse','fine']}
    parent_measures={}
    for row in family.get('parent_continuous',json.loads((folder/'parent_continuous.json').read_text())):
        z=dict(np.load(source/row['stage']/(row['case']+'.npz')))
        original=next(q for q in old['cases'] if q['stage']==row['stage'] and q['case']==row['case'])
        assert row['numerical_gate']==original['numerical_gate']
        assert row['primary_outcome']==original['outcomes']['Radau']['0.2:0.8']['classification']
        measures={method:expression(z,method,original['endpoints'][method],shams[(row['stage'],row['clock'])],ids,c) for method in ['Radau','BDF']}
        for method in measures:check_measures(measures[method],row['continuous'][method])
        parent_measures[(row['stage'],row['case'])]=dict(row,continuous=measures)
    for row in parent_measures.values():
        if row['clock']!='fine':continue
        other=parent_measures[(row['stage'],row['case'].replace('fine','coarse'))]
        d=decision([v['continuous'][m] for v in [other,row] for m in ['Radau','BDF']],row['numerical_gate']['passed'],c)
        assert d['classification']==row['continuous_decision']['classification']
        np.testing.assert_allclose(d['reduction_range'],row['continuous_decision']['reduction_range'],atol=1e-9)
        parent_panels.append(dict(key=job['key'],history=job['history'],mode=job['mode'],**row))
    # Check every new file, including the no-vacancy replay.
    for path in sorted(folder.rglob('*.npz')):
        z=dict(np.load(path));meta=json.loads(path.with_suffix('.json').read_text());h=sha(path)
        assert h==meta['arrays_sha256'];hashes[str(path)]=h;checked+=1
        if path.name!='deletion_replay.npz':assert meta==next(row for row in family['cases'] if row['path']==str(path.relative_to(folder)))
        n=len(z['ids']);E=z['extracellular_capacities'];g=z['extracellular_conductance'];D=(g-np.diag(g.sum(1)))/E[:,None]
        np.testing.assert_allclose(g,g.T,atol=1e-12);assert np.all(g>=0)
        np.testing.assert_allclose(z['extracellular_delta'],D,atol=1e-12)
        np.testing.assert_allclose(D@np.ones(len(E)),0,atol=1e-12);np.testing.assert_allclose(E@D,0,atol=1e-12)
        np.testing.assert_allclose(E,z['extracellular_volumes'],atol=1e-13)
        assert float(z['length_squared'])==c['length_squared_by_mode'][job['mode']]
        assert float(z['tau_g'])==c['tau_g'] and float(z['tau_f'])==c['tau_f']
        for method in ['Radau','BDF']:
            assert np.isfinite(z[method]).all() and np.all(z[method][1:]>0) and np.all(z[method][0,:2*n]>0) and np.all(z[method][0,2*n:]>=0)
            np.testing.assert_array_equal(z[method][0],z['initial'])
            ep=field_measures(z[method][-1],z,c)
            for name,value in ep.items():np.testing.assert_allclose(value,meta['endpoints'][method][name],atol=1e-9,rtol=1e-7)
        err=logerr(z['Radau'],z['BDF']);assert abs(err-meta['solver_log'])<1e-13;max_solver=max(max_solver,err)
        if err>=c['limits']['solver_log']:failed.append(dict(path=str(path),kind='solver',error=err))
        if path.name=='deletion_replay.npz':
            first=job['removals'][0];orig=dict(np.load(source/first['stage']/(first['case']+'.npz')))
            rr=max(logerr(z[method],orig[method]) for method in ['Radau','BDF']);max_replay=max(max_replay,rr)
            np.testing.assert_allclose(z['initial'],orig['initial'],atol=0,rtol=0)
            assert abs(rr-meta['replay_gate']['old_path_log'])<1e-13
            assert meta['replay_gate']['passed']==bool(rr<c['limits']['solver_log'])
            if not meta['replay_gate']['passed']:failed.append(dict(path=str(path),kind='replay',error=rr))
            continue
        stage,clock=meta['stage'],meta['clock'];row=job['sources'][clock];v=np.array(row['volumes']);original_g=v[:,None]*np.array(row['delta']);np.fill_diagonal(original_g,0);original_g=(original_g+original_g.T)/2
        index=int(np.flatnonzero(forms[clock]['times']==old['stages'][stage]['time'])[0]);state=forms[clock]['Radau'][index].reshape(3,ns)
        removed=[list(ids).index(i) for i in meta['selected']];keep=[i for i in range(ns) if i not in removed];F=state[2].copy()
        if meta['arm']=='cleared':F[removed]=0
        np.testing.assert_array_equal(z['initial'],np.r_[state[0,keep],state[1,keep],F])
        np.testing.assert_array_equal(z['cell_sites'],keep);np.testing.assert_array_equal(z['ids'],ids[keep]);np.testing.assert_array_equal(z['origin_ids'],ids[keep])
        np.testing.assert_array_equal(z['extracellular_ids'],ids);np.testing.assert_array_equal(z['added'],np.zeros(n,bool))
        np.testing.assert_allclose(E,c['extracellular_volume_fraction']*v,atol=1e-13);np.testing.assert_allclose(g,original_g,atol=1e-13)
        gg=original_g[np.ix_(keep,keep)]
        np.testing.assert_allclose(z['delta'],(gg-np.diag(gg.sum(1)))/v[keep,None],atol=1e-13)
        np.testing.assert_array_equal(z['volumes'],v[keep])
        amount=np.r_[state[:2,keep]@v[keep]-state[:2]@v,E@F-E@state[2]]
        expected=np.r_[-state[:2,removed]@v[removed],-E[removed]@state[2,removed] if meta['arm']=='cleared' else 0.]
        np.testing.assert_allclose(amount,expected,atol=1e-11);np.testing.assert_allclose(z['amount_change'],amount,atol=1e-12)
        np.testing.assert_allclose(z['expected_amount_change'],expected,atol=1e-12);max_amount=max(max_amount,float(np.max(abs(amount-expected))))
        audited_continuous={}
        for method in ['Radau','BDF']:
            measured=expression(z,method,meta['endpoints'][method],shams[(stage,clock)],ids,c)
            check_measures(measured,meta['continuous'][method])
            audited_continuous[method]=measured
            late=z['times']>=c['duration']-c['late_window']-1e-9
            for band in c['thresholds']:
                r=labels(z[method],n,band);ref=labels(shams[(stage,'fine')]['Radau'][-1],ns,band);null=ref[keep]
                p0=float(np.mean(ref==1));pn=float(np.mean(null==1));pf=float(np.mean(r[-1]==1));e0=abs(pn-p0);ef=abs(pf-p0);best=float(np.min(abs(np.arange(n+1)/n-p0)))
                ep=meta['endpoints'][method];ok=ep['residual']<c['limits']['residual'] and ep['growth']<c['limits']['growth']
                ok &= bool(np.all(r[late]!=0) and np.all(r[late]==r[-1]) and np.all(ref!=0))
                if not ok:label='unresolved'
                elif e0<=best+1e-12:label='preserved' if ef<=best+1e-12 else 'drifted'
                elif ef<=best+1e-12:label='restored'
                elif ef<e0-1e-12:label='partially_improved'
                elif ef>e0+1e-12:label='worsened'
                else:label='unchanged'
                recorded=meta['outcomes'][method][':'.join(f'{b:g}' for b in band)]
                assert recorded['classification']==label and recorded['final_labels']==r[-1].tolist()
                assert recorded['null_fraction']==pn and recorded['final_error']==ef
                pr=progenitors(state.ravel(),ns)[keep];changed=r[-1]!=null
                for group,mask in [('original_progenitors',pr),('other_originals',~pr),('added',np.zeros(n,bool))]:
                    assert recorded[group+'_changed_vs_sham']==int(np.sum(mask&changed))
        meta['audited_continuous']=audited_continuous
        new_lookup[(job['key'],stage,meta['source_case'],meta['arm'],clock)]=(meta,z)
    assert len(family['cases'])==4*len(job['removals']) or not family['passed']
    for case in job['removals']:
        stage=case['stage'];name=case['case']
        if (job['key'],stage,name,'retained','fine') not in new_lookup:continue
        for arm in ['retained','cleared']:
            pair=[new_lookup[(job['key'],stage,name,arm,clock)] for clock in ['coarse','fine']]
            err=logerr(pair[0][1]['Radau'],pair[1][1]['Radau']);max_clock=max(max_clock,err)
            sig=[(m['outcomes'][method]['0.2:0.8']['classification'],tuple(m['outcomes'][method]['0.2:0.8']['final_labels'])) for m,z in pair for method in ['Radau','BDF']]
            solver=max(m['solver_log'] for m,z in pair);agree=len(set(sig))==1
            passed=err<c['limits']['clock_log'] and solver<c['limits']['solver_log'] and agree
            meta=pair[1][0];gate=meta['numerical_gate']
            assert abs(err-gate['clock_log'])<1e-13 and agree==gate['outcomes_agree'] and passed==gate['passed']
            d=decision([m['audited_continuous'][method] for m,z in pair for method in ['Radau','BDF']],passed,c)
            assert d['classification']==meta['continuous_decision']['classification']
            np.testing.assert_allclose(d['reduction_range'],meta['continuous_decision']['reduction_range'],atol=1e-9)
            if not passed:failed.append(dict(key=job['key'],stage=stage,case=name,arm=arm,kind='paired_gate',**gate))
            panels.append(dict(key=job['key'],history=job['history'],mode=job['mode'],stage=stage,case=name,arm=arm,
                         pair_class=meta['pair_class'],selected=meta['selected'],qualified=passed,
                         primary=meta['outcomes']['Radau']['0.2:0.8']['classification'],
                         threshold_outcomes={b:o['classification'] for b,o in meta['outcomes']['Radau'].items()},
                         continuous_decision=d,continuous=meta['continuous']['Radau']))
        ends=[];peaks=[]
        for clock in ['coarse','fine']:
            a,za=new_lookup[(job['key'],stage,name,'retained',clock)];b,zb=new_lookup[(job['key'],stage,name,'cleared',clock)];n=len(za['ids'])
            for method in ['Radau','BDF']:
                ends.append(logerr(za[method][-1,:2*n],zb[method][-1,:2*n]));peaks.append(logerr(za[method][:,:2*n],zb[method][:,:2*n]))
        d=next(d for d in family['arm_differences'] if d['stage']==stage and d['source_case']==name)
        np.testing.assert_allclose(ends and [min(ends),max(ends)],d['endpoint_log_range'],atol=1e-13)
        np.testing.assert_allclose([min(peaks),max(peaks)],d['peak_log_range'],atol=1e-13)
        rows=[new_lookup[(job['key'],stage,name,arm,clock)][0] for arm in ['retained','cleared'] for clock in ['coarse','fine']]
        ok=all(r['numerical_gate']['passed'] for r in rows);settled=all(r['continuous'][method]['stationary'] for r in rows for method in ['Radau','BDF'])
        assert d['qualified']==ok and d['stationary']==settled
        assert d['distinct_settled_endpoints']==bool(ok and settled and min(ends)>c['continuous_limits']['endpoint_difference'])
        differences.append(dict(key=job['key'],history=job['history'],**d))
    # Free trajectories after each family; summary measurements remain compact.
    new_lookup={}

result=dict(saved_data_consistent=True,all_numerical_gates_passed=bool(summary['passed'] and not failed),
            reviewed_utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=sha(root/'protocol.json'),
            summary_sha256=sha(root/'summary.json'),review_source_sha256=sha(__file__),
            independent_histories=[1101,1102,1103],new_histories=0,saved_paths=checked,
            solver_log_max=max_solver,source_clock_log_max=max_clock,replay_log_max=max_replay,
            intervention_amount_error_max=max_amount,transport_linear_programs=lp_count,lp_mass_residual_max=max_lp_residual,
            failed_gates=failed,new_panels=panels,parent_panels=parent_panels,arm_differences=differences,arrays_sha256=hashes)
Path(__file__).with_name('review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['new_panels','parent_panels','arm_differences','arrays_sha256']},indent=2))
