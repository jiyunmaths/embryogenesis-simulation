"""Independent saved-data reconstruction; no simulation package imports."""
from collections import Counter
from datetime import datetime,timezone
import hashlib,json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,linprog
from scipy.spatial.distance import cdist

root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/clearance-split')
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
    if 'cell_uptake_capacity' in z:
        bulk=float(z['extracellular_bulk_decay']);U=z['cell_uptake_capacity']
        loss=bulk*E.copy();loss[sites]+=U;decay=loss/E
        np.testing.assert_allclose(z['effective_clearance_rate'],decay,atol=1e-14)
    else:decay=z.get('extracellular_decay',np.ones(m))
    u=S*G/c['K']**2;a=-2*c['alpha']*u/(1+u*u)**2/c['K']**2
    rhs=np.r_[c['alpha']/(1+u*u)-N,(S/(1+N*N)-G)/c['tau_g'],(R.T@N-decay*F+length*(D@F))/c['tau_f']]
    I=np.eye(n)
    J=np.block([[-I,np.diag(a*S),np.diag(a*G)@R],
                [np.diag(-2*S*N/(1+N*N)**2/c['tau_g']),-I/c['tau_g'],np.diag(1/(1+N*N)/c['tau_g'])@R],
                [R.T/c['tau_f'],np.zeros((m,n)),(-np.diag(decay)+length*D)/c['tau_f']]])
    np.testing.assert_allclose(E@rhs[2*n:],(E[sites]@N-(E*decay)@F)/c['tau_f'],atol=1e-10,rtol=1e-10)
    if 'cell_uptake_capacity' in z:
        np.testing.assert_allclose(E@rhs[2*n:],(E[sites]@N-bulk*(E@F)-U@F[sites])/c['tau_f'],atol=1e-10,rtol=1e-10)
    return dict(residual=float(np.max(abs(rhs))),growth=float(np.linalg.eigvals(J).real.max()))


retained=Path(base['retained_reference']);mechanism=Path(base['additional_references'][0]['root'])
assert [j['history'] for j in p['jobs']]==[1101,1102,1103]
assert all(j['mode']=='extended' and j['overrides']==dict(tau_g=.1,tau_f=.1) and len(j['removals'])==12 for j in p['jobs'])
assert base['arms']==['bulk_025','bulk_050','bulk_075']
max_solver=0.;max_clock=0.;max_replay=0.;max_amount=0.;checked=0;failed=[];hashes={};panels=[];lookup={};replays=[]
for family in summary['results']:
    job=next(j for j in p['jobs'] if j['key']==family['key']);c=dict(base,**job['overrides']);folder=root/job['key'];source=parent/job['key']
    assert json.loads((folder/'result.json').read_text())==family
    old=json.loads((source/'result.json').read_text());ids=np.array(job['sources']['fine']['ids']);ns=len(ids)
    forms={clock:dict(np.load(source/f'formation_{clock}.npz')) for clock in ['coarse','fine']}
    shams={clock:dict(np.load(source/'mature'/f'sham_{clock}.npz')) for clock in ['coarse','fine']}
    for path in sorted(folder.rglob('*.npz')):
        z=dict(np.load(path));meta=json.loads(path.with_suffix('.json').read_text());h=sha(path)
        assert h==meta['arrays_sha256'];hashes[str(path)]=h;checked+=1
        replay=path.name=='deletion_replay.npz' or path.name.startswith('replay_')
        if not replay:assert meta==next(row for row in family['cases'] if row['path']==str(path.relative_to(folder)))
        n=len(z['ids']);E=z['extracellular_capacities'];g=z['extracellular_conductance'];D=(g-np.diag(g.sum(1)))/E[:,None]
        np.testing.assert_allclose(g,g.T,atol=1e-12);assert np.all(g>=0) and np.all(E>0)
        np.testing.assert_allclose(z['extracellular_delta'],D,atol=1e-12)
        np.testing.assert_allclose(D@np.ones(len(E)),0,atol=1e-12);np.testing.assert_allclose(E@D,0,atol=1e-12)
        np.testing.assert_allclose(E,z['extracellular_volumes'],atol=1e-13)
        assert float(z['length_squared'])==c['length_squared_by_mode'][job['mode']]
        assert float(z['tau_g'])==c['tau_g'] and float(z['tau_f'])==c['tau_f']
        np.testing.assert_allclose(z['times'],np.linspace(0,c['duration'],int(c['duration']/c['interval'])+1),atol=0,rtol=0)
        for method in ['Radau','BDF']:
            assert np.isfinite(z[method]).all() and np.all(z[method]>0)
            np.testing.assert_array_equal(z[method][0],z['initial'])
            ep=field_measures(z[method][-1],z,c)
            for name,value in ep.items():np.testing.assert_allclose(value,meta['endpoints'][method][name],atol=1e-9,rtol=1e-7)
        err=logerr(z['Radau'],z['BDF']);assert abs(err-meta['solver_log'])<1e-13;max_solver=max(max_solver,err)
        if err>=c['limits']['solver_log']:failed.append(dict(path=str(path),kind='solver',error=err))
        if replay:
            first=job['removals'][0]
            if path.name=='deletion_replay.npz':prior=source/first['stage']/(first['case']+'.npz')
            else:
                arm=path.stem.removeprefix('replay_');control=next(r for r in c['arm_replays'] if r['arm']==arm)
                prior=Path(control['root'])/job['key']/(first['stage']+'_'+first['case'].split('_')[0])/(control['reference_arm']+'_fine.npz')
                assert str(prior)==meta['reference_path'] and meta['source_case']==first
                theta=c['clearance_fractions'][arm];assert float(z['extracellular_bulk_decay'])==theta
                np.testing.assert_allclose(z['cell_uptake_capacity'],(1-theta)*E[z['cell_sites']],atol=0,rtol=0)
            assert sha(prior)==p['input_sha256'][str(prior)]
            orig=dict(np.load(prior));rr=max(logerr(z[method],orig[method]) for method in ['Radau','BDF']);max_replay=max(max_replay,rr)
            np.testing.assert_array_equal(z['initial'],orig['initial']);assert abs(rr-meta['replay_gate']['old_path_log'])<1e-13
            assert meta['replay_gate']['passed']==bool(rr<c['limits']['solver_log'])
            if not meta['replay_gate']['passed']:failed.append(dict(path=str(path),kind='replay',error=rr))
            replays.append(dict(key=job['key'],name=path.stem,error=rr));continue
        stage,clock=meta['stage'],meta['clock'];assert stage=='mature'
        row=job['sources'][clock];v=np.array(row['volumes']);original_g=v[:,None]*np.array(row['delta']);np.fill_diagonal(original_g,0);original_g=(original_g+original_g.T)/2
        index=int(np.flatnonzero(forms[clock]['times']==old['stages'][stage]['time'])[0]);state=forms[clock]['Radau'][index].reshape(3,ns)
        removed=[list(ids).index(i) for i in meta['selected']];keep=[i for i in range(ns) if i not in removed]
        np.testing.assert_array_equal(z['ids'],ids[keep]);np.testing.assert_array_equal(z['origin_ids'],ids[keep]);np.testing.assert_array_equal(z['volumes'],v[keep])
        np.testing.assert_array_equal(z['added'],np.zeros(n,bool));np.testing.assert_array_equal(z['cell_sites'],keep)
        np.testing.assert_array_equal(z['extracellular_ids'],ids)
        prior=retained/job['key']/(stage+'_'+meta['source_case'].split('_')[0])/('retained_'+clock+'.npz')
        assert sha(prior)==p['input_sha256'][str(prior)];prior_retained=dict(np.load(prior))
        fullE=c['extracellular_volume_fraction']*v
        np.testing.assert_array_equal(z['initial'],prior_retained['initial'])
        np.testing.assert_array_equal(z['initial'],np.r_[state[0,keep],state[1,keep],state[2]])
        np.testing.assert_allclose(E,fullE,atol=1e-13);np.testing.assert_allclose(g,original_g,atol=1e-13)
        theta=c['clearance_fractions'][meta['arm']];assert float(z['extracellular_bulk_decay'])==theta
        np.testing.assert_allclose(z['cell_uptake_capacity'],(1-theta)*fullE[keep],atol=0,rtol=0)
        effective=np.full(ns,theta);effective[keep]=1
        np.testing.assert_allclose(z['effective_clearance_rate'],effective,atol=1e-14)
        gg=original_g[np.ix_(keep,keep)]
        np.testing.assert_allclose(z['delta'],(gg-np.diag(gg.sum(1)))/v[keep,None],atol=1e-13)
        amount=np.r_[state[:2,keep]@v[keep]-state[:2]@v,E@state[2]-fullE@state[2]]
        expected=np.r_[-state[:2,removed]@v[removed],0.]
        np.testing.assert_allclose(amount,expected,atol=1e-11);np.testing.assert_allclose(z['amount_change'],amount,atol=1e-12)
        np.testing.assert_allclose(z['expected_amount_change'],expected,atol=1e-12);max_amount=max(max_amount,float(np.max(abs(amount-expected))))
        measured={}
        for method in ['Radau','BDF']:
            measured[method]=expression(z,method,meta['endpoints'][method],shams[clock],ids,c)
            check_measures(measured[method],meta['continuous'][method])
            late=z['times']>=c['duration']-c['late_window']-1e-9
            for band in c['thresholds']:
                r=labels(z[method],n,band);ref=labels(shams['fine']['Radau'][-1],ns,band);null=ref[keep]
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
        meta['audited_continuous']=measured
        lookup[(job['key'],meta['source_case'],meta['arm'],clock)]=(meta,z)
    assert len(family['cases'])==6*len(job['removals'])
    for case in job['removals']:
        name=case['case']
        for arm in base['arms']:
            pair=[lookup[(job['key'],name,arm,clock)] for clock in ['coarse','fine']]
            err=logerr(pair[0][1]['Radau'],pair[1][1]['Radau']);max_clock=max(max_clock,err)
            sig=[(m['outcomes'][method]['0.2:0.8']['classification'],tuple(m['outcomes'][method]['0.2:0.8']['final_labels'])) for m,z in pair for method in ['Radau','BDF']]
            solver=max(m['solver_log'] for m,z in pair);agree=len(set(sig))==1
            passed=err<c['limits']['clock_log'] and solver<c['limits']['solver_log'] and agree
            meta=pair[1][0];gate=meta['numerical_gate']
            assert abs(err-gate['clock_log'])<1e-13 and agree==gate['outcomes_agree'] and passed==gate['passed']
            d=decision([m['audited_continuous'][method] for m,z in pair for method in ['Radau','BDF']],passed,c)
            assert d['classification']==meta['continuous_decision']['classification']
            np.testing.assert_allclose(d['reduction_range'],meta['continuous_decision']['reduction_range'],atol=1e-9)
            if not passed:failed.append(dict(key=job['key'],case=name,arm=arm,kind='paired_gate',**gate))
            panels.append(dict(key=job['key'],history=job['history'],case=name,arm=arm,theta=c['clearance_fractions'][arm],
                pair_class=meta['pair_class'],selected=meta['selected'],qualified=passed,
                primary=meta['outcomes']['Radau']['0.2:0.8']['classification'],
                thresholds_agree_across_repeats=all(len({(r['outcomes'][method][b]['classification'],tuple(r['outcomes'][method][b]['final_labels'])) for r,z in pair for method in ['Radau','BDF']})==1 for b in meta['outcomes']['Radau']),
                threshold_outcomes={b:o['classification'] for b,o in meta['outcomes']['Radau'].items()},
                continuous_decision=d,continuous=meta['continuous']['Radau']))
    lookup={}

# Reuse the audited extreme cases, without silently re-scoring old exclusions.
extreme=[]
for root0,assessment_path,kind in [(mechanism,base['additional_references'][0]['assessment'],'zero'),(retained,base['retained_assessment'],'one')]:
    a=json.loads(Path(assessment_path).read_text());prior=json.loads(Path(a['review_path']).read_text())
    assert sha(a['review_path'])==p['input_sha256'][a['review_path']]
    values=prior['panels'] if kind=='zero' else prior['new_panels']
    for q in values:
        if q['key'] not in {j['key'] for j in p['jobs']}:continue
        if kind=='zero' and q['arm']!='no_vacant_decay':continue
        if kind=='one' and (q['arm']!='retained' or q['stage']!='mature'):continue
        assert q['qualified']
        extreme.append(dict(key=q['key'],history=q['history'],case=q['case'],theta=0. if kind=='zero' else 1.,
            pair_class=q['pair_class'],selected=q['selected'],qualified=True,primary=q['primary'],
            threshold_outcomes=q['threshold_outcomes'],continuous_decision=q['continuous_decision'],continuous=q['continuous'],source='reused_reviewed_extreme'))
assert len(extreme)==72 and checked==225 and len(replays)==9 and len(panels)==108
result=dict(saved_data_consistent=True,all_numerical_gates_passed=bool(summary['passed'] and not failed),
    reviewed_utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),
    review_source_sha256=sha(__file__),independent_histories=[1101,1102,1103],new_histories=0,saved_paths=checked,
    solver_log_max=max_solver,source_clock_log_max=max_clock,replay_log_max=max_replay,intervention_amount_error_max=max_amount,
    transport_linear_programs=lp_count,lp_mass_residual_max=max_lp_residual,failed_gates=failed,
    panels=panels,extreme_panels=extreme,replays=replays,arrays_sha256=hashes)
Path(__file__).with_name('review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['panels','extreme_panels','replays','arrays_sha256']},indent=2))
