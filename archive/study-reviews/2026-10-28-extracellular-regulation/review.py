"""Reconstruct finite extracellular assays from saved data, without embryo imports."""
from collections import Counter
from datetime import datetime,timezone
import hashlib,json
from itertools import combinations,product
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/extracellular-regulation')
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
p=json.loads((root/'protocol.json').read_text());s=json.loads((root/'summary.json').read_text());c=p['config']
base_config=dict(c)
assert s['protocol_sha256']==sha(root/'protocol.json')
for cat in ['source_sha256','input_sha256']:
    for path,h in p[cat].items():assert sha(path)==h,path
reference=[]
for history in c['histories']:
    job=next(j for j in p['jobs'] if j['history']==history)
    row=job['sources']['fine'];v=np.array(row['volumes']);g=v[:,None]*np.array(row['delta'])
    np.fill_diagonal(g,0);g=(g+g.T)/2;E=c['extracellular_volume_fraction']*v
    ev=np.linalg.eigvalsh((np.diag(g.sum(1))-g)/np.sqrt(E[:,None]*E[None,:]))
    reference.extend(ev[1:].tolist())
np.testing.assert_allclose(np.median(reference),c['reference_eigenvalue'],atol=1e-13)
for mode,q in c['transport_scales'].items():
    assert c['length_squared_by_mode'][mode]==q/c['reference_eigenvalue']
x=brentq(lambda x:c['alpha']/(1+(x*x/(c['K']**2*(1+x*x)))**2)-x,1e-12,c['alpha'])
gs=x/(1+x*x);xm=c['alpha']/(1+(2*c['K'])**-4)


def labels(y,band=(.2,.8)):
    n=y.shape[-1]//3;N=y[...,:n];G=y[...,n:2*n]
    return np.where((N>band[1]*xm)&(G<gs),1,np.where((N<band[0]*xm)&(G>gs),-1,0))


def progenitor(y):
    n=len(y)//3;N,G=y[:n],y[n:2*n]
    return (N>=.2*xm)&(N<=.8*xm)&(G>=.5*gs)


def measures(y,w,fixed,delta,length):
    n=len(y)//3;N,G,F=y.reshape(3,n);S=w@F if len(fixed)==0 else fixed
    z=S*G/c['K']**2
    rhs=np.r_[c['alpha']/(1+z*z)-N,(S/(1+N*N)-G)/c['tau_g'],(N-F+length*(delta@F))/c['tau_f']]
    B=w if len(fixed)==0 else np.zeros_like(w);I=np.eye(n);Z=I*0
    a=-2*c['alpha']*z/(1+z*z)**2/c['K']**2
    J=np.block([[-I,np.diag(a*S),np.diag(a*G)@B],
                [np.diag(-2*S*N/(1+N*N)**2/c['tau_g']),-I/c['tau_g'],np.diag(1/(1+N*N)/c['tau_g'])@B],
                [I/c['tau_f'],Z,(-I+length*delta)/c['tau_f']]])
    return float(abs(rhs).max()),float(np.linalg.eigvals(J).real.max())


hashes={};max_solver=0.;max_clock=0.;max_amount=0.;checked=0
counts=[];challenges=[];formation=[];sensitivity=0;failed=[];unresolved=[];stage_specs=[]
for family in s['results']:
    folder=root/family['key'];job=next(j for j in p['jobs'] if j['key']==family['key'])
    c=dict(base_config,**job['overrides'])
    originals=np.array(job['sources']['fine']['ids'])
    form={clock:dict(np.load(folder/f'formation_{clock}.npz')) for clock in ['coarse','fine']}
    rng=np.random.default_rng(c['seed']+job['history']);noise=rng.normal(size=len(originals));noise-=noise.mean()
    N=c['initial_N']*np.exp(c['initial_noise']*noise);initial=np.r_[N,N/(1+N*N),N]
    for clock,zz in form.items():
        np.testing.assert_array_equal(zz['initial'],initial)
        np.testing.assert_allclose(zz['delta'],job['sources'][clock]['delta'],atol=1e-13)
        np.testing.assert_array_equal(zz['ids'],job['sources'][clock]['ids'])
        np.testing.assert_array_equal(zz['volumes'],job['sources'][clock]['volumes'])
    # Every saved path, including baseline/control copies, is verified directly.
    for path in sorted(folder.rglob('*.npz')):
        z=dict(np.load(path));metadata=json.loads(path.with_suffix('.json').read_text())
        assert sha(path)==metadata['arrays_sha256'];hashes[str(path)]=sha(path);checked+=1
        d=z['delta'];v=z['volumes'];g=v[:,None]*d;np.fill_diagonal(g,0)
        assert np.max(abs(d.sum(1)))<1e-10 and np.max(abs(v@d))<1e-10
        np.testing.assert_allclose(g,g.T,atol=1e-12)
        expected_w=np.eye(len(v))
        np.testing.assert_allclose(z['weights'],expected_w,atol=1e-13)
        E=c['extracellular_volume_fraction']*v
        D=(g-np.diag(g.sum(1)))/E[:,None]
        np.testing.assert_allclose(z['extracellular_capacities'],E,atol=1e-13)
        np.testing.assert_allclose(z['extracellular_volumes'],E,atol=1e-13)
        np.testing.assert_allclose(z['extracellular_delta'],D,atol=1e-13)
        np.testing.assert_allclose(D@np.ones(len(E)),0,atol=1e-12)
        np.testing.assert_allclose(E@D,0,atol=1e-12)
        length=0. if path.name.startswith('autocrine') else c['length_squared_by_mode'][job['mode']]
        assert float(z['length_squared'])==length
        assert float(z['tau_g'])==c['tau_g'] and float(z['tau_f'])==c['tau_f']
        assert len(z['fixed_signal'])==0
        for method in ['Radau','BDF']:
            assert np.isfinite(z[method]).all() and np.all(z[method]>0)
            np.testing.assert_array_equal(z[method][0],z['initial'])
            rr,gr=measures(z[method][-1],z['weights'],z['fixed_signal'],D,length)
            reported=metadata['endpoints'][method]
            np.testing.assert_allclose([rr,gr],[reported['residual'],reported['growth']],rtol=1e-7,atol=1e-10)
        err=float(np.max(abs(np.log(z['Radau']/z['BDF']))))
        assert abs(err-metadata['solver_log'])<1e-13;max_solver=max(max_solver,err)
        if err>=c['limits']['solver_log']:failed.append(dict(path=str(path),kind='solver',error=err))
        if path.stem.endswith('coarse'):
            partner=path.with_name(path.name.replace('coarse','fine'));other=dict(np.load(partner))
            err=float(np.max(abs(np.log(z['Radau']/other['Radau']))));max_clock=max(max_clock,err)
            if err>=c['limits']['clock_log']:failed.append(dict(path=str(path),kind='clock',error=err))
            gate=metadata.get('numerical_gate')
            if path.stem=='formation_coarse':gate=family['formation_gate']
            if path.stem=='autocrine_coarse':gate=family['gates'][1]
            if gate is not None:
                assert abs(gate['clock_log']-err)<1e-13
                solver=max(float(np.max(abs(np.log(zz['Radau']/zz['BDF'])))) for zz in [z,other])
                assert abs(gate['solver_log_max']-solver)<1e-13
                assert gate['passed']==bool(err<c['limits']['clock_log'] and solver<c['limits']['solver_log'] and gate['outcomes_agree'])
                if path.stem in ['formation_coarse','autocrine_coarse']:
                    signatures=[tuple(labels(zz[method][-1])) for zz in [z,other] for method in ['Radau','BDF']]
                    assert gate['outcomes_agree']==(len(set(signatures))==1)
    fine=form['fine'];froles=labels(fine['Radau']);fp=np.array([progenitor(y) for y in fine['Radau']])
    assert fp[0].all()
    eligible=np.flatnonzero((np.sum(froles==1,1)>=2)&(np.sum(froles==-1,1)>=2)&(fp.sum(1)>=2))
    for stage,info in family['stages'].items():
        stage_specs.append(dict(key=job['key'],history=job['history'],mode=job['mode'],stage=stage,**info))
        selection=folder/stage/'selection.json'
        if selection.exists():
            selected=json.loads(selection.read_text());idx=np.flatnonzero(fine['times']==selected['stage_time'])[0]
            rr=froles[idx];hi=sorted(originals[rr==1].tolist());lo=sorted(originals[rr==-1].tolist())
            candidates=dict(high=list(combinations(hi,2)),low=list(combinations(lo,2)),mixed=[tuple(sorted(q)) for q in product(hi,lo)])
            rng=np.random.default_rng(c['seed']+job['history']);pairs=[]
            for kind,pp in candidates.items():
                pp=sorted(set(pp));ii=sorted(rng.choice(len(pp),min(c['pairs_per_class'],len(pp)),replace=False))
                pairs.extend(dict(pair_class=kind,selected=list(pp[i])) for i in ii)
            assert pairs==selected['pairs'] and rr.tolist()==selected['labels']
            assert originals[fp[idx]].tolist()==selected['progenitor_ids']
        if not info['eligible']:continue
        if stage=='early':assert len(eligible) and info['time']==fine['times'][eligible[0]]
    auto=dict(np.load(folder/'autocrine_fine.npz'))
    meta=json.loads((folder/'formation_fine.json').read_text())
    for clock in ['coarse','fine']:
        st=json.loads((folder/f'linear_stability_{clock}.json').read_text())
        zz=form[clock];E=zz['extracellular_capacities'];D=zz['extracellular_delta'];n=len(E)
        symmetric=-D*np.sqrt(E[:,None]/E[None,:]);ev=np.linalg.eigvalsh(symmetric)
        np.testing.assert_allclose(ev,st['laplacian_eigenvalues'],atol=1e-12)
        growth=[];z=x*gs/c['K']**2;a=-2*c['alpha']*z/(1+z*z)**2/c['K']**2
        for value in ev:
            J=np.array([[-1,a*x,a*gs],[-2*x*x/(1+x*x)**2/c['tau_g'],-1/c['tau_g'],1/(1+x*x)/c['tau_g']],
                        [1/c['tau_f'],0,-(1+float(zz['length_squared'])*value)/c['tau_f']]])
            growth.append(float(np.linalg.eigvals(J).real.max()))
        np.testing.assert_allclose(growth,st['modal_growth'],atol=1e-11)
        unif=np.r_[np.full(n,x),np.full(n,gs),np.full(n,x)]
        rr,gr=measures(unif,np.eye(n),[],D,float(zz['length_squared']))
        np.testing.assert_allclose(gr,max(growth),atol=1e-11)
        assert rr<1e-10
    formation.append(dict(key=job['key'],history=job['history'],mode=job['mode'],overrides=job['overrides'],
                          numerical_gate=family['formation_gate'],uniform_growth=meta['uniform_max_growth'],
                          N_high=int(np.sum(froles[-1]==1)),G_high=int(np.sum(froles[-1]==-1)),
                          intermediate=int(np.sum(froles[-1]==0)),autocrine_intermediate=int(np.sum(labels(auto['Radau'][-1])==0)),
                          formation_endpoint=meta['endpoints']['Radau'],N_log_sd=float(np.std(np.log(fine['Radau'][-1,:len(originals)])))))
    lookup={}
    for record in family['cases']:
        stage=record['stage'];path=folder/stage/(record['case']+'.npz');z=dict(np.load(path))
        assert record==json.loads(path.with_suffix('.json').read_text())
        clock=record['clock'];index=int(np.argmin(abs(form[clock]['times']-record['time'])))
        stage_y=form[clock]['Radau'][index].reshape(3,-1)
        row=job['sources'][clock];vol=np.array(row['volumes']);g=vol[:,None]*np.array(row['delta']);np.fill_diagonal(g,0);g=(g+g.T)/2
        sel=[list(originals).index(i) for i in record['selected']]
        if record['operation']=='remove':
            keep=[i for i in range(len(originals)) if i not in sel]
            gg=g[np.ix_(keep,keep)];vv=vol[keep];yy=stage_y[:,keep];orig=originals[keep]
            expected_ids=orig;added=np.zeros(len(keep),bool);expected=-stage_y[:,sel]@vol[sel]
        elif record['operation']=='add':
            keep=list(range(len(originals)))+sel
            gg=np.block([[g,g[:,sel]],[g[sel,:],np.zeros((len(sel),len(sel)))]])
            vv=vol[keep];yy=stage_y[:,keep];orig=originals[keep]
            expected_ids=np.r_[originals,np.arange(originals.max()+1,originals.max()+1+len(sel))]
            added=np.r_[np.zeros(len(originals),bool),np.ones(len(sel),bool)];expected=stage_y[:,sel]@vol[sel]
        else:
            keep=list(range(len(originals)));gg=g;vv=vol;yy=stage_y;orig=originals;expected_ids=orig
            added=np.zeros(len(orig),bool);expected=np.zeros(3)
        np.testing.assert_array_equal(z['initial'],yy.ravel());np.testing.assert_array_equal(z['origin_ids'],orig)
        np.testing.assert_array_equal(z['ids'],expected_ids);np.testing.assert_array_equal(z['added'],added)
        np.testing.assert_allclose(z['delta'],(gg-np.diag(gg.sum(1)))/vv[:,None],atol=1e-13,rtol=1e-13)
        scale=np.array([1.,1.,c['extracellular_volume_fraction']])
        amount=(yy@vv-stage_y@vol)*scale;expected*=scale
        np.testing.assert_allclose(amount,expected,atol=1e-11,rtol=1e-12)
        np.testing.assert_allclose(z['amount_change'],amount,atol=1e-12)
        np.testing.assert_allclose(z['expected_amount_change'],expected,atol=1e-12)
        max_amount=max(max_amount,float(abs(amount-expected).max()))
        sham=dict(np.load(folder/stage/'sham_fine.npz'))['Radau'][-1]
        n=len(orig)
        for method in ['Radau','BDF']:
            y=z[method];late=z['times']>=c['duration']-c['late_window']-1e-9
            for band in c['thresholds']:
                key=':'.join(f'{v:g}' for v in band);r=labels(y,band);ref=labels(sham,band);null=ref[keep]
                p0=float(np.mean(ref==1));pn=float(np.mean(null==1));pf=float(np.mean(r[-1]==1))
                e0,ef=abs(pn-p0),abs(pf-p0);best=min(abs(np.arange(n+1)/n-p0))
                ep=record['endpoints'][method]
                ok=ep['residual']<c['limits']['residual'] and ep['growth']<c['limits']['growth']
                ok &= bool(np.all(r[late]!=0) and np.all(r[late]==r[-1]) and np.all(ref!=0))
                if not ok:decision='unresolved'
                elif e0<=best+1e-12:decision='preserved' if ef<=best+1e-12 else 'drifted'
                elif ef<=best+1e-12:decision='restored'
                elif ef<e0-1e-12:decision='partially_improved'
                elif ef>e0+1e-12:decision='worsened'
                else:decision='unchanged'
                o=record['outcomes'][method][key]
                assert decision==o['classification'] and r[-1].tolist()==o['final_labels']
                assert pn==o['null_fraction'] and p0==o['sham_fraction'] and ef==o['final_error']
                changed=r[-1]!=null;pr=progenitor(stage_y.ravel())[keep]
                for group,mask in [('original_progenitors',(~added)&pr),('other_originals',(~added)&~pr),('added',added)]:
                    assert int(np.sum(changed&mask))==o[group+'_changed_vs_sham']
                    assert int(np.sum(mask&(null==1)&(r[-1]==-1)))==o[group+'_N_to_G']
                    assert int(np.sum(mask&(null==-1)&(r[-1]==1)))==o[group+'_G_to_N']
        primary=record['outcomes']['Radau']['0.2:0.8']
        if clock=='fine':
            if primary['classification']=='unresolved':unresolved.append(dict(key=job['key'],history=job['history'],mode=job['mode'],stage=stage,case=record['case']))
            sensitivity+=int(len(set(o['classification'] for o in record['outcomes']['Radau'].values()))>1)
        lookup[(stage,record['case'])]=record
    for record in family['cases']:
        if record['clock']!='coarse':continue
        other=lookup[(record['stage'],record['case'].replace('coarse','fine'))]
        sig=[(r['outcomes'][m]['0.2:0.8']['classification'],tuple(r['outcomes'][m]['0.2:0.8']['final_labels']))
             for r in [record,other] for m in ['Radau','BDF']]
        agree=len(set(sig))==1
        assert agree==record['numerical_gate']['outcomes_agree']
        if not agree:failed.append(dict(path=record['case'],kind='primary_outcome',family=family['key']))
    for stage in ['early','mature']:
        for op in ['sham','remove','add']:
            for kind in ['sham','high','low','mixed']:
                rows=[r for r in family['cases'] if r['clock']=='fine' and r['stage']==stage and r['operation']==op and r['pair_class']==kind]
                if not rows:continue
                oo=[r['outcomes']['Radau']['0.2:0.8'] for r in rows]
                counts.append(dict(key=job['key'],history=job['history'],mode=job['mode'],stage=stage,operation=op,pair_class=kind,
                    nested_cases=len(rows),classifications=dict(Counter(o['classification'] for o in oo)),
                    qualified_cases=sum(r['numerical_gate']['passed'] for r in rows),
                    qualified_classifications=dict(Counter(r['outcomes']['Radau']['0.2:0.8']['classification'] for r in rows if r['numerical_gate']['passed'])),
                    recovery_fractions=[o['recovery_fraction'] for o in oo],sham_fraction=oo[0]['sham_fraction'],
                    progenitor_changes=[o['original_progenitors_changed_vs_sham'] for o in oo],
                    other_original_changes=[o['other_originals_changed_vs_sham'] for o in oo],
                    added_changes=[o['added_changed_vs_sham'] for o in oo]))
    assert not family['challenge']  # Deliberately outside this registered comparison.

result=dict(saved_data_consistent=True,numerical_gates_passed=bool(s['passed'] and not failed),
            reviewed_utc=datetime.now(timezone.utc).isoformat(),protocol_sha256=sha(root/'protocol.json'),
            summary_sha256=sha(root/'summary.json'),review_source_sha256=sha(__file__),
            independent_histories=[1101,1102,1103],new_histories=0,checked_saved_paths=checked,
            population_paths=sum(len(r['cases']) for r in s['results']),solver_log_max=max_solver,source_clock_log_max=max_clock,
            amount_accounting_absolute_max=max_amount,threshold_classification_disagreements=sensitivity,
            failed_gates=failed,unresolved_fine_cases=unresolved,formation=formation,stages=stage_specs,
            counts=counts,challenges=challenges,arrays_sha256=hashes)
Path(__file__).with_name('review.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['arrays_sha256','counts','formation','stages','challenges','unresolved_fine_cases']},indent=2))
print('Fine-clock unresolved population cases:',len(unresolved))
