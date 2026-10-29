"""Saved-data audit; imports no embryo implementation or outcome functions."""
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


root = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/population-regulation')
p = json.loads((root/'protocol.json').read_text())
s = json.loads((root/'summary.json').read_text())
c = p['config']
assert sha(root/'protocol.json') == s['protocol_sha256']
for group in ['source_sha256','input_sha256']:
    for path,digest in p[group].items():
        assert sha(path) == digest, path


def role(a,center,band):
    x = np.log(a)-center
    return (x > band).astype(int)-(x < -band).astype(int)


def endpoint(y,d,rho):
    n=len(d); a,b=y[:n],y[n:]; h=1+c['kappa']*a*a
    f=np.r_[rho+a*a/(b*h)-a+c['da']*(d@a), c['beta']*(a*a-b)+c['db']*(d@b)]
    J=np.block([[np.diag(2*a/(b*h*h)-1)+c['da']*d,np.diag(-a*a/(b*b*h))],
                [np.diag(2*c['beta']*a),-c['beta']*np.eye(n)+c['db']*d]])
    return float(np.max(abs(f))),float(np.linalg.eigvals(J).real.max()),float(np.std(np.log(a)))


counts=[]; recoveries=[]; unresolved=[]; hashes={}; max_solver=0.;max_clock=0.;max_amount=0.;components=set()
checked=0; threshold_disagreements=0; all_passed=True
for family in s['results']:
    job=next(j for j in p['jobs'] if j['key']==family['key'])
    folder=root/job['key']; rho=job['rho']; originals=np.array(job['sources']['fine']['ids'])
    base={clock:dict(np.load(folder/f'baseline_{clock}.npz')) for clock in ['coarse','fine']}
    reference=base['fine']['Radau'][-1]; center=np.log(reference[:16]).mean()
    assert center == family['baseline']['center'] and family['baseline']['passed']
    for clock,b in base.items():
        hashes[str(folder/f'baseline_{clock}.npz')]=sha(folder/f'baseline_{clock}.npz')
        np.testing.assert_array_equal(b['Radau'][0],np.array(job['sources'][clock]['chemistry']).ravel())
        for method in ['Radau','BDF']:
            res,growth,contrast=endpoint(b[method][-1],b['delta'],rho)
            assert res<c['limits']['residual'] and growth<c['limits']['growth'] and contrast>c['limits']['contrast']
            for band in c['deadbands']:
                assert np.array_equal(role(b[method][-1,:16],center,band),role(reference[:16],center,band))
                assert np.all(role(reference[:16],center,band)!=0)
        error=float(np.max(abs(np.log(b['Radau']/b['BDF']))))
        assert error<c['limits']['solver_log'];max_solver=max(max_solver,error)
    baseline_clock=float(np.max(abs(np.log(base['coarse']['Radau']/base['fine']['Radau']))))
    assert baseline_clock<c['limits']['clock_log'];max_clock=max(max_clock,baseline_clock)
    paths_by_case={}
    for record in family['cases']:
        path=folder/(record['case']+'.npz'); hashes[str(path)]=sha(path)
        assert hashes[str(path)]==record['arrays_sha256']
        assert json.loads((folder/(record['case']+'.json')).read_text()) == record
        z=dict(np.load(path)); n=len(z['ids']); d=z['delta'];v=z['volumes']
        clock=record['clock']; original_y=base[clock]['Radau'][-1].reshape(2,16)
        original_v=np.array(job['sources'][clock]['volumes'])
        original_g=original_v[:,None]*np.array(job['sources'][clock]['delta'])
        np.fill_diagonal(original_g,0);original_g=(original_g+original_g.T)/2
        selected=[int(np.flatnonzero(originals==i)[0]) for i in record['selected']]
        if record['operation']=='remove':
            index=[i for i in range(16) if i not in selected]
            expected_g=original_g[np.ix_(index,index)]; expected_y=original_y[:,index]
            expected_v=original_v[index];expected_amount=-original_y[:,selected]@original_v[selected]
            expected_ids=originals[index]; expected_origins=expected_ids; added=np.zeros(n,bool)
        elif record['operation']=='add':
            expected_g=np.block([[original_g,original_g[:,selected]],
                                  [original_g[selected,:],np.zeros((2,2))]])
            expected_y=original_y[:,list(range(16))+selected]
            expected_v=original_v[list(range(16))+selected]
            expected_amount=original_y[:,selected]@original_v[selected]
            expected_ids=np.r_[originals,[originals.max()+1,originals.max()+2]]
            expected_origins=np.r_[originals,originals[selected]];added=np.r_[np.zeros(16,bool),[True,True]]
        else:
            expected_g=original_g;expected_y=original_y;expected_v=original_v;expected_amount=np.zeros(2)
            expected_ids=expected_origins=originals;added=np.zeros(n,bool)
        np.testing.assert_array_equal(z['initial'],expected_y.ravel())
        np.testing.assert_array_equal(z['ids'],expected_ids)
        np.testing.assert_array_equal(z['origin_ids'],expected_origins)
        np.testing.assert_array_equal(z['added'],added)
        np.testing.assert_array_equal(v,expected_v)
        np.testing.assert_allclose(d,(expected_g-np.diag(expected_g.sum(1)))/v[:,None],atol=1e-13,rtol=1e-13)
        assert np.max(abs(d.sum(1)))<1e-10 and np.max(abs(v@d))<1e-10
        amount=expected_y@v-original_y@original_v
        np.testing.assert_allclose(amount,expected_amount,atol=1e-12,rtol=1e-12)
        max_amount=max(max_amount,float(np.max(abs(amount-expected_amount))))
        np.testing.assert_array_equal(z['reference'],reference);assert z['center']==center
        for method in ['Radau','BDF']:
            y=z[method]; assert np.all(y>0) and np.isfinite(y).all()
            np.testing.assert_array_equal(y[0],z['initial'])
            res,growth,contrast=endpoint(y[-1],d,rho)
            e=record['endpoints'][method]
            np.testing.assert_allclose([res,growth,contrast],[e['residual'],e['growth'],e['log_contrast']],atol=1e-10,rtol=1e-8)
            for band in c['deadbands']:
                r=role(y[:,:n],center,band); late=z['times']>=c['duration']-c['late_window']-1e-9
                target=role(reference[:16],center,band);p0=np.mean(target==1)
                initial_error=abs(np.mean(r[0]==1)-p0);final_error=abs(np.mean(r[-1]==1)-p0)
                best=min(abs(np.arange(n+1)/n-p0))
                usable=res<c['limits']['residual'] and growth<c['limits']['growth'] and contrast>c['limits']['contrast']
                usable &= bool(np.all(r[late]==r[-1]) and np.all(r[late]!=0) and np.all(target!=0))
                if not usable: label='unresolved'
                elif initial_error<=best+1e-12: label='preserved' if final_error<=best+1e-12 else 'drifted'
                elif final_error<=best+1e-12: label='restored'
                elif final_error<initial_error-1e-12: label='partially_improved'
                elif final_error>initial_error+1e-12: label='worsened'
                else: label='unchanged'
                reported=record['outcomes'][method][str(band)]
                assert label==reported['classification'] and r[-1].tolist()==reported['final_labels']
                assert initial_error==reported['initial_error'] and final_error==reported['final_error']
                for group,mask in [('original',~added),('added',added)]:
                    assert int(np.sum(mask&(r[0]==-1)&(r[-1]==1)))==reported['low_to_high_'+group]
                    assert int(np.sum(mask&(r[0]==1)&(r[-1]==-1)))==reported['high_to_low_'+group]
        error=float(np.max(abs(np.log(z['Radau']/z['BDF']))))
        assert abs(error-record['solver_log'])<1e-14 and error<c['limits']['solver_log']
        assert record['numerically_passed'] and record['clock_passed'];max_solver=max(max_solver,error)
        paths_by_case[record['case']]=z['Radau'];components.add(record['components']);checked+=1
        primary=record['outcomes']['Radau']['0.1']
        if record['clock']=='fine':
            alternatives=[record['outcomes']['Radau'][str(b)]['classification'] for b in c['deadbands']]
            threshold_disagreements+=int(len(set(alternatives))!=1)
            if primary['classification']=='restored':recoveries.append(record)
            if primary['classification']=='unresolved':unresolved.append(record)
    for record in family['cases']:
        if record['clock']!='coarse':continue
        other=record['case'].replace('coarse','fine')
        error=float(np.max(abs(np.log(paths_by_case[record['case']]/paths_by_case[other]))))
        assert abs(error-record['clock_log_error'])<1e-14 and error<c['limits']['clock_log']
        fine=next(r for r in family['cases'] if r['case']==other)
        a,b=record['outcomes']['Radau']['0.1'],fine['outcomes']['Radau']['0.1']
        assert (a['classification'],a['final_labels'])==(b['classification'],b['final_labels'])
        max_clock=max(max_clock,error)
    for op in ['sham','remove','add']:
        for kind in ['sham','high','low','mixed']:
            rows=[r for r in family['cases'] if r['operation']==op and r['pair_class']==kind and r['clock']=='fine']
            if not rows:continue
            outcomes=[r['outcomes']['Radau']['0.1'] for r in rows]
            counts.append(dict(history=job['history'],rho=rho,operation=op,pair_class=kind,nested_cases=len(rows),
                               classifications=dict(Counter(o['classification'] for o in outcomes)),
                               recovery_fraction=[o['recovery_fraction'] for o in outcomes],
                               initial_fraction=[o['immediate_fraction'] for o in outcomes],
                               final_fraction=[o['final_fraction'] for o in outcomes]))

assert checked==300 and s['passed']
result=dict(saved_data_audit_passed=True,reviewed_utc=datetime.now(timezone.utc).isoformat(),
            protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),
            review_source_sha256=sha(__file__),independent_histories=[1101,1102,1103],new_histories=0,
            checked_intervention_trajectories=checked,checked_baseline_trajectories=12,
            solver_log_max=max_solver,source_clock_log_max=max_clock,amount_accounting_absolute_max=max_amount,
            connected_component_counts=sorted(components),threshold_classification_disagreements=threshold_disagreements,
            counts=counts,restored_cases=recoveries,unresolved_cases=unresolved,arrays_sha256=hashes)
destination=Path(__file__).with_name('review.json');destination.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['arrays_sha256','counts','restored_cases','unresolved_cases']},indent=2))
print('Fine-clock restored cases',len(recoveries),'unresolved',len(unresolved))
