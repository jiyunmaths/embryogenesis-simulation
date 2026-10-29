"""Separate rational-root and BDF reconstruction for frozen-assay output.

No import of the production kinetics, roots, integrator, or classifications.
Uses the consumed context constants and registered schedules directly.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def bracketed_roots(c, v, beta, s):
    rho,kap=v['rho'],v['kappa']
    A=1+s*c['da']*c['exit_rate']; B=beta+s*c['db']*c['exit_rate']
    Q=s*c['inhibitor_input']; source=rho+s*c['activator_input']
    upper=(source+B/beta)/A+1
    if s==0:
        a=brentq(lambda a: rho+1/(1+kap*a*a)-a,1e-15,upper,xtol=1e-14)
        return np.array([[a,a*a]])
    def f(a):
        return source-A*a+B*a*a/((beta*a*a+Q)*(1+kap*a*a))
    # Split the rational function at its stationary points. Unlike production,
    # these are roots of the derivative numerator, not of the equilibrium cubic.
    denominator=np.polynomial.polynomial.polymul([Q,0,beta],[1,0,kap])
    coeff=-A*np.polynomial.polynomial.polymul(denominator,denominator)
    coeff=np.pad(coeff,(0,max(0,6-len(coeff))))
    coeff[1]+=2*B*Q; coeff[5]-=2*B*beta*kap
    critical=sorted(z.real for z in np.polynomial.polynomial.polyroots(coeff)
                    if abs(z.imag)<1e-8*max(abs(z.real),1e-10) and 0<z.real<upper)
    boundaries=[0.]+critical+[upper]; roots=[]
    for left,right in zip(boundaries[:-1],boundaries[1:]):
        if f(left)*f(right)<0:
            a=brentq(f,left,right,xtol=1e-20,rtol=1e-13)
            roots.append([a,(beta*a*a+Q)/B])
    return np.array(roots)


def rhs(c,v,beta,s,y):
    a,b=y
    return np.array([v['rho']+a*a/(b*(1+v['kappa']*a*a))-a+s*(c['activator_input']-c['da']*c['exit_rate']*a),
                     beta*(a*a-b)+s*(c['inhibitor_input']-c['db']*c['exit_rate']*b)])


def independent_path(c,v,beta,trial):
    start=np.array(trial['initial']); pieces=[start[None]]
    for seg in trial['segments']:
        duration=seg['duration']
        if not duration:continue
        def fun(t,y):
            s=seg['scale_start']+(seg['scale_end']-seg['scale_start'])*np.clip(t/duration,0,1)
            return rhs(c,v,beta,s,y)
        times=np.linspace(0,duration,seg['samples'])
        sol=solve_ivp(fun,(0,duration),start,t_eval=times,method='BDF',rtol=1e-12,atol=1e-14)
        assert sol.success and np.isfinite(sol.y).all() and np.all(sol.y>0)
        pieces.append(sol.y.T[1:]);start=sol.y[:,-1]
    return np.concatenate(pieces)


def review_context(item):
    folder=Path(item['folder']);assert sha(folder/'result.json')==item['result_sha256']
    result=json.loads((folder/'result.json').read_text())
    assert sha(folder/'paths.npz')==result['paths_sha256']
    meta=result['metadata'];c=meta['context'];v=result['variant'];beta=meta['beta']
    root_error=0.;root_count=0;fold_residual=0.;bdf_error=0.;bdf_count=0
    for row in result['scan']:
        roots=bracketed_roots(c,v,beta,row['scale'])
        saved=np.array([r['state'] for r in row['roots']])
        assert roots.shape==saved.shape,(folder,row['scale'],roots,saved)
        root_error=max(root_error,float(abs(np.log(roots/saved)).max()))
        root_count+=len(roots)
    for fold in result['folds']:
        a,b=fold['state'];s=fold['scale'];h=1+v['kappa']*a*a
        J=np.array([[2*a/(b*h*h)-1-s*c['da']*c['exit_rate'],-a*a/(b*b*h)],
                    [2*beta*a,-beta-s*c['db']*c['exit_rate']]])
        fold_residual=max(fold_residual,float(abs(rhs(c,v,beta,s,[a,b])).max()),float(min(abs(np.linalg.eigvals(J)))))
        counts=[len(bracketed_roots(c,v,beta,s*f)) for f in [.99,1.01]]
        assert counts==fold['root_counts_below_above']
    with np.load(folder/'paths.npz') as paths:
        for trial in result['trials']:
            path=paths[trial['key']]
            assert np.isfinite(path).all() and np.all(path>0)
            assert np.array_equal(path[0],trial['initial'])
            assert np.array_equal(path[-1],trial['endpoint'])
            s=trial['final_scale'];a,b=path[-1];h=1+v['kappa']*a*a
            J=np.array([[2*a/(b*h*h)-1-s*c['da']*c['exit_rate'],-a*a/(b*b*h)],
                        [2*beta*a,-beta-s*c['db']*c['exit_rate']]])
            final_roots=bracketed_roots(c,v,beta,s)
            distances=np.sqrt(np.mean(np.log(path[-1]/final_roots)**2,axis=1))
            nearest=int(np.argmin(distances))
            matched=max(abs(rhs(c,v,beta,s,path[-1])))<1e-6 and max(np.linalg.eigvals(J).real)<-1e-8 and distances[nearest]<1e-4
            label='single' if len(final_roots)==1 else 'low' if nearest==0 else 'high' if nearest==len(final_roots)-1 else 'intermediate'
            assert trial['outcome']==(label if matched else 'unresolved'),(folder,trial['key'])
            # All withdrawal trajectories + the first crossed start in every
            # fine untouched context; selection fixed by metadata, not outcomes.
            selected=trial['assay']=='withdrawal' or (meta['level']=='fine' and meta['arm']=='untouched' and trial['key']=='crossed_0')
            if selected:
                other=independent_path(c,v,beta,trial)
                bdf_error=max(bdf_error,float(abs(np.log(path/other)).max()));bdf_count+=1
    assert root_error<1e-7,(folder,root_error)
    assert fold_residual<1e-7,(folder,fold_residual)
    assert bdf_error<1e-5,(folder,bdf_error)
    return dict(folder=str(folder),roots=root_count,root_error=root_error,fold_residual=fold_residual,bdf_paths=bdf_count,bdf_error=bdf_error)


def review(root,output,workers):
    started=time.monotonic()
    protocol=json.loads((root/'protocol.json').read_text());summary=json.loads((root/'summary.json').read_text())
    assert sha(root/'protocol.json')==summary['protocol_sha256']
    for path,expected in protocol['sha256'].items():assert sha(path)==expected,path
    with ProcessPoolExecutor(workers) as pool:reports=list(pool.map(review_context,summary['results']))
    records=[json.loads((Path(i['folder'])/'result.json').read_text()) for i in summary['results']]
    by_key={(r['metadata']['key'],r['variant']['rho'],r['variant']['kappa']):r for r in records}
    pairs=[];baseline_errors=[];baseline_withdrawal=[]
    old_root=Path('archive/study-runs/2026-10-14-fresh-withdrawal-rate')
    old_assessment=json.loads(Path('docs/fresh_withdrawal_rate_assessment.json').read_text())
    assert old_assessment['scoped_numerical_acceptance']
    assert sha(old_root/'protocol.json')==old_assessment['protocol_sha256']
    assert sha(old_assessment['review_path'])==old_assessment['review_sha256']
    old_review=json.loads(Path(old_assessment['review_path']).read_text())
    assert sha(old_root/'summary.json')==old_review['summary_sha256']
    old=json.loads((old_root/'summary.json').read_text())
    for r in records:
        m=r['metadata'];v=r['variant']
        if v==dict(rho=0.,kappa=0.):
            for trial,prior in zip(r['trials'][:2],m['baseline']['trials']):
                baseline_errors.append(float(abs(np.log(np.array(trial['endpoint'])/prior['endpoint'])).max()))
            if m['branch']=='polarity' and m['arm']=='untouched' and m['position']==0:
                old_job=next(j for j in old['results'] if j['job']['job_key']==m['key'].removesuffix('_untouched_0'))
                for t in r['trials'][2:]:
                    prior=next(x for x in old_job['trials'] if x['duration']==t['duration'] and x['schedule']==t['schedule'] and x['start_branch']==t['start_branch'])
                    assert prior['outcome']==t['outcome']
                    baseline_withdrawal.append(float(abs(np.log(np.array(prior['endpoint'])/t['endpoint'])).max()))
        if m['level']!='coarse':continue
        fine=by_key[(m['key'].replace('_coarse_','_fine_'),v['rho'],v['kappa'])]
        assert len(r['trials'])==len(fine['trials'])
        error=max(float(abs(np.log(np.array(a['endpoint'])/b['endpoint'])).max()) for a,b in zip(r['trials'],fine['trials']))
        agree=[t['outcome'] for t in r['trials']]==[t['outcome'] for t in fine['trials']]
        counts_agree=[len(s['roots']) for s in r['scan']]==[len(s['roots']) for s in fine['scan']]
        folds_agree=len(r['folds'])==len(fine['folds'])
        fold_difference=max([abs(a['scale']-b['scale']) for a,b in zip(r['folds'],fine['folds'])] or [0.])
        pairs.append(dict(key=m['key'],variant=v,error=error,outcomes_agree=agree,scan_counts_agree=counts_agree,folds_agree=folds_agree,fold_difference=fold_difference))
    checks=dict(root_checks=all(r['root_error']<1e-7 for r in reports),fold_checks=all(r['fold_residual']<1e-7 for r in reports),
                bdf_checks=all(r['bdf_error']<1e-5 for r in reports),production_solver_agreement=all(i['max_solver_log_error']<1e-5 for i in summary['results']),
                paired_endpoints=all(p['error']<.001 and p['outcomes_agree'] for p in pairs),paired_root_scans=all(p['scan_counts_agree'] and p['folds_agree'] and p['fold_difference']<1e-4 for p in pairs),
                baseline_reproduction=max(baseline_errors+baseline_withdrawal)<1e-5)
    report=dict(passed=all(checks.values()),checks=checks,contexts=len(records),independent_histories=protocol['independent_histories'],
                trajectories=sum(i['trials'] for i in summary['results']),unresolved=sum(i['unresolved'] for i in summary['results']),
                roots_checked=sum(r['roots'] for r in reports),bdf_paths=sum(r['bdf_paths'] for r in reports),
                max_root_log_error=max(r['root_error'] for r in reports),max_fold_residual=max(r['fold_residual'] for r in reports),
                max_bdf_log_error=max(r['bdf_error'] for r in reports),max_production_solver_log_error=max(i['max_solver_log_error'] for i in summary['results']),
                max_pair_endpoint_log_error=max(p['error'] for p in pairs),max_baseline_endpoint_log_error=max(baseline_errors+baseline_withdrawal),
                pairs=pairs,seconds=time.monotonic()-started,protocol_sha256=sha(root/'protocol.json'),summary_sha256=sha(root/'summary.json'),review_source_sha256=sha(__file__))
    output.parent.mkdir(parents=True,exist_ok=True);output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='pairs'},indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--workers',type=int,default=4)
    a=p.parse_args();review(a.root,a.output,a.workers)
