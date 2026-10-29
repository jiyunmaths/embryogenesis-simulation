"""Independent reconstruction of full-network continuation and selected dynamics.

No production kinetics, continuation, Jacobian or classifier is imported.
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root, linear_sum_assignment


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def system(y,p,job,settings):
    n=len(job['volumes']);a,b=np.asarray(y).reshape(2,n)
    rho=p if settings['parameter']=='rho' else settings['rho']
    s=p if settings['parameter']=='coupling' else settings['coupling']
    d=np.array(job['delta']);beta=job['beta'];da=job['da'];db=job['db']
    f=np.r_[rho+a*a/b-a+s*da*(d@a),beta*(a*a-b)+s*db*(d@b)]
    J=np.zeros((2*n,2*n));J[:n,:n]=s*da*d;J[n:,n:]=s*db*d
    index=np.arange(n)
    J[index,index]+=2*a/b-1;J[index,n+index]=-a*a/(b*b)
    J[n+index,index]=2*beta*a;J[n+index,n+index]-=beta
    return f,J


def measurements(y,p,job,settings):
    f,J=system(y,p,job,settings);eig=np.linalg.eigvals(J)
    n=len(job['volumes']);rho=p if settings['parameter']=='rho' else settings['rho']
    uniform=np.r_[np.full(n,1+rho),np.full(n,(1+rho)**2)]
    return dict(residual=float(abs(f).max()),growth=float(eig.real.max()),
                unstable_modes=int(sum(eig.real>1e-7)),log_contrast=float(np.std(np.log(y[:n]))),
                uniform_distance=float(np.sqrt(np.mean(np.log(y/uniform)**2))))


def review_branch(task):
    item,job=task;folder=Path(item['folder']);assert sha(folder/'result.json')==item['sha256']
    result=json.loads((folder/'result.json').read_text());settings=result['settings']
    assert settings['kappa']==0 and sha(folder/'branch.npz')==result['arrays_sha256']
    eigen_error=0.;residual=0.;root_error=0.;tangent_error=0.
    with np.load(folder/'branch.npz') as arrays:
        states=arrays['states'];coordinates=arrays['coordinates'];tangents=arrays['tangents']
        assert np.isfinite(states).all() and np.all(states>0)
        for i,(y,row) in enumerate(zip(states,result['rows'])):
            p=row['parameter'];assert settings['bounds'][0]-1e-12<=p<=settings['bounds'][1]+1e-12
            f,J=system(y,p,job,settings);residual=max(residual,float(abs(f).max()))
            eig=np.linalg.eigvals(J);old=arrays['spectra'][i]
            x,z=linear_sum_assignment(abs(eig[:,None]-old[None,:]));eigen_error=max(eigen_error,float(abs(eig[x]-old[z]).max()))
            measured=measurements(y,p,job,settings)
            for key in measured:
                assert abs(measured[key]-row[key])<1e-7,(folder,i,key)
            assert np.max(abs(np.log(y)/np.sqrt(len(y))-coordinates[i,:-1]))<1e-10
            assert abs(p/settings['parameter_scale']-coordinates[i,-1])<1e-10
            fp=np.r_[np.ones(len(y)//2),np.zeros(len(y)//2)] if settings['parameter']=='rho' else np.r_[job['da']*(np.array(job['delta'])@y[:len(y)//2]),job['db']*(np.array(job['delta'])@y[len(y)//2:])]
            transformed=(J*y[None,:]/y[:,None]-np.diag(f/y))*np.sqrt(len(y))
            augmented=np.column_stack([transformed,fp/y*settings['parameter_scale']])
            tangent_error=max(tangent_error,float(abs(augmented@tangents[i]).max()))
    fold_checks=[]
    for event in result['events']:
        if not event['resolved']:fold_checks.append(dict(passed=False));continue
        y=np.array(event['state']);p=event['parameter'];f,J=system(y,p,job,settings);eig=np.linalg.eigvals(J)
        if event['kind']!='fold':
            fold_checks.append(dict(kind=event['kind'],passed=False));continue
        u,sv,vh=np.linalg.svd(J);v=vh[-1];left=u[:,-1];n=len(job['volumes']);a,b=y.reshape(2,n);va,vb=v.reshape(2,n)
        hessian=np.r_[2*va*va/b-4*a*va*vb/b**2+2*a*a*vb*vb/b**3,2*job['beta']*va*va]
        fp=np.r_[np.ones(n),np.zeros(n)] if settings['parameter']=='rho' else np.r_[job['da']*(np.array(job['delta'])@a),job['db']*(np.array(job['delta'])@b)]
        trans=float(left@fp);curvature=float(left@hessian)
        passed=abs(f).max()<1e-7 and min(abs(eig))<1e-7 and sv[-2]>1e-5 and abs(trans)>1e-6 and abs(curvature)>1e-6
        fold_checks.append(dict(kind='fold',parameter=p,passed=bool(passed),residual=float(abs(f).max()),zero_eigenvalue=float(min(abs(eig))),next_singular=float(sv[-2]),transversality=trans,curvature=curvature))
    for anchor in result['anchors']:
        y=np.array(anchor['state']);p=anchor['parameter']
        perturbed=np.log(y)+1e-4*np.sin(np.arange(len(y))+1)
        def f(log_y):
            values=np.exp(log_y)
            return system(values,p,job,settings)[0]/values
        solved=root(f,perturbed,method='lm',options=dict(ftol=1e-12,xtol=1e-12,gtol=1e-12,maxiter=1500))
        error=float(abs(solved.x-np.log(y)).max());root_error=max(root_error,error)
        assert np.max(abs(f(solved.x)))<1e-8 and error<1e-5,(folder,p,error)
    # Validate the analytic uniform family with the graph dispersion relation.
    uniform_error=0.
    if result['start_name']=='untouched' and result['step']==.02:
        d=np.array(job['delta']);volume=np.array(job['volumes'])
        symmetric=np.sqrt(volume)[:,None]*d/np.sqrt(volume)[None,:]
        assert abs(symmetric-symmetric.T).max()<1e-10
        modes=np.linalg.eigvalsh(symmetric);n=len(volume)
        for row in result['uniform']['rows']:
            p=row['parameter'];rho=p if settings['parameter']=='rho' else settings['rho'];s=p if settings['parameter']=='coupling' else settings['coupling']
            a=1+rho;b=a*a;reaction=np.array([[2*a/b-1,-a*a/b**2],[2*job['beta']*a,-job['beta']]])
            dispersion=np.concatenate([np.linalg.eigvals(reaction+s*mu*np.diag([job['da'],job['db']])) for mu in modes])
            uniform_error=max(uniform_error,abs(float(dispersion.real.max())-row['growth']))
    assert residual<1e-8 and eigen_error<1e-7 and tangent_error<1e-7 and uniform_error<1e-7
    return dict(folder=str(folder),residual=residual,eigen_error=eigen_error,tangent_error=tangent_error,anchor_log_error=root_error,uniform_dispersion_error=uniform_error,folds=fold_checks,termination=result['termination'])


def match_pair(a,b,event_limit,state_limit):
    matched=[];anchor_agreement=True
    for anchor in a['anchors']:
        choices=[r for r in b['anchors'] if abs(r['parameter']-anchor['parameter'])<1e-9]
        if not choices:anchor_agreement=False;continue
        errors=[float(np.sqrt(np.mean(np.log(np.array(anchor['state'])/r['state'])**2))) for r in choices]
        nearest=int(np.argmin(errors));matched.append(errors[nearest])
        anchor_agreement &= anchor['unstable_modes']==choices[nearest]['unstable_modes']
    events_a=[e for e in a['events'] if e['resolved']];events_b=[e for e in b['events'] if e['resolved']]
    event_error=max([abs(e['parameter']-f['parameter']) for e,f in zip(events_a,events_b)] or [0.])
    event_agreement=len(events_a)==len(events_b) and all(e['kind']==f['kind'] for e,f in zip(events_a,events_b))
    error=max(matched or [0.])
    passed=(len(a['anchors'])==len(b['anchors']) and anchor_agreement and event_agreement and
            event_error<event_limit and error<state_limit and a['termination']==b['termination'])
    return dict(passed=bool(passed),anchor_log_rms=error,event_parameter_error=event_error,
                event_agreement=event_agreement,anchor_count_a=len(a['anchors']),anchor_count_b=len(b['anchors']),
                termination_a=a['termination'],termination_b=b['termination'])


def integrate_case(task):
    folder,job,settings,kind,initial=task;folder=Path(folder);folder.mkdir()
    n=len(job['volumes']);p=.01 if settings['parameter']=='coupling' else .01
    state=np.array(initial).reshape(2,n).copy();v=np.array(job['volumes'])
    original=state@v;state*=np.exp(.001*np.sin(np.arange(2*n).reshape(2,n)+1))
    state*=original[:,None]/(state@v)[:,None]
    start=state.ravel();times=np.arange(0,962,2.);paths={}
    for method in ['Radau','BDF']:
        sol=solve_ivp(lambda t,y:system(y,p,job,settings)[0],(0,960),start,t_eval=times,
                      jac=lambda t,y:system(y,p,job,settings)[1],method=method,rtol=1e-12,atol=1e-14)
        assert sol.success and np.isfinite(sol.y).all() and np.all(sol.y>0)
        paths[method]=sol.y.T
    error=float(abs(np.log(paths['Radau']/paths['BDF'])).max())
    measured=measurements(paths['BDF'][-1],p,job,settings)
    settled=measured['residual']<1e-6 and measured['growth']<-1e-8
    rho=p if settings['parameter']=='rho' else settings['rho']
    uniform=np.r_[np.full(n,1+rho),np.full(n,(1+rho)**2)]
    uniform_max=float(abs(np.log(paths['BDF'][-1]/uniform)).max())
    label='unresolved'
    if settled:
        label='uniform' if uniform_max<1e-4 else 'pattern' if measured['log_contrast']>.1 else 'intermediate'
    np.savez_compressed(folder/'paths.npz',times=times,initial=start,Radau=paths['Radau'],BDF=paths['BDF'])
    result=dict(job=job['key'],history=job['history'],branch=job['branch'],slice=settings['name'],start=kind,
                solver_log_error=error,outcome=label,uniform_max_log=uniform_max,**measured,
                endpoint=paths['BDF'][-1].tolist(),arrays_sha256=sha(folder/'paths.npz'))
    (folder/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    assert error<1e-5,(folder,error)
    return result


def review(root_path,output,workers=4):
    started=time.monotonic();p=json.loads((root_path/'protocol.json').read_text());s=json.loads((root_path/'summary.json').read_text())
    assert sha(root_path/'protocol.json')==s['protocol_sha256']
    for path,h in p['sha256'].items():assert sha(path)==h,path
    jobs={j['key']:j for j in p['jobs']};records=[];tasks=[];lookup={}
    for item in s['results']:
        r=json.loads((Path(item['folder'])/'result.json').read_text());records.append(r)
        key=(r['job']['key'],r['settings']['name'],r['start_name'],r['step']);lookup[key]=r
        tasks.append((item,jobs[r['job']['key']]))
    with ProcessPoolExecutor(workers) as pool:checks=list(pool.map(review_branch,tasks))
    output.mkdir(parents=True,exist_ok=True)
    (output/'branch-checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    print('All branch arrays reconstructed',flush=True)
    step_pairs=[];clock_pairs=[]
    for (key,slice_name,start,step),r in lookup.items():
        if step==.04:step_pairs.append(dict(key=key,slice=slice_name,start=start,**match_pair(r,lookup[(key,slice_name,start,.02)],1e-4,1e-4)))
        if step==.02 and jobs[key]['level']=='coarse':
            fine_key=key.replace('_coarse','_fine')
            clock_pairs.append(dict(key=key,slice=slice_name,start=start,**match_pair(r,lookup[(fine_key,slice_name,start,.02)],1e-3,1e-3)))
    dynamics_tasks=[]
    for j in p['jobs']:
        if j['level']!='fine':continue
        for settings in p['config']['slices']:
            rho=.01 if settings['parameter']=='rho' else settings['rho'];n=len(j['volumes'])
            for kind in p['config']['starts']+['uniform']:
                if kind=='uniform':initial=np.r_[np.full(n,1+rho),np.full(n,(1+rho)**2)]
                else:
                    item=next(i for i in s['results'] if Path(i['folder']).name==f"{j['key']}_{settings['name']}_{kind}_ds0.02")
                    with np.load(Path(item['folder'])/'branch.npz') as arrays:initial=arrays['states'][0].copy()
                dynamics_tasks.append((str(output/f"{j['key']}_{settings['name']}_{kind}"),j,settings,kind,initial))
    with ProcessPoolExecutor(workers) as pool:dynamics=list(pool.map(integrate_case,dynamics_tasks))
    all_gates=dict(branch_reconstruction=True,nondegenerate_folds=all(f['passed'] for c in checks for f in c['folds']),
                   termination=all(c['termination'] in ['parameter_boundary','stop_condition'] for c in checks),
                   arclength_refinement=all(c['passed'] for c in step_pairs),source_clock_agreement=all(c['passed'] for c in clock_pairs),
                   integration_agreement=all(c['solver_log_error']<1e-5 for c in dynamics))
    for path,h in p['sha256'].items():assert sha(path)==h,path
    result=dict(passed=all(all_gates.values()),gates=all_gates,branch_count=len(checks),
                max_residual=max(c['residual'] for c in checks),max_eigen_error=max(c['eigen_error'] for c in checks),
                max_tangent_error=max(c['tangent_error'] for c in checks),max_anchor_log_error=max(c['anchor_log_error'] for c in checks),
                max_uniform_dispersion_error=max(c['uniform_dispersion_error'] for c in checks),
                arclength_pairs=step_pairs,clock_pairs=clock_pairs,dynamics=dynamics,
                seconds=time.monotonic()-started,protocol_sha256=sha(root_path/'protocol.json'),summary_sha256=sha(root_path/'summary.json'),review_source_sha256=sha(__file__))
    (output/'review.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['arclength_pairs','clock_pairs','dynamics']},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--workers',type=int,default=4)
    args=parser.parse_args();review(args.root,args.output,args.workers)
