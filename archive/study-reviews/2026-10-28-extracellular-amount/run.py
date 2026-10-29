"""Bounded registered qualification of the reusable amount kernel, CPU only."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
import argparse,json,time,shutil,multiprocessing
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime,timezone
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from embryo.frozen_assays import digest,write
from embryo.extracellular_amount import AmountRegulatoryNetwork,advance_amount_step,remap_extracellular,divide_cell


def logerr(a,b):
    if np.any(np.asarray(a)<=0) or np.any(np.asarray(b)<=0):raise ValueError('Positive concentrations required')
    return float(np.max(abs(np.log(np.asarray(a)/b))))


def verify(p):
    for group in ['source_sha256','input_sha256']:
        for f,h in p[group].items():
            if digest(f)!=h:raise ValueError('Changed pinned input '+f)


def save(root,name,**arrays):
    path=Path(root)/(name+'.npz');np.savez_compressed(path,**arrays)
    return dict(path=str(path),sha256=digest(path))


def model_from_saved(z,c):
    sites=z['cell_sites'];E=z['extracellular_capacities']
    return AmountRegulatoryNetwork(z['volumes'],E,z['extracellular_conductance'],sites,E[sites],
        z['cell_uptake_capacity'],z['extracellular_bulk_decay'],float(z['length_squared']),
        alpha=c['alpha'],K=c['K'],tau_g=float(z['tau_g']),tau_f=float(z['tau_f']))


def prepare(config_path):
    c=json.loads(Path(config_path).read_text());root=Path(c['root']);parent=Path(c['parent'])
    if root.exists():raise FileExistsError(root)
    a=json.loads(Path(c['assessment']).read_text())
    assert a['scoped_numerical_acceptance']
    assert digest(parent/'protocol.json')==a['protocol_sha256'] and digest(parent/'summary.json')==a['summary_sha256']
    assert digest(a['review_path'])==a['review_sha256']
    review=json.loads(Path(a['review_path']).read_text());summary=json.loads((parent/'summary.json').read_text())
    prior=json.loads((parent/'protocol.json').read_text());jobs=[]
    inputs={parent/'protocol.json',parent/'summary.json',Path(c['assessment']),Path(a['review_path'])}
    for family in summary['results']:
        assert family['history'] in c['histories']
        for arm in c['arms']:
            for group in c['pair_classes']:
                candidates=[r for r in family['cases'] if r['arm']==arm and r['pair_class']==group and r['clock']=='fine' and r['numerical_gate']['passed']]
                first=min(candidates,key=lambda r:r['source_case'])
                for clock in ['coarse','fine']:
                    row=next(r for r in family['cases'] if r['source_case']==first['source_case'] and r['arm']==arm and r['clock']==clock)
                    path=parent/family['key']/row['path'];assert digest(path)==review['arrays_sha256'][str(path)]
                    assert digest(path)==json.loads(path.with_suffix('.json').read_text())['arrays_sha256']
                    inputs.update([path,path.with_suffix('.json')])
                    jobs.append(dict(key=family['key']+'_'+arm+'_'+first['source_case'].split('_')[0]+'_'+clock,
                        family=family['key'],history=family['history'],arm=arm,pair_class=group,source_case=first['source_case'],
                        source=str(path),clock=clock,alpha=prior['config']['alpha'],K=prior['config']['K']))
    assert len(jobs)==54
    files=[Path(__file__),Path('embryo/extracellular_amount.py'),Path('embryo/extracellular.py'),Path('embryo/regulation.py'),
        Path('embryo/frozen_assays.py'),Path('embryo/kinetics.py'),Path('tests/test_extracellular_amount.py'),Path(c['design']),Path(config_path)]
    p=dict(created_utc=datetime.now(timezone.utc).isoformat(),config=c,jobs=jobs,independent_histories=c['histories'],new_histories=0,
        source_sha256={str(f.resolve()):digest(f) for f in files},input_sha256={str(f.resolve()):digest(f) for f in sorted(inputs)},
        versions=dict(numpy=np.__version__,scipy=scipy.__version__))
    root.mkdir(parents=True)
    for f in files:
        target=root/'source_snapshot'/f.resolve().relative_to(Path.cwd());target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,target)
    write(root/'protocol.json',p);write(root/'status.json',dict(state='prepared',protocol_sha256=digest(root/'protocol.json')))
    print('Prepared 54 frozen replays and prescribed numerical references',flush=True)


def frozen(task):
    root,job,c=task;z=dict(np.load(job['source']));model=model_from_saved(z,job);a0=model.amounts(z['initial']);paths={};errors={};labels={}
    for method in ['Radau','BDF']:
        fit=solve_ivp(lambda t,y:model.rhs(y),(0,float(z['times'][-1])),a0,method=method,jac=lambda t,y:model.jacobian(y),
            t_eval=z['times'],rtol=c['rtol'],atol=c['atol'])
        if not fit.success or np.any(fit.y<=0):raise RuntimeError('Invalid amount replay')
        paths[method]=fit.y.T;conc=paths[method]/model.scale
        errors[method]=logerr(conc,z[method]);n=model.n
        label=model.kinetics.classify(np.r_[conc[-1,:2*n],conc[-1,2*n:][model.sites]])
        old=model.kinetics.classify(np.r_[z[method][-1,:2*n],z[method][-1,2*n:][model.sites]])
        labels[method]=bool(np.array_equal(label,old))
    solver=logerr(paths['Radau'],paths['BDF'])
    record=save(root,job['key'],**paths,scale=model.scale,times=z['times'],initial=a0)
    return dict(**job,**record,replay_log=errors,labels_agree=labels,solver_log=solver,
        passed=bool(max(errors.values())<c['limits']['frozen_log'] and solver<c['limits']['solver_log'] and all(labels.values())))


def exact_references(root,c):
    E=np.array([.2,.35,.25]);g=np.array([[0,1,.3],[1,0,.6],[.3,.6,0.]])
    Q0=np.array([.6,2.8,.5]);times=np.linspace(0,4,81);L=np.diag(g.sum(1))-g;A=-.2/.4*L/E[None,:];results=[]
    for name,r in [('expand',.3),('fixed',0.),('contract',-.3)]:
        rate=.1-r
        exact=np.array([expm(A*np.expm1(rate*t)/rate)@Q0 for t in times]);paths={}
        for method in ['Radau','BDF']:
            fit=solve_ivp(lambda t,Q:np.exp(rate*t)*A@Q,(0,4),Q0,method=method,
                jac=lambda t,Q:np.exp(rate*t)*A,t_eval=times,rtol=c['rtol'],atol=c['atol'])
            assert fit.success;paths[method]=fit.y.T
        error=max(float(np.max(abs(q-exact))/np.max(abs(exact))) for q in paths.values())
        drift=max(float(np.max(abs(q.sum(1)-Q0.sum()))/Q0.sum()) for q in paths.values())
        rec=save(root,'closed_'+name,**paths,exact=exact,times=times,capacities=E[None,:]*np.exp(r*times[:,None]),Q0=Q0,g=g,r=r)
        results.append(dict(name=name,**rec,relative_error=error,amount_drift=drift,
            passed=bool(error<c['limits']['analytic_relative'] and drift<c['limits']['amount_relative'] and all(np.all(q>0) for q in paths.values()))))
    g2=np.array([[0,0,.7],[0,0,.8],[.7,.8,0.]])
    A2=-.2/.4*(np.diag(g2.sum(1))-g2)/E[None,:]
    exact=np.array([expm(A*t)@Q0 if t<=2 else expm(A2*(t-2))@expm(A*2)@Q0 for t in times]);paths={}
    for method in ['Radau','BDF']:
        one=solve_ivp(lambda t,q:A@q,(0,2),Q0,method=method,jac=lambda t,q:A,t_eval=times[:41],rtol=c['rtol'],atol=c['atol'])
        two=solve_ivp(lambda t,q:A2@q,(2,4),one.y[:,-1],method=method,jac=lambda t,q:A2,t_eval=times[40:],rtol=c['rtol'],atol=c['atol'])
        assert one.success and two.success;paths[method]=np.vstack([one.y.T,two.y.T[1:]])
    error=max(float(np.max(abs(q-exact))/np.max(abs(exact))) for q in paths.values());drift=max(float(np.max(abs(q.sum(1)-Q0.sum()))/Q0.sum()) for q in paths.values())
    rec=save(root,'closed_switch',**paths,exact=exact,times=times,capacities=E,Q0=Q0,g=g,g_after=g2)
    results.append(dict(name='switch',**rec,relative_error=error,amount_drift=drift,
        passed=bool(error<c['limits']['analytic_relative'] and drift<c['limits']['amount_relative'] and all(np.all(q>0) for q in paths.values()))))
    return results


def initial():
    m=AmountRegulatoryNetwork([1,1.4],[.2,.35,.25],[[0,1,.3],[1,0,.6],[.3,.6,0]],np.array([0,2]),[.2,.25],[.1,.125],.5,.2,tau_g=.3,tau_f=.4)
    return m,m.amounts([2,7,.8,.1,3,8,2]),np.array([.04,-.03]),np.array([.15,-.1,.08])


def geometry(model,start,v_rate,e_rate,t):
    u=t-start
    return dict(volumes=model.volumes*np.exp(v_rate*u),capacities=model.capacities*np.exp(e_rate*u),
        conductance=model.conductance*(1+.3*np.sin(1.1*u)))


def concentration_rhs(model,v_rate,e_rate,y):
    n=model.n;N,G,F=y[:n],y[n:2*n],y[2*n:];S=F[model.sites];c=model.parameters
    dN=c['alpha']/(1+(S*G/c['K']**2)**2)-N-v_rate*N
    dG=(S/(1+N*N)-G)/c['tau_g']-v_rate*G
    source=np.zeros(model.m);source[model.sites]=model.secretion*N
    uptake=np.zeros(model.m);uptake[model.sites]=model.uptake
    g=model.conductance;K=np.diag(g.sum(1))-g
    dF=(source-model.capacities*model.bulk_decay*F-uptake*F-model.length_squared*(K@F))/model.capacities/c['tau_f']-e_rate*F
    return np.r_[dN,dG,dF]


def event(model,a,stage,v_rate,e_rate):
    if stage==0:
        T=np.array([[.8,.2,0],[.2,.7,.1],[0,.1,.9]])
        new,b=remap_extracellular(model,a,T,T@model.capacities,model.conductance,model.sites,model.bulk_decay)
        matrices=dict(cell_transfer=np.eye(model.n),extracellular_transfer=T)
    else:
        W=np.vstack([np.eye(model.m),np.zeros(model.m)]);W[0,0]=.65;W[-1,0]=.35
        g=W@model.conductance@W.T;g[0,-1]=g[-1,0]=.5
        new,b,matrices=divide_cell(model,a,0,.4,.65,g)
        v_rate=np.r_[v_rate,v_rate[0]];e_rate=np.r_[e_rate,e_rate[0]]
    return new,b,v_rate,e_rate,matrices


def pack(model):
    return dict(volumes=model.volumes,capacities=model.capacities,conductance=model.conductance,sites=model.sites,
        secretion=model.secretion,uptake=model.uptake,bulk_decay=model.bulk_decay,length_squared=model.length_squared,**model.parameters)


def coupled(root,c):
    m,a0,vr,er=initial();states={method:a0.copy() for method in ['Radau','BDF','concentration']};references=[];events=[];coordinate_error=0.
    for stage,(lo,hi) in enumerate([(0,1),(1,2),(2,4)]):
        times=np.linspace(lo,hi,int(round((hi-lo)/.2))+1);amount={};concs={}
        for method in states:
            if method=='concentration':
                fit=solve_ivp(lambda t,y:concentration_rhs(m.with_geometry(**geometry(m,lo,vr,er,t)),vr,er,y),
                    (lo,hi),m.concentrations(states[method]),method='DOP853',t_eval=times,rtol=c['rtol'],atol=c['atol'])
                concs[method]=fit.y.T
                amount[method]=np.array([m.with_geometry(**geometry(m,lo,vr,er,t)).amounts(y) for t,y in zip(times,fit.y.T)])
            else:
                fit=solve_ivp(lambda t,y:m.with_geometry(**geometry(m,lo,vr,er,t)).rhs(y),(lo,hi),states[method],method=method,
                    jac=lambda t,y:m.with_geometry(**geometry(m,lo,vr,er,t)).jacobian(y),t_eval=times,rtol=c['rtol'],atol=c['atol'])
                amount[method]=fit.y.T
                concs[method]=np.array([m.with_geometry(**geometry(m,lo,vr,er,t)).concentrations(y) for t,y in zip(times,fit.y.T)])
            if not fit.success or np.any(amount[method]<=0):raise RuntimeError('Invalid prescribed reference')
        coordinate_error=max(coordinate_error,logerr(concs['Radau'],concs['concentration']),logerr(concs['Radau'],concs['BDF']))
        rec=save(root,f'reference_{stage}',**amount,times=times,v_rate=vr,e_rate=er,**pack(m));references.append(dict(stage=stage,**rec))
        last=m.with_geometry(**geometry(m,lo,vr,er,hi))
        if stage<2:
            next_states={}
            for method in states:
                new,b,vnew,enew,matrices=event(last,amount[method][-1],stage,vr,er);next_states[method]=b
                event_record=save(root,f'event_reference_{stage}_{method}',before=amount[method][-1],after=b,
                    old_volumes=last.volumes,new_volumes=new.volumes,old_capacities=last.capacities,new_capacities=new.capacities,
                    old_secretion=last.secretion,new_secretion=new.secretion,old_uptake=last.uptake,new_uptake=new.uptake,**matrices)
                events.append(event_record)
            m,vr,er,states=new,vnew,enew,next_states
    refinement=[]
    for dt in c['coupling_steps']:
        m,a,vr,er=initial();worst=0.;files=[]
        for stage,(lo,hi) in enumerate([(0,1),(1,2),(2,4)]):
            times=[lo];amount=[a.copy()];stride=int(round(.2/dt));steps=int(round((hi-lo)/dt))
            for j in range(steps):
                a=advance_amount_step(m,a,lo+j*dt,dt,geometry_at=lambda t:geometry(m,lo,vr,er,t),rtol=c['rtol'],atol=c['atol'])
                if (j+1)%stride==0:times.append(lo+(j+1)*dt);amount.append(a.copy())
            times=np.array(times);amount=np.array(amount);ref=dict(np.load(references[stage]['path']))
            worst=max(worst,logerr(amount,ref['Radau']))
            files.append(save(root,f'coupled_{dt:g}_{stage}',amounts=amount,times=times,dt=dt,v_rate=vr,e_rate=er,**pack(m)))
            if stage<2:
                last=m.with_geometry(**geometry(m,lo,vr,er,hi));new,b,vnew,enew,matrices=event(last,a,stage,vr,er)
                events.append(save(root,f'event_coupled_{dt:g}_{stage}',before=a,after=b,
                    old_volumes=last.volumes,new_volumes=new.volumes,old_capacities=last.capacities,new_capacities=new.capacities,
                    old_secretion=last.secretion,new_secretion=new.secretion,old_uptake=last.uptake,new_uptake=new.uptake,**matrices))
                m,a,vr,er=new,b,vnew,enew
        refinement.append(dict(dt=dt,max_log=worst,files=files))
    ratios=[refinement[i]['max_log']/refinement[i+1]['max_log'] for i in range(3)]
    amount_error=0.
    for rec in events:
        z=dict(np.load(rec['path']));n=len(z['old_volumes']);nn=len(z['new_volumes'])
        for old,new in [(z['before'][:n],z['after'][:nn]),(z['before'][n:2*n],z['after'][nn:2*nn]),(z['before'][2*n:],z['after'][2*nn:])]+[(z['old_'+k],z['new_'+k]) for k in ['volumes','capacities','secretion','uptake']]:
            amount_error=max(amount_error,float(abs(new.sum()-old.sum())/max(1.,abs(old.sum()))))
    passed=coordinate_error<c['limits']['coordinate_log'] and amount_error<c['limits']['amount_relative'] and refinement[-1]['max_log']<c['limits']['finest_coupling_log'] and all(c['limits']['minimum_refinement_ratio']<x<c['limits']['maximum_refinement_ratio'] for x in ratios)
    return dict(references=references,events=events,refinement=refinement,error_ratios=ratios,coordinate_log=coordinate_error,event_amount_error=amount_error,passed=bool(passed))


def run(root):
    root=Path(root);p=json.loads((root/'protocol.json').read_text());c=p['config'];status=json.loads((root/'status.json').read_text())
    assert status['state']=='prepared' and status['protocol_sha256']==digest(root/'protocol.json');verify(p);start=time.monotonic()
    write(root/'status.json',dict(state='running',started_utc=datetime.now(timezone.utc).isoformat()))
    try:
        with ProcessPoolExecutor(c['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
            replays=list(pool.map(frozen,[(str(root),j,c) for j in p['jobs']]))
        print('Frozen replays completed:',len(replays),flush=True)
        clocks=[]
        for fine in replays:
            if fine['clock']!='fine':continue
            coarse=next(x for x in replays if x['key']==fine['key'].replace('_fine','_coarse'))
            a=dict(np.load(fine['path']));b=dict(np.load(coarse['path']))
            err=logerr(a['Radau']/a['scale'],b['Radau']/b['scale'])
            clocks.append(dict(fine=fine['key'],max_log=err,passed=bool(err<c['limits']['source_clock_log'])))
        exact=exact_references(root,c);moving=coupled(root,c);verify(p)
        passed=all(x['passed'] for x in replays+clocks+exact) and moving['passed']
        summary=dict(passed=passed,protocol_sha256=digest(root/'protocol.json'),frozen=replays,clocks=clocks,exact=exact,coupled=moving,seconds=time.monotonic()-start)
        write(root/'summary.json',summary);write(root/'status.json',dict(state='completed_pending_review',passed=passed,seconds=summary['seconds']))
        print(json.dumps(dict(passed=passed,seconds=summary['seconds'],coordinate_log=moving['coordinate_log'],refinement=[(x['dt'],x['max_log']) for x in moving['refinement']],ratios=moving['error_ratios']),indent=2))
    except Exception as error:
        write(root/'status.json',dict(state='stopped',error=repr(error)));raise


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('action',choices=['prepare','run']);parser.add_argument('--config',default='docs/extracellular_amount_config.json');parser.add_argument('--root')
    args=parser.parse_args()
    if args.action=='prepare':prepare(args.config)
    else:run(args.root or json.loads(Path(args.config).read_text())['root'])
