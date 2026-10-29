"""Independent native-geometry amount audit and descriptive factorial report."""
from pathlib import Path
import importlib.util
import json
import time
import traceback
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context

import numpy as np
from scipy.integrate import solve_ivp

REPO=Path(__file__).resolve().parents[3]
spec=importlib.util.spec_from_file_location('amount_reference',REPO/'archive/study-reviews/2026-10-29-amount-reference/recovery.py')
REF=importlib.util.module_from_spec(spec);spec.loader.exec_module(REF)
read,write,sha,logerr=REF.read,REF.write,REF.sha,REF.log_error
TOLERANCES={'original':(1e-9,1e-11),'tighter':(1e-10,1e-12)}


def integrate_epoch(geo,state,q,u,c,method,rtol,atol):
    """Simultaneous abscissions have a valid one-knot, zero-duration epoch."""
    if len(geo.t)==1:
        return state[None,:].copy(),state[None,:].copy(),np.zeros(3,dtype=int)
    rhs,jac=REF.equations(geo,q,u,c)
    scale=np.r_[atol*REF.scales(geo.v.min(0),c['eta']),[atol]*3]
    sol=solve_ivp(rhs,(geo.t[0],geo.t[-1]),state,method=method,jac=jac,
                  rtol=rtol,atol=scale,max_step=.01875,dense_output=True)
    assert sol.success,sol.message
    return sol.sol(geo.t).T,sol.y.T,np.array([sol.nfev,sol.njev,sol.nlu])


def native_error(a,b):
    maximum=0.
    with np.load(a) as x,np.load(b) as y:
        epochs=len([k for k in x.files if k.startswith('times_')])
        assert set(x.files)==set(y.files)
        for i in range(epochs):
            for k in ('times','ids'):np.testing.assert_array_equal(x[f'{k}_{i}'],y[f'{k}_{i}'])
            # Same geometry/scales; amount and concentration log ratios coincide.
            maximum=max(maximum,logerr(x[f'amount_states_{i}'][:,:-3],y[f'amount_states_{i}'][:,:-3]))
    return maximum


def solve_job(args):
    root,job,j,tolerance=args;root=Path(root);p=read(root/'protocol.json');c=p['chemistry'];lim=p['chemistry_limits']
    folder=root/job['key'];dest=folder/'reference'/f'{job["names"][j]}_{tolerance}';dest.mkdir(parents=True)
    begin=time.monotonic()
    try:
        rtol,atol=TOLERANCES[tolerance]
        with np.load(folder/'native-geometry.npz') as z:arrays=dict(z)
        events=read(folder/'events.json');mechanics=read(folder/'mechanical-events.json');history=read(folder/'history.json')
        assert len(events)==len(mechanics)
        geos=[REF.Geometry(arrays,i) for i in range(len(events)+1)];maps=[REF.transfer(e) for e in mechanics]
        for i,(e,m,T) in enumerate(zip(events,mechanics,maps)):
            assert e['time']==m['time'] and e['parent']==m['parent']
            assert e['ids_before']==geos[i].ids and e['ids_after']==geos[i+1].ids
            np.testing.assert_array_equal(T,e['transfer'])
            np.testing.assert_array_equal(e['volumes_before'],geos[i].v[-1])
            np.testing.assert_array_equal(e['volumes_after'],geos[i+1].v[0])
        initial=np.asarray(history[0]['paths']['2']['concentrations'])[j].ravel()
        with np.load(p['original']['formation']) as z:
            np.testing.assert_allclose(initial,z['Radau'][0 if job['indices'][j]==0 else -1],rtol=5e-16,atol=0)
        records=[dict(time=h['elapsed'],ids=h['ids'],one=np.array(h['paths']['1']['concentrations'])[j],
                      two=np.array(h['paths']['2']['concentrations'])[j]) for h in history]
        for e in events:
            for side in ('before','after'):
                scale=REF.scales(np.asarray(e['volumes_'+side]),c['eta']).reshape(3,-1)
                records.append(dict(time=e['time']-p['config']['origin'],ids=e['ids_'+side],
                    one=np.asarray(e['paths']['1'][side])[j]/scale,two=np.asarray(e['paths']['2'][side])[j]/scale))
        results=[]
        for method in ('Radau','BDF'):
            state=np.r_[initial*REF.scales(geos[0].v[0],c['eta']),0.,0.,0.]
            initial_ligand=float(state[2*len(geos[0].ids):-3].sum())
            q=c['eta']*geos[0].v[0];u=(1-c['theta'])*q
            np.testing.assert_array_equal(q,history[0]['q']);np.testing.assert_array_equal(u,history[0]['u'])
            native={};samples=[];stats=np.zeros(3,dtype=int);comparisons=dict(one=0.,two=0.)
            budget_error=event_error=birth_error=volume_adjustment=0.
            for epoch,geo in enumerate(geos):
                n=len(geo.ids)
                states,internal,counts=integrate_epoch(geo,state,q,u,c,method,rtol,atol);stats+=counts
                for values in (states,internal):
                    assert np.isfinite(values).all() and np.all(values[:,:-3]>0)
                    Q=values[:,2*n:3*n].sum(1);production,bulk,uptake=values[:,-3:].T
                    denominator=np.maximum(1.,np.maximum(initial_ligand,np.maximum(abs(production),abs(bulk)+abs(uptake))))
                    budget_error=max(budget_error,float((abs(Q-initial_ligand-production+bulk+uptake)/denominator).max()))
                concentrations=states[:,:3*n]/REF.scales(geo.v,c['eta'])
                native[f'times_{epoch}']=geo.t;native[f'ids_{epoch}']=geo.ids;native[f'amount_states_{epoch}']=states
                for record in records:
                    if record['ids']!=geo.ids:continue
                    ix=int(np.argmin(abs(geo.t-record['time'])));assert abs(geo.t[ix]-record['time'])<1e-9
                    y=concentrations[ix].reshape(3,n)
                    for k in comparisons:comparisons[k]=max(comparisons[k],logerr(y,record[k]))
                    samples.append(dict(time=record['time'],ids=geo.ids,concentrations=y.tolist(),budget=states[ix,-3:].tolist()))
                state=states[-1].copy()
                if epoch<len(events):
                    T=maps[epoch];vnew=geos[epoch+1].v[0]
                    assert abs(geo.t[-1]-geos[epoch+1].t[0])<1e-10
                    amounts=state[:3*n].reshape(3,n);new_amounts=amounts@T.T
                    event_error=max(event_error,float((abs(new_amounts.sum(1)-amounts.sum(1))/np.maximum(1.,abs(amounts.sum(1)))).max()))
                    birth_error=max(birth_error,logerr(new_amounts/REF.scales(vnew,c['eta']).reshape(3,-1),
                        (amounts/REF.scales(geo.v[-1],c['eta']).reshape(3,-1))@(T>0).T))
                    volume_adjustment=max(volume_adjustment,float(abs(T@geo.v[-1]/vnew-1).max()))
                    for name,value in (('q',q),('u',u)):
                        np.testing.assert_allclose(value,events[epoch][name+'_before'],rtol=0,atol=1e-13)
                        remapped=T@value;np.testing.assert_allclose(remapped,events[epoch][name+'_after'],rtol=0,atol=1e-13)
                        event_error=max(event_error,float(abs(remapped.sum()-value.sum())/max(1.,abs(value.sum()))))
                    q,u=T@q,T@u;state=np.r_[new_amounts.ravel(),state[-3:]]
            assert len(samples)==len(records)
            file=dest/f'{method}.npz';np.savez_compressed(file,**native);write(dest/f'{method}.json',samples)
            checks=dict(online_reference=comparisons['two']<lim['chemical_log'],budget=budget_error<lim['continuous_budget'],
                        event=event_error<lim['event_budget'],birth=birth_error<lim['birth_log'],
                        volume_adjustment=volume_adjustment<lim['event_volume_adjustment'])
            results.append(dict(method=method,passed=all(checks.values()),checks=checks,online_log=comparisons,
                budget_error=budget_error,event_error=event_error,birth_log=birth_error,volume_adjustment=volume_adjustment,
                nfev=int(stats[0]),njev=int(stats[1]),nlu=int(stats[2]),native_file=str(file),native_sha256=sha(file),
                samples_sha256=sha(dest/f'{method}.json')))
        err=native_error(dest/'Radau.npz',dest/'BDF.npz')
        out=dict(job=job['key'],preparation=job['names'][j],tolerance=tolerance,results=results,solver_log=err,
                 passed=err<lim['solver_log'] and all(r['passed'] for r in results),seconds=time.monotonic()-begin)
        write(dest/'result.json',out);return out
    except Exception:
        write(dest/'failure.json',dict(error=traceback.format_exc()));raise


def review_group(root,p,jobs):
    for job in jobs:
        result=read(root/job['key']/'result.json')
        for name,digest in result['files'].items():assert sha(root/job['key']/name)==digest
    tasks=[(str(root),job,j,tol) for job in jobs for j in range(len(job['indices'])) for tol in TOLERANCES]
    write(root/'status.json',dict(state='cpu_reference',group=jobs[0]['group'],tasks=len(tasks),updated_utc=REF.now()))
    # Spawn independent CPU-only workers instead of forking an initialized CUDA runtime.
    with ProcessPoolExecutor(max_workers=p['config']['workers'],mp_context=get_context('spawn')) as pool:
        cases=list(pool.map(solve_job,tasks))
    refinement=[]
    for job in jobs:
        for name in job['names']:
            for method in ('Radau','BDF'):
                base=root/job['key']/'reference'
                err=native_error(base/f'{name}_original'/f'{method}.npz',base/f'{name}_tighter'/f'{method}.npz')
                refinement.append(dict(job=job['key'],preparation=name,method=method,max_log=err,passed=err<p['chemistry_limits']['solver_log']))
    result=dict(passed=all(r['passed'] for r in cases+refinement),cases=cases,refinement=refinement)
    write(root/'pairs'/f"{jobs[0]['group']}_reference.json",result);return result


def profile_labels(values,c,nstar,low,high):
    N,G,_=np.asarray(values);gs=nstar/(1+nstar*nstar);xm=c['alpha']/(1+(2*c['K'])**-4)
    return np.where((N>high*xm)&(G<gs),1,np.where((N<low*xm)&(G>gs),-1,0))


def report(root,p,completed):
    outcomes=[];by_group={r['group']:r for r in completed}
    for job in p['jobs']:
        if job['group'] not in by_group or job['clock']!='refined':continue
        history=read(root/job['key']/'history.json');first,last=history[0],history[-1]
        ancestors=np.array([first['ids'].index(a[0]) for a in last['ancestry']]);daughter=np.array([a[1]>=0 for a in last['ancestry']])
        for j,name in enumerate(job['names']):
            profiles={}
            for low,high in ((.15,.85),(.2,.8),(.25,.75)):
                initial=profile_labels(first['paths']['2']['concentrations'][j],p['chemistry'],job['feedback']['n_star'],low,high)
                final=profile_labels(last['paths']['2']['concentrations'][j],p['chemistry'],job['feedback']['n_star'],low,high)
                mother=initial[ancestors];valid=daughter&(mother!=0)
                profiles[f'{low:g}/{high:g}']=dict(N_high=int((final==1).sum()),G_high=int((final==-1).sum()),
                    intermediate=int((final==0).sum()),resolved_maternal_daughters=int(valid.sum()),
                    retained_resolved_daughters=int((valid&(final==mother)).sum()),undivided_mothers=int((~daughter).sum()))
            metrics=dict(last['organization'][j],axis_ratio=last['axis_ratio'],conductance_sum=last['conductance_sum'])
            initial_metrics=dict(first['organization'][j],axis_ratio=first['axis_ratio'],conductance_sum=first['conductance_sum'])
            outcomes.append(dict(branch=job['branch'],preparation=name,qualified=by_group[job['group']]['passed'],
                cells=len(last['ids']),profiles=profiles,endpoint=metrics,change={k:None if v is None or initial_metrics[k] is None else
                    v-initial_metrics[k] for k,v in metrics.items()}))
    effects=[]
    for name in ('near_uniform','patterned'):
        lookup={o['branch']:o for o in outcomes if o['preparation']==name and o['qualified']}
        for control,feedback in (('control','material'),('polarity','combined')):
            if {control,feedback}<=lookup.keys():
                effects.append(dict(preparation=name,comparison=f'{feedback} minus {control}',metrics={k:
                    None if lookup[control]['endpoint'][k] is None or lookup[feedback]['endpoint'][k] is None else
                    lookup[feedback]['endpoint'][k]-lookup[control]['endpoint'][k] for k in lookup[control]['endpoint']}))
        matched=[e for e in effects if e['preparation']==name]
        if len(matched)==2:
            effects.append(dict(preparation=name,comparison='interaction: combined - polarity - material + control',
                metrics={k:None if matched[0]['metrics'][k] is None or matched[1]['metrics'][k] is None else
                         matched[1]['metrics'][k]-matched[0]['metrics'][k] for k in matched[0]['metrics']}))
    complete=len(completed)==len(p['groups']);passed=all(r['passed'] for r in completed)
    out=dict(complete=complete,passed_completed=passed,completed_groups=len(completed),total_groups=len(p['groups']),
        independent_histories=[1101],new_histories=0,outcomes=outcomes,effects=effects,protocol_sha256=sha(root/'protocol.json'),updated_utc=REF.now())
    write(root/'assessment.json',out);write(REPO/'docs/regulatory_mechanics_assessment.json',out)
    lines=['# Regulatory mechanics assessment','',f"Completed {len(completed)}/{len(p['groups'])} matched groups; completed numerical gates {'pass' if passed else 'fail'}.",
           'One reused history (1101), physical time 258–270. Preparations, cells and branches are nested observations.','',
           '| Branch | Preparation | Qualified | Cells | SD(log N) | Axis ratio | Contact conductance | Moran I |',
           '| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |']
    for o in outcomes:
        m=o['endpoint'];mi='undefined' if m['moran'] is None else f"{m['moran']:.6g}"
        lines.append(f"| {o['branch']} | {o['preparation']} | {o['qualified']} | {o['cells']} | {m['log_N_sd']:.6g} | {m['axis_ratio']:.6g} | {m['conductance_sum']:.6g} | {mi} |")
    lines+=['','Profile retention, family-adjusted organization and factorial differences are in the [full assessment](regulatory_mechanics_assessment.json).',
            'These short-window measurements do not establish autonomous identity, sorting, long-term shape organization or population rates.',
            'Incomplete divisions are censored for daughter retention. No profile threshold enters mechanics.',
            '[Registered design](regulatory_mechanics.md).','']
    (REPO/'docs/regulatory_mechanics_assessment.md').write_text('\n'.join(lines))
