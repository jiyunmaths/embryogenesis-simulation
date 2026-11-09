"""Bounded conditional calibration using only exported early-stage measurements."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
from numba import njit
from scipy.integrate import solve_ivp
from scipy.optimize import differential_evolution
from scipy.special import expit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1]))
import benchmark as bench
from embryo.regulation import RegulatoryNetwork
CONFIG = HERE/'calibration_protocol.json'


def load_inputs(config):
    """No path to the full source table or held-out response data is opened."""
    root=Path(config['input_root']); prep=bench.read(root/'preparation.json')
    if prep['protocol_sha256'] != bench.digest(HERE/'protocol.json'):
        raise ValueError('Original benchmark protocol changed')
    for name,digest in prep['artifacts'].items():
        if bench.digest(root/name)!=digest: raise ValueError('Prepared input changed')
    cells=bench.read(root/'calibration_cells.json')
    split=bench.read(root/'split.json')
    records=[r for r in split['records'] if r['split']=='calibration']
    experiments=sorted({r['Experiment'] for r in records})
    if len(experiments)!=4 or len({r['collection_date'] for r in records})!=4:
        raise ValueError('Expected four early litters with distinct collection dates')
    if {r['Experiment'] for r in cells}-set(experiments):
        raise ValueError('Noncalibration measurement leaked into inputs')
    cells=[r for r in cells if r['TE_ICM']=='ICM']
    return cells,records,experiments


def weighted_median(values,weights):
    order=np.argsort(values);x=np.asarray(values)[order];w=np.asarray(weights)[order]
    return float(x[np.searchsorted(np.cumsum(w),w.sum()/2,side='left')])


def anchors(cells,training,config):
    starts=[r for r in cells if r['Xpoint']=='sp' and r['Experiment'] in training]
    medians={}
    for label in ['EPI','PRE']:
        rows=[r for r in starts if r['Identity.km']==label]
        litters=defaultdict(lambda:defaultdict(int))
        for r in rows:litters[r['Experiment']][r['Embryo_ID']]+=1
        if not rows:raise ValueError('Missing expression anchor class')
        weights=[1/(len(litters)*len(litters[r['Experiment']])*litters[r['Experiment']][r['Embryo_ID']]) for r in rows]
        for channel in ['CH5.ebLogCor','CH4.ebLogCor']:
            medians[label+'_'+channel]=weighted_median([float(r[channel]) for r in rows],weights)
    p=config['parameters']; kinetics=RegulatoryNetwork(np.eye(1),**p)
    gstar=float(kinetics.uniform()[1]);a=config['anchors']
    nlow,nhigh=[a[k]*p['alpha'] for k in ['N_low_over_alpha','N_high_over_alpha']]
    glow,ghigh=[a[k]*gstar for k in ['G_low_over_gstar','G_high_over_gstar']]
    nlo,nhi=medians['PRE_CH5.ebLogCor'],medians['EPI_CH5.ebLogCor']
    glo,ghi=medians['EPI_CH4.ebLogCor'],medians['PRE_CH4.ebLogCor']
    if nhi<=nlo or ghi<=glo:raise ValueError('Expression anchor ordering failed')
    return dict(N_slope=float(np.log(nhigh/nlow)/(nhi-nlo)),N_origin=nlo,N_low=nlow,
                G_slope=float(np.log(ghigh/glow)/(ghi-glo)),G_origin=glo,G_low=glow,
                N_cut=.8*p['alpha']/(1+(2*p['K'])**-4),G_cut=gstar,medians=medians)


def build_groups(cells,records,which,bridge):
    by=defaultdict(list)
    for r in cells:
        if r['Xpoint']=='sp' and r['Experiment'] in which:by[r['Embryo_ID']].append(r)
    groups=[]
    for embryo,rows in sorted(by.items()):
        x=np.array([[float(r['CH5.ebLogCor']),float(r['CH4.ebLogCor'])] for r in rows])
        N=bridge['N_low']*np.exp(bridge['N_slope']*(x[:,0]-bridge['N_origin']))
        G=bridge['G_low']*np.exp(bridge['G_slope']*(x[:,1]-bridge['G_origin']))
        e=rows[0]['Experiment']
        times={r['exposure_hours'] for r in records if r['Experiment']==e}
        if len(times)!=1:raise ValueError('This test requires one exposure duration per litter')
        groups.append(dict(embryo=embryo,experiment=e,N=N,G=G,hours=times.pop()))
    return groups


def target_fractions(cells,records):
    by=defaultdict(list)
    for r in cells:by[r['Embryo_ID']].append(r)
    targets={}
    for e in sorted({r['Experiment'] for r in records}):
        arms={}
        for name in ['Control','PD03_1','initial']:
            ids=([key for key,rr in by.items() if rr[0]['Experiment']==e and rr[0]['Xpoint']=='sp']
                 if name=='initial' else [r['Embryo_ID'] for r in records if r['Experiment']==e and r['Treatment']==name])
            fractions=[]
            for key in ids:
                classes=[r['Identity.km'] for r in by[key]]
                if not set(classes)<={'EPI','PRE','DP','DN'}:raise ValueError('Missing ICM class')
                fractions.append(classes.count('EPI')/len(classes))
            if not fractions:raise ValueError('Missing calibration arm')
            arms[name]=float(np.mean(fractions))
        targets[e]=arms
    return targets


@njit(cache=False)
def rhs_fast(y,r,alpha,K,tg,tf):
    n=(len(y)-1)//2;out=np.empty_like(y);S=r*y[-1]
    for i in range(n):
        N,G=y[i],y[n+i];z=S*G/(K*K)
        out[i]=alpha/(1+z*z)-N
        out[n+i]=(S/(1+N*N)-G)/tg
    out[-1]=(np.mean(y[:n])-y[-1])/tf
    return out


def integrate_adaptive(y0,end,r,config,times=None,tighter=False):
    n=(len(y0)-1)//2;p=config['parameters']
    _,jac=reference_equations(r,config,n)
    def rhs(t,y):
        return rhs_fast(y,r,p['alpha'],p['K'],p['tau_g'],p['tau_f'])
    rtol=config['optimizer_rtol']*(.01 if tighter else 1.)
    atol=config['optimizer_atol']*(.01 if tighter else 1.)
    sol=solve_ivp(rhs,(0,end),y0,method='LSODA',jac=jac,rtol=rtol,atol=atol,t_eval=times)
    if not sol.success or not np.all(np.isfinite(sol.y)) or np.any(sol.y<=0):
        raise ValueError('Adaptive solver failed; no state clipping')
    return sol.y[:,-1] if times is None else sol.y.T


def observation(y,bridge,width):
    n=(len(y)-1)//2;N,G=y[:n],y[n:2*n]
    return float(np.mean(expit(np.log(N/bridge['N_cut'])/width)*expit(np.log(bridge['G_cut']/G)/width)))


def initial(group,parameters,ligand_factor):
    _,_,gn,gg=np.exp(parameters)
    N,G=group['N']*gn,group['G']*gg
    return np.r_[N,G,ligand_factor*np.mean(N)]


def simulate(parameters,groups,bridge,config,width=None,ligand_factor=1.):
    rate,signal,_,_=np.exp(parameters);p=config['parameters'];by=defaultdict(lambda:defaultdict(list))
    width=config['observation_log_width'] if width is None else width
    for g in groups:
        y0=initial(g,parameters,ligand_factor)
        by[g['experiment']]['initial'].append(observation(y0,bridge,width))
        for arm,r in [('Control',1.),('PD03_1',signal)]:
            y=integrate_adaptive(y0,g['hours']*rate,r,config)
            by[g['experiment']][arm].append(observation(y,bridge,width))
            n=len(g['N'])
            by[g['experiment']][arm+'_hard'].append(float(np.mean((y[:n]>bridge['N_cut']) & (y[n:2*n]<bridge['G_cut']))))
    return {e:{a:float(np.mean(v)) for a,v in arms.items()} for e,arms in by.items()}


def discrepancies(predicted,targets):
    rows=[]
    for e,p in predicted.items():
        t=targets[e];errors={a:p[a]-t[a] for a in ['initial','Control','PD03_1']}
        rows.append(dict(experiment=e,predicted=p,observed=t,errors=errors,
            effect_predicted=p['PD03_1']-p['Control'],effect_observed=t['PD03_1']-t['Control'],
            effect_error=errors['PD03_1']-errors['Control']))
    return rows


def objective(parameters,groups,bridge,targets,config):
    pred=simulate(parameters,groups,bridge,config)
    return float(np.mean([(p[a]-targets[e][a])**2 for e,p in pred.items() for a in ['initial','Control','PD03_1']]))


def fit(training,cells,records,targets,config,root,key):
    bridge=anchors(cells,training,config);groups=build_groups(cells,records,training,bridge)
    bounds=np.log(np.asarray(config['positive_bounds']));trace=[];searches=[]
    def loss(x):
        result=objective(x,groups,bridge,targets,config);trace.append([*map(float,x),result]);return result
    for seed in config['optimizer']['seeds']:
        start=time.monotonic()
        r=differential_evolution(loss,bounds,seed=seed,maxiter=config['optimizer']['maxiter'],
            popsize=config['optimizer']['popsize'],polish=False,tol=0,atol=0,workers=1)
        searches.append(dict(seed=seed,loss=float(r.fun),parameters=np.exp(r.x).tolist(),log_parameters=r.x.tolist(),
                             evaluations=int(r.nfev),termination=str(r.message),seconds=time.monotonic()-start))
    best=min(searches,key=lambda r:r['loss']);pred=simulate(best['log_parameters'],groups,bridge,config)
    result=dict(training=training,bridge=bridge,searches=searches,best=best,comparisons=discrepancies(pred,targets))
    np.savez_compressed(root/(key+'_objective.npz'),trace=np.asarray(trace))
    (root/(key+'.json')).write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    return result


def reference_equations(r,config,n):
    p=config['parameters'];alpha,K,tg,tf=[p[k] for k in ['alpha','K','tau_g','tau_f']]
    def rhs(t,y):
        N,G,F=y[:n],y[n:2*n],y[-1];S=r*F;z=S*G/K**2
        return np.r_[alpha/(1+z*z)-N,(S/(1+N*N)-G)/tg,(N.mean()-F)/tf]
    def jac(t,y):
        N,G,F=y[:n],y[n:2*n],y[-1];S=r*F;z=S*G/K**2
        slope=-2*alpha*z/(1+z*z)**2/K**2
        j=np.zeros((2*n+1,2*n+1));ix=np.arange(n)
        j[ix,ix]=-1;j[ix,n+ix]=slope*S;j[ix,-1]=slope*G*r
        j[n+ix,ix]=-2*S*N/(1+N*N)**2/tg;j[n+ix,n+ix]=-1/tg;j[n+ix,-1]=r/(1+N*N)/tg
        j[-1,:n]=1/(n*tf);j[-1,-1]=-1/tf
        return j
    return rhs,jac


def references(parameters,groups,bridge,config):
    rate,signal,*_=np.exp(parameters);p=config['parameters'];out=[]
    for group in groups:
        y0=initial(group,parameters,1.);end=group['hours']*rate;n=len(group['N']);times=np.linspace(0,end,13)
        for arm,r in [('Control',1.),('PD03_1',signal)]:
            rhs,jac=reference_equations(r,config,n)
            sols={}
            for method in ['Radau','BDF']:
                sol=solve_ivp(rhs,(0,end),y0,method=method,jac=jac,t_eval=times,
                    rtol=config['reference_rtol'],atol=config['reference_atol'],max_step=.05)
                if not sol.success or np.any(sol.y<=0):raise ValueError('Reference failed')
                sols[method]=sol.y.T
            for name,tighter in [('LSODA',False),('LSODA_tighter',True)]:
                sols[name]=integrate_adaptive(y0,end,r,config,times=times,tighter=tighter)
            errors={name:float(np.max(abs(np.log(y)-np.log(sols['Radau'])))) for name,y in sols.items()}
            fractions={name:observation(y[-1],bridge,config['observation_log_width']) for name,y in sols.items()}
            fraction_error=max(fractions.values())-min(fractions.values())
            out.append(dict(embryo=group['embryo'],arm=arm,log_errors=errors,fractions=fractions,
                            fraction_error=fraction_error,passed=max(errors.values())<=config['limits']['solver_log'] and fraction_error<=config['limits']['fraction_numerical']))
    return out


def passed(comparisons,config):
    l=config['limits']
    return all(abs(r['errors']['initial'])<=l['initial_absolute'] and
               max(abs(r['errors']['Control']),abs(r['errors']['PD03_1']))<=l['arm_absolute'] and
               abs(r['effect_error'])<=l['effect_absolute'] for r in comparisons)


def fit_fold(excluded,experiments,cells,records,targets,config,root):
    training=[e for e in experiments if e!=excluded]
    f=fit(training,cells,records,targets,config,root,'fold_'+excluded)
    groups=build_groups(cells,records,[excluded],f['bridge'])
    prediction=simulate(f['best']['log_parameters'],groups,f['bridge'],config)
    return dict(excluded=excluded,best=f['best'],comparison=discrepancies(prediction,targets),
                references=references(f['best']['log_parameters'],groups,f['bridge'],config))


def status(root,stage,**details):
    (root/'status.json').write_text(json.dumps(dict(stage=stage,**details),indent=2)+'\n')


def run(config):
    preflight=bench.read(HERE/'calibration_preflight.json')
    if not preflight['passed'] or preflight['config_sha256']!=bench.digest(CONFIG) or preflight['code_sha256']!=bench.digest(Path(__file__)):
        raise ValueError('Passing current-source preflight required')
    root=Path(config['root']);root.mkdir(parents=True,exist_ok=False)
    cells,records,experiments=load_inputs(config);targets=target_fractions(cells,records)
    pins=[CONFIG,HERE/'CALIBRATION.md',Path(__file__),HERE/'benchmark.py',HERE/'protocol.json',HERE/'calibration_preflight.json',HERE/'calibration_tests.txt',
          HERE.parents[1]/'tests/test_stage_response_calibration.py',HERE.parents[1]/'embryo/regulation.py']
    pins += [Path(config['input_root'])/name for name in ['calibration_cells.json','calibration_embryos.json','split.json','preparation.json']]
    hashes={str(p):bench.digest(p) for p in pins}
    bench.write_new(root/'protocol.json',dict(config=config,pins=hashes,experiments=experiments))
    status(root,'fitting_full');begin=time.monotonic()
    full=fit(experiments,cells,records,targets,config,root,'full');x=full['best']['log_parameters']
    groups=build_groups(cells,records,experiments,full['bridge'])
    status(root,'reference_full',elapsed_seconds=time.monotonic()-begin)
    checks=references(x,groups,full['bridge'],config);folds=[]
    status(root,'cross_validation',completed=0,of=4,elapsed_seconds=time.monotonic()-begin)
    with ProcessPoolExecutor(max_workers=config['cross_validation_workers']) as pool:
        pending={pool.submit(fit_fold,e,experiments,cells,records,targets,config,root):e for e in experiments}
        for future in as_completed(pending):
            folds.append(future.result())
            status(root,'cross_validation',completed=len(folds),of=4,elapsed_seconds=time.monotonic()-begin)
    folds.sort(key=lambda f:f['excluded'])
    status(root,'boundary_profiles',elapsed_seconds=time.monotonic()-begin)
    profiles=[];bounds=np.log(np.asarray(config['positive_bounds']));bridge=full['bridge']
    for index in [0,1]:
        for side in [0,1]:
            value=bounds[index,side];free=[i for i in range(4) if i!=index]
            def loss(q):
                xx=np.empty(4);xx[index]=value;xx[free]=q
                return objective(xx,groups,bridge,targets,config)
            opt=config['profile_optimizer']
            r=differential_evolution(loss,bounds[free],seed=opt['seed'],maxiter=opt['maxiter'],popsize=opt['popsize'],polish=False,tol=0,atol=0)
            profiles.append(dict(parameter=config['log_parameter_names'][index],fixed=float(np.exp(value)),loss=float(r.fun),
                remaining_parameters=np.exp(r.x).tolist(),evaluations=int(r.nfev),
                near_optimal=bool(r.fun<=full['best']['loss']+config['near_optimal_loss_increment'])))
    baseline=simulate(x,groups,bridge,config);sensitivity=[]
    for factor in config['sensitivities']['initial_ligand_factors']:
        pred=simulate(x,groups,bridge,config,ligand_factor=factor)
        sensitivity.append(dict(kind='initial_ligand',value=factor,comparisons=discrepancies(pred,targets)))
    for width in config['sensitivities']['observation_widths']:
        pred=simulate(x,groups,bridge,config,width=width)
        sensitivity.append(dict(kind='observation_width',value=width,comparisons=discrepancies(pred,targets)))
    unique=[];seen=set()
    for r in cells:
        key=tuple(sorted(r.items()))
        if key not in seen:unique.append(r);seen.add(key)
    unique_targets=target_fractions(unique,records)
    sensitivity.append(dict(kind='exact_duplicate_removed',value=len(cells)-len(unique),comparisons=discrepancies(baseline,unique_targets)))
    for item in sensitivity:
        item['maximum_endpoint_change']=max(abs(row['predicted'][arm]-baseline[row['experiment']][arm]) for row in item['comparisons'] for arm in ['Control','PD03_1'])
    numerical=all(r['passed'] for r in checks) and all(r['passed'] for f in folds for r in f['references'])
    cv=[r for f in folds for r in f['comparison']]
    result=dict(full_fit=full,full_references=checks,folds=folds,boundary_profiles=profiles,sensitivities=sensitivity,
        numerical_passed=numerical,training_passed=passed(full['comparisons'],config),cross_validation_passed=passed(cv,config),
        sensitivity_passed=all(item['maximum_endpoint_change']<=.1 and passed(item['comparisons'],config) for item in sensitivity),
        weak_constraint_flag=any(p['near_optimal'] for p in profiles),
        late_evaluation_allowed=False,heldout_outcomes_opened=False,developmental_histories_added=0,
        seconds=time.monotonic()-begin)
    for path,expected in hashes.items():
        if bench.digest(path)!=expected:raise ValueError('Pinned source changed during fitting')
    bench.write_new(root/'result.json',result)
    status(root,'complete',seconds=result['seconds'],numerical_passed=numerical,training_passed=result['training_passed'],cross_validation_passed=result['cross_validation_passed'],late_evaluation_allowed=False)
    print(json.dumps({k:v for k,v in result.items() if k not in ['full_fit','full_references','folds','boundary_profiles','sensitivities']},indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.parse_args()
    config=bench.read(CONFIG)
    try:run(config)
    except Exception:
        import traceback
        root=Path(config['root'])
        if root.exists() and not (root/'result.json').exists():
            (root/'failure.json').write_text(json.dumps(dict(error=traceback.format_exc()),indent=2)+'\n')
        raise
