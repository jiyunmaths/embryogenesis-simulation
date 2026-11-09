"""Grid calibration of bounded initial states with dynamic ligand; early data only."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import itertools
import json
from pathlib import Path
import sys
import time
import traceback

import numpy as np
from scipy.integrate import solve_ivp

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import calibrate as old
import observation_bridge as bridge

CONFIG=HERE/'bounded_response_protocol.json'


def write(path, data):
    path=Path(path); temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    temporary.replace(path)


def grids(cfg):
    return (np.geomspace(*cfg['rate_bounds'],cfg['grid_size']),
            np.geomspace(*cfg['reception_bounds'],cfg['grid_size']))


def make_groups(cells, records, mapping, widths):
    groups=[]
    starts=[r for r in cells if r['Xpoint']=='sp']
    for embryo in sorted({r['Embryo_ID'] for r in starts}):
        rows=[r for r in starts if r['Embryo_ID']==embryo]
        state=bridge.bounded_states(bridge.arrays(rows)[0],mapping,widths)
        e=rows[0]['Experiment'];hours={r['exposure_hours'] for r in records if r['Experiment']==e}
        if len(hours)!=1: raise ValueError('Ambiguous exposure duration')
        groups.append(dict(embryo=embryo,experiment=e,hours=hours.pop(),
                           y0=np.r_[state[:,0],state[:,1],state[:,0].mean()]))
    return groups


def integrate(group,r,times,cfg,method='LSODA'):
    y0=group['y0'];n=(len(y0)-1)//2;p=cfg['parameters']
    ref_rhs,jac=old.reference_equations(r,cfg,n)
    def fast(t,y): return old.rhs_fast(y,r,p['alpha'],p['K'],p['tau_g'],p['tau_f'])
    sol=solve_ivp(fast if method=='LSODA' else ref_rhs,(0,float(times[-1])),y0,
                  t_eval=times,method=method,jac=jac,rtol=cfg['rtol'],atol=cfg['atol'],
                  max_step=np.inf if method=='LSODA' else .05)
    if not sol.success or not np.isfinite(sol.y).all() or sol.y.min() < -1e-9 or sol.y.max()>p['alpha']+1e-9:
        raise ValueError('Integration failed or left invariant box: '+sol.message)
    return sol.y.T


def fraction(states,cut_factors=(1.,1.)):
    y=np.atleast_2d(states);n=(y.shape[1]-1)//2
    nc,gc=bridge.model_cuts()*cut_factors
    return np.mean((y[:,:n]>nc)&(y[:,n:2*n]<gc),axis=1)


def family(job,cells,records,experiments,cfg,root):
    key,excluded,widths=job;begin=time.monotonic()
    training=[e for e in experiments if e!=excluded]
    mapping=bridge.fit([r for r in cells if r['Xpoint']=='sp' and r['Experiment'] in training])
    groups=make_groups(cells,records,mapping,widths);rates,signals=grids(cfg)
    # dimensions: litter, clock, reception, control/drug
    predicted=np.zeros((len(experiments),len(rates),len(signals),2));initial=np.zeros(len(experiments))
    for group in groups:
        ei=experiments.index(group['experiment']);times=rates*group['hours']
        control=fraction(integrate(group,1.,times,cfg))
        predicted[ei,:,:,0]+=control[:,None]
        initial[ei]+=fraction(group['y0'])[0]
        for ri,r in enumerate(signals):
            predicted[ei,:,ri,1]+=control if r==1. else fraction(integrate(group,r,times,cfg))
    for ei,e in enumerate(experiments):
        count=sum(g['experiment']==e for g in groups)
        predicted[ei]/=count;initial[ei]/=count
    np.savez_compressed(root/(key+'.npz'),predicted=predicted,initial=initial,rates=rates,signals=signals)
    result=dict(key=key,excluded=excluded,widths=list(widths),training=training,mapping=mapping,
                seconds=time.monotonic()-begin,grid_sha256=bridge.digest(root/(key+'.npz')))
    write(root/(key+'.json'),result)
    return result


def losses(predicted,training_indices,observed):
    return np.mean((predicted[training_indices]-observed[training_indices,None,None,:])**2,axis=(0,3))


def choose_grid(loss):
    ties=np.argwhere(np.isclose(loss,loss.min(),atol=1e-14,rtol=0))
    center=(np.array(loss.shape)-1)/2
    return tuple(map(int,min(ties,key=lambda x:(float(np.sum((x-center)**2)),*x))))


def comparisons(predicted,initial,experiments,targets,indices,ij):
    i,j=ij
    return old.discrepancies({experiments[e]:dict(initial=float(initial[e]),Control=float(predicted[e,i,j,0]),
                            PD03_1=float(predicted[e,i,j,1])) for e in indices},targets)


def selected_references(label,selected,cells,records,experiments,cfg,root):
    meta=selected['family'];rate,r=selected['parameters']
    groups=make_groups(cells,records,meta['mapping'],meta['widths'])
    if meta['excluded'] is not None:groups=[g for g in groups if g['experiment']==meta['excluded']]
    rows=[];saved={};sens={};cut_factors=list(itertools.product(cfg['endpoint_cut_factors'],repeat=2))
    for g in groups:
        times=np.linspace(0,g['hours']*rate,13)
        for arm,reception in [('Control',1.),('PD03_1',r)]:
            sols={method:integrate(g,reception,times,cfg,method) for method in ['LSODA','Radau','BDF']}
            fs={m:float(fraction(y[-1])[0]) for m,y in sols.items()}
            scaled=max(float(np.max(abs(y-sols['Radau'])))/cfg['parameters']['alpha'] for y in sols.values())
            log_floor=max(float(np.max(abs(np.log(np.maximum(y,1e-10))-np.log(np.maximum(sols['Radau'],1e-10))))) for y in sols.values())
            row=dict(embryo=g['embryo'],experiment=g['experiment'],arm=arm,fractions=fs,
                     max_scaled_state_error=scaled,max_log_floor_error=log_floor,
                     minimum_state=min(float(y.min()) for y in sols.values()),
                     passed=scaled<=cfg['limits']['state_scaled'] and max(fs.values())-min(fs.values())<=cfg['limits']['fraction_numerical'])
            rows.append(row)
            for method,y in sols.items(): saved[g['embryo']+'_'+arm+'_'+method]=y
            for factors in cut_factors:
                sens.setdefault(str(factors),{}).setdefault(g['experiment'],{}).setdefault(arm,[]).append(float(fraction(sols['LSODA'][-1],factors)[0]))
    np.savez_compressed(root/(label+'_references.npz'),**saved)
    sensitivity={s:{e:{arm:float(np.mean(v)) for arm,v in arms.items()} for e,arms in groups.items()} for s,groups in sens.items()}
    return dict(rows=rows,endpoint_cut_sensitivities=sensitivity,
                arrays_sha256=bridge.digest(root/(label+'_references.npz')))


def summarize(all_families,cells,records,experiments,targets,cfg,root):
    rates,signals=grids(cfg);observed=np.array([[targets[e][a] for a in ['Control','PD03_1']] for e in experiments])
    results=[]
    for excluded in [None]+experiments:
        train=[i for i,e in enumerate(experiments) if e!=excluded]
        test=list(range(len(experiments))) if excluded is None else [experiments.index(excluded)]
        candidates=[]
        for f in all_families:
            if f['excluded']!=excluded:continue
            with np.load(root/(f['key']+'.npz')) as d:pred=d['predicted'];initial=d['initial']
            loss=losses(pred,train,observed);ij=choose_grid(loss)
            candidates.append(dict(family=f,loss=float(loss[ij]),indices=list(ij),
                parameters=[float(rates[ij[0]]),float(signals[ij[1]])],
                training_comparisons=comparisons(pred,initial,experiments,targets,train,ij),
                test_comparisons=comparisons(pred,initial,experiments,targets,test,ij)))
        selected=min(candidates,key=lambda f:(f['loss'],*f['family']['widths']))
        near=[];near_pass=True
        for candidate in candidates:
            f=candidate['family']
            with np.load(root/(f['key']+'.npz')) as d:pred=d['predicted'];initial=d['initial']
            loss=losses(pred,train,observed);mask=loss<=selected['loss']+cfg['near_optimal_loss_increment'];ij=np.argwhere(mask)
            if not len(ij):continue
            pp=pred[test][:,mask,:];obs=observed[test,None,:];effect=pp[:,:,1]-pp[:,:,0]
            arm_error=float(np.max(abs(pp-obs)));effect_error=float(np.max(abs(effect-(obs[:,:,1]-obs[:,:,0]))))
            init_error=float(np.max(abs(initial[test]-[targets[experiments[i]]['initial'] for i in test])))
            near_pass &= arm_error<=.1 and effect_error<=.1 and init_error<=.1
            near.append(dict(widths=f['widths'],candidates=len(ij),rate_range=[float(rates[ij[:,0]].min()),float(rates[ij[:,0]].max())],
                signal_range=[float(signals[ij[:,1]].min()),float(signals[ij[:,1]].max())],
                touches_boundary=bool(np.any((ij==0)|(ij==cfg['grid_size']-1))),
                endpoint_ranges={experiments[e]:dict(Control=[float(pp[q,:,0].min()),float(pp[q,:,0].max())],
                    PD03_1=[float(pp[q,:,1].min()),float(pp[q,:,1].max())]) for q,e in enumerate(test)},
                max_test_arm_error=arm_error,max_test_effect_error=effect_error))
        label='full' if excluded is None else 'fold_'+excluded
        write(root/'status.json',dict(stage='references',current=label,completed_fits=len(results),of=5))
        refs=selected_references(label,selected,cells,records,experiments,cfg,root)
        sensitivity=[]
        for factors,by_e in refs['endpoint_cut_sensitivities'].items():
            pred={e:dict(p,initial=next(row['predicted']['initial'] for row in selected['test_comparisons'] if row['experiment']==e)) for e,p in by_e.items()}
            rr=old.discrepancies(pred,targets)
            sensitivity.append(dict(cut_factors=factors,comparisons=rr,passed=old.passed(rr,cfg)))
        # Check scored solver predictions actually reproduce the selected saved grid.
        grid_match=all(abs(np.mean([r['fractions']['LSODA'] for r in refs['rows'] if r['experiment']==row['experiment'] and r['arm']==arm])-row['predicted'][arm])<=cfg['limits']['fraction_numerical']
                       for row in selected['test_comparisons'] for arm in ['Control','PD03_1'])
        item=dict(excluded=excluded,selected=selected,family_optima=candidates,near_optimal=near,
                  near_optimal_test_passed=bool(near_pass),references=refs,grid_endpoint_reproduced=bool(grid_match),
                  threshold_sensitivities=sensitivity,threshold_sensitivity_passed=all(s['passed'] for s in sensitivity))
        write(root/(label+'_assessment.json'),item);results.append(item)
    cv=[r for item in results[1:] for r in item['selected']['test_comparisons']]
    baselines=[]
    for e in experiments:
        train=[ee for ee in experiments if ee!=e];hours={ee:next(r['exposure_hours'] for r in records if r['Experiment']==ee) for ee in experiments}
        effects=np.array([targets[ee]['PD03_1']-targets[ee]['Control'] for ee in train])
        coef=np.linalg.lstsq(np.array([[1.,hours[ee]] for ee in train]),effects,rcond=None)[0]
        baselines.append(dict(experiment=e,observed=targets[e]['PD03_1']-targets[e]['Control'],zero=0.,
                              constant=float(effects.mean()),duration=float(np.clip(coef@[1.,hours[e]],-1,1))))
    seen=set();unique=[]
    for row in cells:
        key=tuple(sorted(row.items()))
        if key not in seen: unique.append(row);seen.add(key)
    dedup_targets=old.target_fractions(unique,records)
    dedup=[old.discrepancies({r['experiment']:r['predicted'] for r in item['selected']['test_comparisons']},dedup_targets) for item in results]
    return dict(fits=results,cv_comparisons=cv,baselines=baselines,
        baseline_effect_MAE={a:float(np.mean([abs(r[a]-r['observed']) for r in baselines])) for a in ['zero','constant','duration']},
        cv_effect_MAE=float(np.mean([abs(r['effect_error']) for r in cv])),
        training_passed=old.passed(results[0]['selected']['training_comparisons'],cfg),cross_validation_passed=old.passed(cv,cfg),
        numerical_passed=all(f['grid_endpoint_reproduced'] and all(r['passed'] for r in f['references']['rows']) for f in results),
        near_optimal_cv_passed=all(f['near_optimal_test_passed'] for f in results[1:]),
        threshold_sensitivity_passed=all(f['threshold_sensitivity_passed'] for f in results),
        duplicate_sensitivity=dict(rows_removed=len(cells)-len(unique),comparisons=dedup),late_evaluation_allowed=False)


def run():
    cfg=bridge.read(CONFIG);root=Path(cfg['root']);root.mkdir(parents=True,exist_ok=False)
    files=[Path(__file__),CONFIG,HERE/'BOUNDED_RESPONSE.md',HERE/'calibrate.py',HERE/'benchmark.py',HERE/'observation_bridge.py',HERE/'OBSERVATION_BRIDGE.md',HERE/'protocol.json',
           HERE.parents[1]/'embryo/regulation.py',HERE.parents[1]/'tests/test_bounded_response.py']
    files += [Path(cfg['input_root'])/n for n in ['calibration_cells.json','calibration_embryos.json','preparation.json','split.json']]
    pins={str(p):bridge.digest(p) for p in files}
    bridge.write_new(root/'registration.json',dict(config=cfg,source_hashes=pins,registered_utc=datetime.now(timezone.utc).isoformat()))
    start=time.monotonic()
    try:
        cells,records,experiments=old.load_inputs(cfg);targets=old.target_fractions(cells,records)
        jobs=[(('full' if e is None else 'fold_'+e)+f'_w{i}{j}',e,(wn,wg)) for e in [None]+experiments
              for i,wn in enumerate(cfg['width_factors']) for j,wg in enumerate(cfg['width_factors'])]
        write(root/'status.json',dict(stage='grid',completed=0,of=len(jobs),workers=cfg['workers']))
        families=[]
        with ProcessPoolExecutor(max_workers=cfg['workers']) as pool:
            pending=[pool.submit(family,job,cells,records,experiments,cfg,root) for job in jobs]
            for f in as_completed(pending):
                result=f.result();families.append(result)
                write(root/'status.json',dict(stage='grid',completed=len(families),of=len(jobs),elapsed_seconds=time.monotonic()-start,
                      last=result['key'],last_family_seconds=result['seconds']))
                print(f"{len(families)}/{len(jobs)} {result['key']} {result['seconds']:.1f}s",flush=True)
        results=summarize(families,cells,records,experiments,targets,cfg,root)
        if any(bridge.digest(p)!=h for p,h in pins.items()):raise ValueError('Pinned source changed')
        results.update(status='complete',seconds=time.monotonic()-start,heldout_outcomes_opened=False)
        bridge.write_new(root/'result.json',results)
        write(root/'status.json',{k:v for k,v in results.items() if k not in ['fits','cv_comparisons','baselines','duplicate_sensitivity']})
        print(json.dumps(bridge.read(root/'status.json'),indent=2),flush=True)
    except Exception:
        write(root/'failure.json',dict(traceback=traceback.format_exc(),seconds=time.monotonic()-start));raise


if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    run()
