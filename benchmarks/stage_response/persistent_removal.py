"""Fixed-cohort, shared-pool removal with common-preparation cue controls."""
from __future__ import annotations
import copy,json,multiprocessing,os,shutil,time
from concurrent.futures import ProcessPoolExecutor,as_completed
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from embryo.formation_assay import VectorReception,activity_bands,cue_vector
from embryo.network_formation import REPO,digest,initial,make_model,read,require,write_new
from embryo.population_intervention import removal_map,resize_shared_state,response_readout


def tasks(spec):
    require(spec['version']=='persistent-removal-v1' and spec['cells']==16 and spec['sigma']==.03 and spec['seeds']==list(range(11001,11013)),'Changed bounded cohort')
    require(spec['context']=='well_mixed' and spec['policies']==['retained','withdrawn'] and spec['arms']==['remove_N','remove_coactive','untouched'],'Changed matched arms')
    require(spec['prepare_interval']==[0.,100.] and spec['follow_interval']==[100.,300.] and spec['late_interval']==[280.,300.] and spec['max_step']==.25 and spec['workers']==2,'Changed windows or execution')
    require(spec['variants']=={v:dict(method=v,rtol=1e-13,atol=1e-16) for v in ['BDF','Radau']},'Changed numerical policy')
    require(spec['limits']==dict(normalized_path=1e-7,positive_log_path=1e-5,log_floor=1e-8,physical_box=1e-12,budget=1e-9,uniformity=1e-8),'Changed numerical gates')
    prep=[];follow=[];zeros=[]
    for variant in spec['variants']:
        for seed in spec['seeds']:
            parent=f'prep-s{seed}-{variant}';prep.append(dict(key=parent,phase='prepare',seed=seed,variant=variant))
            for policy in spec['policies']:
                for arm in spec['arms']:follow.append(dict(key=f'follow-s{seed}-{variant}-{policy}-{arm}',phase='follow',seed=seed,variant=variant,prep=parent,policy=policy,arm=arm))
        parent=f'prep-zero-{variant}';zeros.append(dict(key=parent,phase='source_zero',seed=None,variant=variant));follow.append(dict(key=f'follow-zero-{variant}',phase='follow',seed=None,variant=variant,prep=parent,policy='retained',arm='untouched'))
    require((len(prep),len(follow),len(zeros))==(24,146,2),'Unexpected execution budget');return dict(prepare=prep,follow=follow,source_zero=zeros)


def load(root,key):
    with np.load(Path(root)/'cases'/f'{key}.npz',allow_pickle=False) as archive:return {k:archive[k] for k in archive.files}


def model(cfg,n,weights):
    c=copy.deepcopy(cfg);c['cells']=n;return VectorReception(c,'well_mixed',weights)


def fork_data(task,cfg,spec,root):
    n=spec['cells'];full,raw,centered=cue_vector(cfg,task['seed'],spec['sigma'] if task['seed'] is not None else 0.)
    if task['phase'] in ['prepare','source_zero']:
        if task['phase']=='prepare':y0=initial(cfg,'well_mixed','uniform')
        else:
            source=Path(spec['parent_root'])/'cases'/f"well_mixed-a0000-szero-{task['variant']}-suffix.npz"
            with np.load(source,allow_pickle=False) as archive:y0=archive['state'][-1].copy()
        return dict(state=y0,active_weights=full.copy(),original_ids=np.arange(n),removed_ids=np.array([],dtype=int),removed_ligand_amount=0.,initial_codes=activity_bands(y0[:4*n].reshape(n,4)[:,:2]/make_model(cfg,'well_mixed',1).cell.upper_bounds[:2]),original_N_count=0,eligible=False,full_weights=full,raw_draw=raw,centered_draw=centered)
    prep=load(root,task['prep']);mapping=removal_map(prep['state'][-1],make_model(cfg,'well_mixed',1).cell.upper_bounds,task['arm']);fork=resize_shared_state(prep['state'][-1],full,mapping,task['policy']=='retained')
    return dict(fork,full_weights=full,raw_draw=raw,centered_draw=centered)


def solve(task,cfg,spec,root):
    started=time.perf_counter();fork=fork_data(task,cfg,spec,root);y0=fork.pop('state');n=len(fork['original_ids']);m=model(cfg,n,fork['active_weights']);variant=spec['variants'][task['variant']]
    if task['phase']=='source_zero':times=np.array([100.]);states=y0[None,:];internal_times=times;internal=states;stats=dict(nfev=0,njev=0,nlu=0,solver=None)
    else:
        begin,end=spec['prepare_interval'] if task['phase']=='prepare' else spec['follow_interval'];times=np.linspace(begin,end,round((end-begin)/spec['max_step'])+1)
        sol=solve_ivp(m.rhs,(begin,end),y0,method=variant['method'],rtol=variant['rtol'],atol=variant['atol'],jac=m.jacobian,max_step=spec['max_step'],dense_output=True)
        require(sol.success and sol.t[-1]==end,task['key']+': '+sol.message);states=sol.sol(times).T;states[0]=sol.y[:,0];states[-1]=sol.y[:,-1];internal_times=sol.t;internal=sol.y.T;stats=dict(nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,solver=variant)
    require(np.isfinite(states).all() and np.isfinite(internal).all(),'Nonfinite path');path=Path(root)/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve saved case')
    np.savez_compressed(path,times=times,state=states,internal_times=internal_times,internal_state=internal,initial=y0,**fork)
    record=dict(task,**stats,n_survivors=n,removed_count=len(fork['removed_ids']),success=True,seconds=time.perf_counter()-started,sha256=digest(path));write_new(path.with_suffix('.json'),record);return record


def assess_case(task,cfg,spec,root):
    data=load(root,task['key']);fork=fork_data(task,cfg,spec,root);n=len(fork['original_ids']);m=model(cfg,n,fork['active_weights']);checks=[];L=spec['limits'];key=task['key']
    def gate(label,value,limit):checks.append(dict(name=key+':'+label,value=float(value),limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    y0=fork.pop('state');gate('initial',float(not all(np.array_equal(y0,x) for x in [data['initial'],data['state'][0],data['internal_state'][0]])),0.)
    for name,wanted in fork.items():gate('metadata-'+name,float(not np.array_equal(data[name],wanted)),0.)
    if task['phase']=='source_zero':grid=np.array([100.])
    else:
        a,b=spec['prepare_interval'] if task['phase']=='prepare' else spec['follow_interval'];grid=np.linspace(a,b,round((b-a)/spec['max_step'])+1)
    gate('grid',float(not np.array_equal(data['times'],grid)),0.);gate('endpoints',float(not np.array_equal(data['state'][-1],data['internal_state'][-1])),0.)
    gate('internal-order',float(not np.all(np.diff(data['internal_times'])>0)),0.);gate('step',max(0.,float(np.diff(data['internal_times']).max(initial=0.)-.25-1e-12)),0.)
    for label,z in [('internal',data['internal_state']),('sampled',data['state'])]:
        size=m.n_variables;gate('box-'+label,max(0.,float(np.max(-z[:,:size]/m.upper_bounds)),float(np.max(z[:,:size]/m.upper_bounds-1))),L['physical_box'])
        amount=n*z[:,4*n];origin=16*cfg['initial_ligand_concentration'];P,D=z[:,-2],z[:,-1];removed=float(data['removed_ligand_amount']);den=np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D),np.full(len(z),removed)])
        gate('budget-'+label,np.max(abs(amount-origin-P+D+removed)/den),L['budget'])
    if task['variant']=='Radau':
        other=load(root,key.replace('-Radau','-BDF'));same_ids=np.array_equal(data['original_ids'],other['original_ids']);gate('method-map',float(not same_ids),0.)
        if same_ids:
            size=m.n_variables;left,right=data['state'][:,:size],other['state'][:,:size];gate('path',np.max(abs(left-right)/m.upper_bounds),L['normalized_path']);eligible=(left>L['log_floor']*m.upper_bounds)&(right>L['log_floor']*m.upper_bounds);gate('positive-log',np.max(abs(np.log(left[eligible])-np.log(right[eligible])),initial=0.),L['positive_log_path'])
    B=make_model(cfg,'well_mixed',1).cell.upper_bounds
    if task['phase']=='follow':out=response_readout(data['times'],data['state'],data['original_ids'],data['initial_codes'],int(data['original_N_count']),B)
    else:
        provisional=response_readout(data['times'],data['state'],data['original_ids'],data['initial_codes'],0,B,late_begin=80.)
        out={k:provisional[k] for k in ['final_GNRE','final_ligand','final_band_codes','final_band_counts','late_minimum_band_counts','late_maximum_band_counts','late_band_stable_cells','stable_N_ids','opposing_contrast']}
    if task['seed'] is None:gate('uniformity',np.max(np.ptp(data['state'][:,:4*n].reshape(-1,n,4)/B,axis=1)),L['uniformity'])
    if task['phase']=='follow' and task['variant']=='Radau' and same_ids:
        ref=response_readout(other['times'],other['state'],other['original_ids'],other['initial_codes'],int(other['original_N_count']),B)
        names=['final_band_codes','late_minimum_band_counts','late_maximum_band_counts','late_band_stable_cells','new_N_ids','lost_N_ids','stable_N_ids','nearest_count_restored','opposing_contrast'];gate('outcome-agreement',float(any(out[k]!=ref[k] for k in names)),0.)
    return checks,out


def preparation_gate(cfg,spec,root,plan):
    checks=[];B=make_model(cfg,'well_mixed',1).cell.upper_bounds
    for task in plan['prepare']+plan['source_zero']:
        local,_=assess_case(task,cfg,spec,root);checks+=local
        if task['phase']=='prepare':
            data=load(root,task['key']);mapping=removal_map(data['state'][-1],B,'remove_coactive')
            if task['variant']=='Radau':
                other=load(root,task['key'].replace('-Radau','-BDF'));own=activity_bands(data['state'][-1,:64].reshape(16,4)[:,:2]/B[:2]);ref=activity_bands(other['state'][-1,:64].reshape(16,4)[:,:2]/B[:2]);checks.append(dict(name=task['key']+':preparation-map-agreement',value=float(not np.array_equal(own,ref)),limit=0.,passed=bool(np.array_equal(own,ref))))
    return checks


def summarize(cfg,spec,root,plan,records):
    checks=[];preps=[];outcomes=[]
    for task in plan['prepare']+plan['source_zero']+plan['follow']:
        local,readout=assess_case(task,cfg,spec,root);checks+=local;data=load(root,task['key']);entry=dict(task,**readout,original_ids=data['original_ids'].tolist(),removed_ids=data['removed_ids'].tolist(),active_weights=data['active_weights'].tolist(),full_weights=data['full_weights'].tolist(),removed_ligand_amount=float(data['removed_ligand_amount']))
        if task['phase']=='follow':
            entry['replacement_ratio']=entry['new_N_count']/entry['original_N_count'] if task['arm']=='remove_N' and entry['original_N_count']>0 else None;outcomes.append(entry)
        else:preps.append(entry)
    for row in outcomes:
        untouched=next(o for o in outcomes if (o['seed'],o['variant'],o['policy'],o['arm'])==(row['seed'],row['variant'],row['policy'],'untouched'))
        matched=[i for i in untouched['new_N_ids'] if i in row['original_ids']];row['untouched_new_N_on_same_survivors']=matched;row['excess_new_N_count']=row['new_N_count']-len(matched)
    groups=[];paired=[]
    for variant in spec['variants']:
        for policy in spec['policies']:
            for arm in spec['arms']:
                selected=[o for o in outcomes if o['seed'] is not None and (o['variant'],o['policy'],o['arm'])==(variant,policy,arm)];ratios=[o['replacement_ratio'] for o in selected if o['replacement_ratio'] is not None]
                groups.append(dict(variant=variant,policy=policy,arm=arm,preparations=len(selected),eligible_preparations=sum(o['original_N_count']>0 for o in selected),any_new_N=sum(o['new_N_count']>0 for o in selected),positive_excess_conversion=sum(o['excess_new_N_count']>0 for o in selected),nearest_count_restored=sum(o['nearest_count_restored'] for o in selected),mean_new_N=float(np.mean([o['new_N_count'] for o in selected])),mean_excess_new_N=float(np.mean([o['excess_new_N_count'] for o in selected])),mean_replacement_ratio=float(np.mean(ratios)) if ratios else None,mean_final_fraction_error=float(np.mean([o['final_fraction_error'] for o in selected]))))
        for arm in spec['arms']:
            pairs=[]
            for seed in spec['seeds']:
                a,b=[next(o for o in outcomes if (o['seed'],o['variant'],o['policy'],o['arm'])==(seed,variant,p,arm)) for p in spec['policies']]
                pairs.append(dict(seed=seed,new_N_difference=a['new_N_count']-b['new_N_count'],excess_conversion_difference=a['excess_new_N_count']-b['excess_new_N_count'],fraction_error_difference=a['final_fraction_error']-b['final_fraction_error']))
            paired.append(dict(variant=variant,arm=arm,seed_pairs=pairs,mean_new_N_difference=float(np.mean([v['new_N_difference'] for v in pairs])),mean_excess_conversion_difference=float(np.mean([v['excess_conversion_difference'] for v in pairs]))))
    return dict(complete=True,numerical_checks_passed=all(v['passed'] for v in checks),checks=checks,failed_checks=[v for v in checks if not v['passed']],preparations=preps,outcomes=outcomes,group_summary=groups,paired_policy=paired,cases=records,new_integrations=170,reused_zero_endpoints=2,represented_preparations=26,represented_followups=146,root_calls=0,fits=0,new_developmental_histories=0)


def run(protocol,root):
    protocol=Path(protocol).resolve();spec=read(protocol);plan=tasks(spec);root=Path(root);require(not root.exists(),'Preserve prior run')
    for p,h in spec['parent_pins'].items():require(digest(p)==h,'Changed parent '+p)
    parent=Path(spec['parent_root']);cfg=copy.deepcopy(read(parent/'registration.json')['protocol']);require(read(parent/'independent_audit.json')['passed'],'Unqualified parent');cfg['variants']=spec['variants']
    paths=[protocol,Path(__file__).resolve(),REPO/'embryo/population_intervention.py',REPO/'docs/persistent_removal.md',REPO/'tests/test_persistent_removal.py',REPO/'embryo/formation_assay.py',REPO/'embryo/ligand_pulse.py',REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py',REPO/'benchmarks/stage_response/persistent_removal_audit.py',REPO/'benchmarks/stage_response/persistent_removal_report.py',REPO/'benchmarks/stage_response/persistent_removal_execute.py']
    pins={str(p):digest(p) for p in paths};root.mkdir(parents=True);(root/'cases').mkdir();(root/'source').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=spec,configuration=cfg,sources_sha256=pins,tasks=plan))
    records=[solve(t,cfg,spec,root) for t in plan['source_zero']]
    for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[name]='1'
    started=time.perf_counter();completed=0
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        for phase in ['prepare','follow']:
            futures={pool.submit(solve,t,cfg,spec,str(root)):t for t in plan[phase]}
            for future in as_completed(futures):
                try:records.append(future.result())
                except Exception as error:
                    write_new(root/'failure.json',dict(task=futures[future],error=repr(error),completed_integrations=completed))
                    for pending in futures:pending.cancel()
                    raise
                completed+=1;progress=dict(completed_integrations=completed,total_integrations=170,reused_zero_endpoints=2,phase=phase,elapsed_seconds=time.perf_counter()-started,last=records[-1]['key']);tmp=root/'progress.tmp';tmp.write_text(json.dumps(progress,indent=2)+'\n');tmp.replace(root/'progress.json')
                if completed%12==0 or completed==170:print(json.dumps(progress),flush=True)
            if phase=='prepare':
                try:gates=preparation_gate(cfg,spec,root,plan)
                except Exception as error:write_new(root/'failure.json',dict(phase='preparation_feasibility',error=repr(error)));raise
                write_new(root/'preparation_checks.json',dict(passed=all(c['passed'] for c in gates),checks=gates));require(all(c['passed'] for c in gates),'Preparation gate fails; preserve and stop before follow-up')
    require(all(digest(p)==h for p,h in pins.items()),'Source changed during run');result=summarize(cfg,spec,root,plan,records);result['elapsed_seconds']=time.perf_counter()-started
    write_new(root/'result.json',result);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')));print(json.dumps({k:result[k] for k in ['complete','numerical_checks_passed','failed_checks','elapsed_seconds']},indent=2),flush=True);return result
