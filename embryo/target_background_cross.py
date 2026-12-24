"""Factorial crossing of target GNRE states and fully dynamic network backgrounds."""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime,timezone
import multiprocessing
import os
from pathlib import Path
import shutil
import time
import numpy as np
from scipy.integrate import solve_ivp
from .graph_cleavage import model
from .network_formation import REPO,case,digest,read,require,write_new
from .opposing_input_withdrawal import classify

PROTOCOL=REPO/'docs/target_background_cross_protocol.json'


def plan(cfg):
    tasks=[]
    for arm in cfg['arms']:
        for sign in cfg['signs']:
            for variant in cfg['variants']:
                target='switched' if arm.startswith('switched_') else 'native';background='switched' if arm.endswith('_remodeled') else 'native'
                target_key=cfg['source_mapping'][target].format(sign=sign,variant=variant);background_key=cfg['source_mapping'][background].format(sign=sign,variant=variant)
                tasks.append(dict(key=f'{arm}-{sign}-{variant}',arm=arm,sign=sign,variant=variant,target_donor=target_key,background_donor=background_key,
                    native=f'native_native-{sign}-{variant}',reused=target==background))
    require(len(tasks)==cfg['execution']['evaluated_trajectories'] and sum(not t['reused'] for t in tasks)==cfg['execution']['maximum_total_integrations'],'Changed fixed budget');return tasks


def prepare(target,background,cfg):
    n=cfg['cells'];i=cfg['source_index'];require(i==0,'Use the time-280 starting states')
    require(target['times'][i]==background['times'][i]==cfg['start_time'],'Source-time mismatch')
    for k in ['capacities','conductances','family','targets']:require(np.array_equal(target[k],background[k]),'Incompatible source '+k)
    a=target['state'][i];b=background['state'][i];require(a.shape==b.shape==(5*n+2,) and np.isfinite(a).all() and np.isfinite(b).all(),'Invalid source states')
    ids=background['targets'];y=b.copy();y[:4*n].reshape(n,4)[ids]=a[:4*n].reshape(n,4)[ids]
    return dict(state=y,capacities=background['capacities'].copy(),conductances=background['conductances'].copy(),family=background['family'].copy(),targets=ids.copy())


def solve_job(task,cfg,root):
    started=time.perf_counter();require(not task['reused'],'Do not reintegrate diagonal controls')
    a=case(cfg['parent_root'],task['target_donor']);b=case(cfg['parent_root'],task['background_donor']);p=prepare(a,b,cfg);m=model(cfg,p);v=cfg['variants'][task['variant']];g=p['conductances']
    sol=solve_ivp(lambda t,y:m.augmented_rhs(t,y,g),(cfg['start_time'],cfg['duration']),p['state'],method=v['method'],rtol=v['rtol'],atol=v['atol'],
        max_step=cfg['max_step'],jac=lambda t,y:m.augmented_jacobian(t,y,g),dense_output=True)
    require(sol.success and sol.t[-1]==cfg['duration'],task['key']+': '+sol.message)
    times=np.linspace(cfg['start_time'],cfg['duration'],cfg['samples']);y=sol.sol(times).T;y[0]=sol.y[:,0];y[-1]=sol.y[:,-1]
    n=cfg['cells'];F=y[:,4*n:5*n]/p['capacities'];u=F/(cfg['parameters']['Kd']+F)
    require(np.isfinite(y).all() and np.isfinite(sol.y).all() and np.isfinite(u).all(),'Nonfinite hybrid path')
    path=Path(root)/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve existing case')
    np.savez_compressed(path,times=times,state=y,internal_times=sol.t,internal_state=sol.y.T,input_occupancy=u,initial=p['state'],
        target_source_initial=a['state'][0],background_source_initial=b['state'][0],**{k:v for k,v in p.items() if k!='state'})
    record=dict(task,integration_performed=True,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,solver=v,sha256=digest(path))
    write_new(path.with_suffix('.json'),record);return record


def reuse(task,cfg,root,parent_records):
    require(task['reused'] and task['target_donor']==task['background_donor'],'Invalid diagonal reuse')
    source=(Path(cfg['parent_root'])/'cases'/f"{task['background_donor']}.npz").resolve();path=Path(root)/'cases'/f"{task['key']}.npz"
    require(not path.exists() and not path.is_symlink(),'Preserve existing control');path.symlink_to(source)
    old=parent_records[task['background_donor']]
    record=dict(task,integration_performed=False,success=True,seconds=0.,solver=old['solver'],sha256=digest(path),
        source_path=str(source),source_record_sha256=digest(Path(cfg['parent_root'])/'cases'/f"{task['background_donor']}.json"))
    write_new(path.with_suffix('.json'),record);return record


def contrast(a,b,bounds,late,threshold):
    d=np.sqrt(np.mean(((a-b)/bounds)**2,axis=-1))
    return dict(final_distance=float(d[-1]),late_minimum_distance=float(d[late].min()),late_maximum_distance=float(d[late].max()),persistently_resolved=bool(np.all(d[late]>threshold)))


def summarize(root,cfg,records):
    tasks=plan(cfg);cache={t['key']:case(root,t['key']) for t in tasks};n=cfg['cells'];L=cfg['limits'];checks=[];outcomes=[];contrasts=[]
    def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];a=case(cfg['parent_root'],t['target_donor']);b=case(cfg['parent_root'],t['background_donor']);p=prepare(a,b,cfg);m=model(cfg,p);size=m.n_variables;c=p['capacities'];ids=p['targets']
        r=cache[t['native']]['state'][:,:4*n].reshape(-1,n,4);x=y[:,:4*n].reshape(-1,n,4);late=d['times']>=cfg['duration']-cfg['late_window']
        check(key+':initial',float(not all(np.array_equal(p['state'],z) for z in [d['initial'],y[0],d['internal_state'][0]])),0.)
        check(key+':structure',float(not all(np.array_equal(p[k],d[k]) for k in p if k!='state')),0.)
        other_cells=np.setdiff1d(np.arange(n),ids)
        check(key+':target-copy',np.max(abs(x[0,ids]-a['state'][0,:4*n].reshape(n,4)[ids])),0.)
        check(key+':background-copy',max(float(np.max(abs(x[0,other_cells]-b['state'][0,:4*n].reshape(n,4)[other_cells]))),float(np.max(abs(y[0,4*n:]-b['state'][0,4*n:])))),0.)
        check(key+':observation-grid',float(not np.array_equal(d['times'],np.linspace(cfg['start_time'],cfg['duration'],cfg['samples']))),0.)
        check(key+':internal-interval',max(abs(d['internal_times'][0]-cfg['start_time']),abs(d['internal_times'][-1]-cfg['duration'])),0.)
        check(key+':internal-order',float(not np.all(np.diff(d['internal_times'])>0)),0.)
        check(key+':max-step',max(0.,float(np.diff(d['internal_times']).max()-cfg['max_step']-1e-12)),0.)
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            check(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/m.upper_bounds)),float(np.max(z[:,:size]/m.upper_bounds-1))),L['physical_box'])
            origin=cfg['parent_families']*cfg['initial_ligand_concentration'];Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1]
            check(key+':budget-'+label,np.max(abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),L['budget'])
        F=y[:,4*n:5*n]/c;u=F/(cfg['parameters']['Kd']+F)
        check(key+':natural-input',np.max(abs(u-d['input_occupancy'])),0.)
        check(key+':occupancy-box',max(0.,float(-u.min()),float(u.max()-1)),0.)
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:size]
            check(key+':path',np.max(abs(y[:,:size]-other)/m.upper_bounds),L['normalized_path'])
            eligible=(y[:,:size]>L['log_floor']*m.upper_bounds)&(other>L['log_floor']*m.upper_bounds)
            check(key+':positive-log',np.max(abs(np.log(y[:,:size][eligible])-np.log(other[eligible])),initial=0.),L['positive_log_path'])
        if t['reused']:
            check(key+':unchanged-control',float(not all(np.array_equal(d[k],b[k]) for k in ['times','state','internal_times','internal_state','input_occupancy'])),0.)
        else:
            check(key+':source-vectors',float(not(np.array_equal(d['target_source_initial'],a['state'][0]) and np.array_equal(d['background_source_initial'],b['state'][0]))),0.)
        if t['sign']=='plus':
            other=cache[f"{t['arm']}-minus-{t['variant']}"]
            def fields(z):return np.concatenate([z[:,:4*n].reshape(-1,n,4),(z[:,4*n:5*n]/c)[...,None]],2)
            check(key+':rotation',np.max(abs(np.roll(fields(y),cfg['minus_rotation'],1)-fields(other['state']))/np.r_[m.cell.upper_bounds,m.signal_upper_bound]),L['rotation'])
        rows=[]
        for site,opp in zip(ids,ids[::-1]):
            result=classify(x[:,site],r[:,site],r[:,opp],m.cell.upper_bounds,late,L['marker_margin'],L['profile_margin'])
            label={'returned_toward_original':'original_profile','retained_reversed_profile':'reversed_profile','mixed_or_unresolved':'mixed_or_unresolved'}[result.pop('classification')]
            separation=np.sqrt(np.mean(((r[:,site]-r[:,opp])/m.cell.upper_bounds)**2,1))
            check(key+f':reference-separation-{site}',max(0.,L['reference_separation']-separation.min()),0.)
            rows.append(dict(site=int(site),opposite_site=int(opp),classification=label,**result,final_start_state_distance=float(np.sqrt(np.mean(((x[-1,site]-x[0,site])/m.cell.upper_bounds)**2))),final_actual_signal=float(F[-1,site])))
        outcomes.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],cells=rows))
    pairs=[('target_at_native_background','switched_native','native_native'),('target_at_remodeled_background','switched_remodeled','native_remodeled'),
           ('background_with_native_target','native_remodeled','native_native'),('background_with_switched_target','switched_remodeled','switched_native')]
    for sign in cfg['signs']:
        for variant in cfg['variants']:
            ref=cache[f'native_native-{sign}-{variant}'];ids=ref['targets'];B=model(cfg,dict(state=ref['initial'],capacities=ref['capacities'])).cell.upper_bounds;late=ref['times']>=cfg['duration']-cfg['late_window']
            for name,arm_a,arm_b in pairs:
                a=cache[f'{arm_a}-{sign}-{variant}']['state'][:,:4*n].reshape(-1,n,4);b=cache[f'{arm_b}-{sign}-{variant}']['state'][:,:4*n].reshape(-1,n,4)
                contrasts.append(dict(name=name,sign=sign,variant=variant,arm_a=arm_a,arm_b=arm_b,cells=[dict(site=int(site),**contrast(a[:,site],b[:,site],B,late,L['profile_margin'])) for site in ids]))
    return dict(complete=True,numerical_checks_passed=all(v['passed'] for v in checks),checks=checks,failed_checks=[v for v in checks if not v['passed']],outcomes=outcomes,contrasts=contrasts,
        integrations=sum(v['integration_performed'] for v in records),evaluated_trajectories=len(records),reused_trajectories=sum(v['reused'] for v in records),
        new_prefix_integrations=0,root_calls=0,fits=0,new_developmental_histories=0,imposed_inputs=False,experimental_comparison_performed=False,late_outcomes_opened=False,reserved_reporter_outcomes_opened=False)


def run(root):
    cfg=read(PROTOCOL);root=Path(root);require(not root.exists(),'Preserve existing outputs');require(cfg['version']=='target-background-cross-v1','Changed design')
    for path,pin in {**cfg['parent_pins'],**cfg['source_files']}.items():require(digest(path)==pin,'Changed source '+path)
    parent=Path(cfg['parent_root']);old=read(parent/'result.json');reg=read(parent/'registration.json')
    require(old['complete'] and old['numerical_checks_passed'] and read(parent/'independent_audit.json')['passed'],'Unqualified parent')
    for k in ['parameters','ligand_parameters','variants','limits','start_time','duration','samples']:require(cfg[k]==reg['protocol'][k],'Changed coefficients/window '+k)
    require(all(digest(parent/p)==v['sha256'] for p,v in read(parent/'artifact_manifest.json')['files'].items()),'Changed parent artifact')
    require(all(digest(p)==h for p,h in reg['sources_sha256'].items()),'Changed parent producer')
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'docs/target_background_cross.md',REPO/'tests/test_target_background_cross.py',
        REPO/'embryo/opposing_input_withdrawal.py',REPO/'embryo/opposing_input_control.py',REPO/'embryo/graph_cleavage.py',REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py']
    pins={str(p):digest(p) for p in paths};tasks=plan(cfg);root.mkdir(parents=True);(root/'source').mkdir();(root/'cases').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=cfg,sources_sha256=pins,tasks=tasks))
    records=[reuse(t,cfg,root,{v['key']:v for v in old['cases']}) for t in tasks if t['reused']]
    for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[key]='1'
    started=time.perf_counter()
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        futures={pool.submit(solve_job,t,cfg,str(root)):t for t in tasks if not t['reused']}
        for future in as_completed(futures):
            try:records.append(future.result())
            except Exception as error:
                write_new(root/'failure.json',dict(task=futures[future],error=repr(error),completed_new=len(records)-16))
                for pending in futures:pending.cancel()
                raise
            if (len(records)-16)%4==0:print(f'Completed {len(records)-16}/16 new hybrids; 16 controls reused',flush=True)
    require(all(digest(p)==h for p,h in pins.items()),'Producer changed during execution')
    result=summarize(root,cfg,records);result.update(cases=records,elapsed_seconds=time.perf_counter()-started)
    write_new(root/'result.json',result);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print({k:result[k] for k in ['complete','numerical_checks_passed','failed_checks','integrations','reused_trajectories','elapsed_seconds']},flush=True);return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--execute',action='store_true')
    args=parser.parse_args();require(args.execute,'Read the protocol and pass --execute');run(args.output)
