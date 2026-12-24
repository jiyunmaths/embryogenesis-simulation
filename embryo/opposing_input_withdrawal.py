"""Common-state maintained-versus-withdrawn input branches on a dynamic ligand network."""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import multiprocessing
import os
from pathlib import Path
import shutil
import time
import numpy as np
from scipy.integrate import solve_ivp
from .graph_cleavage import model
from .network_formation import REPO, case, digest, read, require, write_new
from .opposing_input_control import OccupancyControl, switching

PROTOCOL=REPO/'docs/opposing_input_withdrawal_protocol.json'


def plan(cfg):
    tasks=[dict(key=f'{a}-{s}-{v}',arm=a,sign=s,variant=v,
        parent=f"{'bounded_opposing' if a in ('maintained','withdrawn') else 'native'}-{s}-{cfg['parent_variant'][v]}",
        native=f'native-{s}-{v}') for a in cfg['arms'] for s in cfg['signs'] for v in cfg['variants']]
    require(len(tasks)==cfg['execution']['maximum_total_integrations'],'Changed fixed budget');return tasks


def prepare(source,arm):
    require(arm in ('native','sham','maintained','withdrawn'),'Unknown branch')
    y=source['state'][-1].copy();n=len(source['capacities'])
    require(y.shape==(5*n+2,) and np.isfinite(y).all(),'Invalid source endpoint')
    maintained=arm=='maintained'
    return dict(state=y,capacities=source['capacities'].copy(),conductances=source['conductances'].copy(),
        family=source['family'].copy(),targets=source['targets'].copy(),
        source_forced_sites=source['forced_sites'].copy(),source_forced_u=source['forced_u'].copy(),
        forced_sites=source['forced_sites'].copy() if maintained else np.array([],dtype=int),
        forced_u=source['forced_u'].copy() if maintained else np.array([],dtype=float))


def solve_job(task,cfg,root):
    started=time.perf_counter();s=case(cfg['parent_root'],task['parent'])
    require(s['times'][-1]==cfg['start_time'] and np.array_equal(s['state'][-1],s['internal_state'][-1]),'Invalid parent endpoint')
    p=prepare(s,task['arm']);m=model(cfg,p);f=OccupancyControl(m,p['conductances'],p['forced_sites'],p['forced_u']);v=cfg['variants'][task['variant']]
    sol=solve_ivp(f.rhs,(cfg['start_time'],cfg['duration']),p['state'],method=v['method'],rtol=v['rtol'],atol=v['atol'],
        max_step=cfg['max_step'],jac=f.jacobian,dense_output=True)
    require(sol.success and sol.t[-1]==cfg['duration'],task['key']+': '+sol.message)
    times=np.linspace(cfg['start_time'],cfg['duration'],cfg['samples']);y=sol.sol(times).T;y[0]=sol.y[:,0];y[-1]=sol.y[:,-1]
    n=cfg['cells'];F=y[:,4*n:5*n]/p['capacities'];u=F/(cfg['parameters']['Kd']+F);u[:,p['forced_sites']]=p['forced_u']
    require(np.isfinite(y).all() and np.isfinite(sol.y).all() and np.isfinite(u).all(),'Nonfinite path')
    path=Path(root)/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve existing case')
    np.savez_compressed(path,times=times,state=y,internal_times=sol.t,internal_state=sol.y.T,input_occupancy=u,
        initial=p['state'],source_initial=s['state'][-1],**{k:v for k,v in p.items() if k!='state'})
    record=dict(task,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,
        internal_states=len(sol.t),solver=v,sha256=digest(path));write_new(path.with_suffix('.json'),record);return record


def classify(current,original,opposite,bounds,late,marker_margin,profile_margin):
    retained=switching(current,original,opposite,bounds,late,marker_margin,profile_margin)
    returned=switching(current,opposite,original,bounds,late,marker_margin,profile_margin)
    require(not (retained['qualified_switch'] and returned['qualified_switch']),'Incompatible classifications')
    label='returned_toward_original' if returned['qualified_switch'] else 'retained_reversed_profile' if retained['qualified_switch'] else 'mixed_or_unresolved'
    return dict(classification=label,retention=retained,return_to_original=returned)


def summarize(root,cfg,records):
    tasks=plan(cfg);cache={t['key']:case(root,t['key']) for t in tasks};checks=[];outcomes=[];n=cfg['cells'];L=cfg['limits']
    def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];s=case(cfg['parent_root'],t['parent']);p=prepare(s,t['arm']);m=model(cfg,p)
        native=cache[t['native']];r=native['state'][:,:4*n].reshape(-1,n,4);x=y[:,:4*n].reshape(-1,n,4);c=p['capacities'];size=m.n_variables
        check(key+':initial',float(not all(np.array_equal(p['state'],z) for z in [d['initial'],y[0],d['internal_state'][0],d['source_initial']])),0.)
        check(key+':structure',float(not all(np.array_equal(p[k],d[k]) for k in p if k!='state')),0.)
        check(key+':source-time',abs(s['times'][-1]-cfg['start_time']),0.)
        check(key+':observation-grid',float(not np.array_equal(d['times'],np.linspace(cfg['start_time'],cfg['duration'],cfg['samples']))),0.)
        check(key+':internal-interval',max(abs(d['internal_times'][0]-cfg['start_time']),abs(d['internal_times'][-1]-cfg['duration'])),0.)
        check(key+':internal-order',float(not np.all(np.diff(d['internal_times'])>0)),0.)
        check(key+':max-step',max(0.,float(np.diff(d['internal_times']).max()-cfg['max_step']-1e-12)),0.)
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            check(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/m.upper_bounds)),float(np.max(z[:,:size]/m.upper_bounds-1))),L['physical_box'])
            origin=cfg['parent_families']*cfg['initial_ligand_concentration'];Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1]
            check(key+':budget-'+label,np.max(abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),L['budget'])
        F=y[:,4*n:5*n]/c;u=F/(cfg['parameters']['Kd']+F);u[:,p['forced_sites']]=p['forced_u']
        check(key+':occupancy',np.max(abs(u-d['input_occupancy'])),0.)
        check(key+':occupancy-box',max(0.,float(-u.min()),float(u.max()-1)),0.)
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:size]
            check(key+':path',np.max(abs(y[:,:size]-other)/m.upper_bounds),L['normalized_path'])
            mask=(y[:,:size]>L['log_floor']*m.upper_bounds)&(other>L['log_floor']*m.upper_bounds)
            check(key+':positive-log',np.max(abs(np.log(y[:,:size][mask])-np.log(other[mask])),initial=0.),L['positive_log_path'])
        if t['arm']=='sham':
            check(key+':sham-exact',float(not all(np.array_equal(d[k],native[k]) for k in ['times','state','internal_times','internal_state','input_occupancy'])),0.)
        if t['sign']=='plus':
            other=cache[f"{t['arm']}-minus-{t['variant']}"]
            def fields(z):return np.concatenate([z[:,:4*n].reshape(-1,n,4),(z[:,4*n:5*n]/c)[...,None]],2)
            check(key+':rotation',np.max(abs(np.roll(fields(y),cfg['minus_rotation'],1)-fields(other['state']))/np.r_[m.cell.upper_bounds,m.signal_upper_bound]),L['rotation'])
        if t['arm']=='withdrawn':
            held=cache[f"maintained-{t['sign']}-{t['variant']}"]
            check(key+':common-state-fork',float(not np.array_equal(d['initial'],held['initial'])),0.)
            f=OccupancyControl(m,p['conductances']);h=OccupancyControl(m,p['conductances'],p['source_forced_sites'],p['source_forced_u'])
            delta=f.rhs(cfg['start_time'],y[0])-h.rhs(cfg['start_time'],y[0]);mask=np.ones(len(delta),bool);mask[4*p['targets']+3]=False
            check(key+':withdrawal-locality',np.max(abs(delta[mask])),0.)
        rows=[];late=d['times']>=cfg['duration']-cfg['late_window']
        for site,opp in zip(p['targets'],p['targets'][::-1]):
            classification=classify(x[:,site],r[:,site],r[:,opp],m.cell.upper_bounds,late,L['marker_margin'],L['profile_margin'])
            separation=np.sqrt(np.mean(((r[:,site]-r[:,opp])/m.cell.upper_bounds)**2,1))
            check(key+f':reference-separation-{site}',max(0.,L['reference_separation']-separation.min()),0.)
            if t['arm'] in ('maintained','withdrawn'):
                initial=switching(x[:1,site],r[:1,site],r[:1,opp],m.cell.upper_bounds,np.array([True]),L['marker_margin'],L['profile_margin'])
                check(key+f':initial-reversal-{site}',float(not initial['qualified_switch']),0.)
            rows.append(dict(site=int(site),opposite_site=int(opp),**classification,
                final_start_state_distance=float(np.sqrt(np.mean(((x[-1,site]-x[0,site])/m.cell.upper_bounds)**2))),
                final_actual_signal=float(F[-1,site]),initial_input_change=float(u[0,site]-s['input_occupancy'][-1,site])))
        others=np.setdiff1d(np.arange(n),p['targets']);response=np.sqrt(np.mean(((x[:,others]-r[:,others])/m.cell.upper_bounds)**2,-1)).max()
        outcomes.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],cells=rows,maximum_untargeted_profile_response=float(response)))
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),checks=checks,failed_checks=[c for c in checks if not c['passed']],
        outcomes=outcomes,integrations=len(records),new_prefix_integrations=0,root_calls=0,fits=0,new_developmental_histories=0,
        withdrawal_performed=True,experimental_comparison_performed=False,late_outcomes_opened=False,reserved_reporter_outcomes_opened=False)


def run(root):
    cfg=read(PROTOCOL);root=Path(root);require(not root.exists(),'Preserve existing output')
    require(cfg['version']=='opposing-input-withdrawal-v1' and cfg['cells']==32,'Changed design')
    for path,pin in {**cfg['parent_pins'],**cfg['source_files']}.items():require(digest(path)==pin,'Changed parent/source '+path)
    parent=Path(cfg['parent_root']);reg=read(parent/'registration.json');old=read(parent/'result.json')
    require(old['complete'] and old['numerical_checks_passed'] and read(parent/'independent_audit.json')['passed'],'Unqualified parent')
    for path,pin in reg['sources_sha256'].items():require(digest(path)==pin,'Changed parent producer '+path)
    require(all(digest(parent/p)==v['sha256'] for p,v in read(parent/'artifact_manifest.json')['files'].items()),'Changed parent artifact')
    for k in ['parameters','ligand_parameters','edge_conductance','limits']:require(cfg[k]==reg['protocol'][k],'Changed coefficients or thresholds')
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'docs/opposing_input_withdrawal.md',REPO/'tests/test_opposing_input_withdrawal.py',
        REPO/'embryo/opposing_input_control.py',REPO/'embryo/graph_cleavage.py',REPO/'embryo/network_formation.py',
        REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py']
    pins={str(p):digest(p) for p in paths};tasks=plan(cfg)
    root.mkdir(parents=True);(root/'source').mkdir();(root/'cases').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=cfg,sources_sha256=pins,tasks=tasks))
    for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[key]='1'
    started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context('spawn')) as pool:
        futures={pool.submit(solve_job,t,cfg,str(root)):t for t in tasks}
        for future in as_completed(futures):
            try:records.append(future.result())
            except Exception as error:
                write_new(root/'failure.json',dict(task=futures[future],error=repr(error),completed=len(records)))
                for pending in futures:pending.cancel()
                raise
            if len(records)%4==0:print(f'Completed {len(records)}/32',flush=True)
    require(all(digest(p)==h for p,h in pins.items()),'Source changed during execution')
    result=summarize(root,cfg,records);result.update(cases=records,elapsed_seconds=time.perf_counter()-started)
    write_new(root/'result.json',result);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print({k:result[k] for k in ['complete','numerical_checks_passed','failed_checks','elapsed_seconds']},flush=True);return result

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--execute',action='store_true')
    args=parser.parse_args();require(args.execute,'Read the protocol and pass --execute');run(args.output)
