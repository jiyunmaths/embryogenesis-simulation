"""Fixed receptor-occupancy limits as opposing-input positive controls."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import json
import multiprocessing
import os
from pathlib import Path
import shutil
import time

import numpy as np
from scipy.integrate import solve_ivp

from .graph_cleavage import model
from .graph_daughter_exchange import targets
from .network_formation import REPO, case, digest, read, require, write_new

PROTOCOL=REPO/'docs/opposing_input_control_protocol.json'


class OccupancyControl:
    """Override targeted receptor activation, preserving actual pool dynamics."""
    def __init__(self,base,g,ids=(),occupancy=()):
        self.base,self.g=base,g;self.ids=np.asarray(ids,dtype=int);self.u=np.asarray(occupancy,dtype=float)
        require(self.ids.shape==self.u.shape and self.ids.ndim==1 and len(set(self.ids))==len(self.ids),'Invalid target inputs')
        require(np.all((self.ids>=0)&(self.ids<base.n_cells)) and np.isfinite(self.u).all() and np.all((self.u>=0)&(self.u<=1)),'Occupancy must be in [0,1]')

    def rhs(self,t,y):
        d=self.base.augmented_rhs(t,y,self.g);p=self.base.parameters
        for i,u in zip(self.ids,self.u):
            R,E=y[4*i+2:4*i+4]
            d[4*i+3]=p['va']*R*u*(1-E)/(p['Ka']+1-E)-p['vin']*E/(p['Ki']+E)
        return d

    def jacobian(self,t,y):
        J=self.base.augmented_jacobian(t,y,self.g);p=self.base.parameters
        for i,u in zip(self.ids,self.u):
            R,E=y[4*i+2:4*i+4];j=4*i+3;J[j,:]=0.
            J[j,4*i+2]=p['va']*u*(1-E)/(p['Ka']+1-E)
            J[j,j]=-p['va']*R*u*p['Ka']/(p['Ka']+1-E)**2-p['vin']*p['Ki']/(p['Ki']+E)**2
        return J


def prepare(source,cfg,arm,sign):
    require(arm in cfg['arms'],'Unknown arm');n=cfg['cells'];y=source['state'][-1].copy()
    require(y.shape==(5*n+2,) and np.isfinite(y).all(),'Invalid source state')
    d=dict(state=y,capacities=source['capacities'].copy(),conductances=source['conductances'].copy(),family=source['family'].copy())
    m=model(cfg,d);ids=targets(cfg,sign);x=y[:4*n].reshape(n,4)
    require((x[ids[0],0]-x[ids[1],0])*(x[ids[0],1]-x[ids[1],1])<0,'Selected profiles need opposite G/N ordering')
    high=m.signal_upper_bound/(cfg['parameters']['Kd']+m.signal_upper_bound)
    forced=np.array([],dtype=int);u=np.array([],dtype=float)
    if arm in ('bounded_opposing','saturated_opposing'):
        forced=ids.copy();u=np.full(2,high if arm=='bounded_opposing' else 1.)
        u[int(np.argmax(x[ids,0]))]=0.
    return dict(d,targets=ids,forced_sites=forced,forced_u=u,upper_signal=m.signal_upper_bound,bounded_high_u=high)


def plan(cfg):
    tasks=[dict(key=f'{a}-{s}-{v}',arm=a,sign=s,variant=v,
        parent=cfg['source_template'].format(sign=s,variant=v),reference=cfg['reference_template'].format(sign=s,variant=v))
        for a in cfg['arms'] for s in cfg['signs'] for v in cfg['variants']]
    require(len(tasks)==cfg['execution']['maximum_total_integrations'],'Changed bounded budget');return tasks


def solve_job(task,cfg,root):
    started=time.perf_counter();s=case(cfg['source_root'],task['parent'])
    require(s['times'][-1]==cfg['start_time'] and np.array_equal(s['state'][-1],s['internal_state'][-1]),'Invalid source endpoint')
    p=prepare(s,cfg,task['arm'],task['sign']);m=model(cfg,p);f=OccupancyControl(m,p['conductances'],p['forced_sites'],p['forced_u'])
    v=cfg['variants'][task['variant']];times=np.linspace(cfg['start_time'],cfg['duration'],cfg['samples'])
    sol=solve_ivp(f.rhs,(cfg['start_time'],cfg['duration']),p['state'],method=v['method'],rtol=v['rtol'],
        atol=v['atol'],max_step=cfg['max_step'],jac=f.jacobian,dense_output=True)
    require(sol.success and sol.t[-1]==cfg['duration'],task['key']+': '+sol.message)
    y=sol.sol(times).T;y[0]=sol.y[:,0];y[-1]=sol.y[:,-1];n=cfg['cells'];F=y[:,4*n:5*n]/p['capacities']
    u=F/(cfg['parameters']['Kd']+F);u[:,p['forced_sites']]=p['forced_u']
    require(np.isfinite(y).all() and np.isfinite(sol.y).all() and np.isfinite(u).all(),'Nonfinite trajectory')
    path=Path(root)/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve existing case')
    np.savez_compressed(path,times=times,state=y,internal_times=sol.t,internal_state=sol.y.T,input_occupancy=u,
        initial=p['state'],source_initial=s['state'][-1],**{k:v for k,v in p.items() if k!='state'})
    record=dict(task,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,njev=sol.njev,nlu=sol.nlu,
        internal_states=len(sol.t),sha256=digest(path));write_new(path.with_suffix('.json'),record);return record


def switching(current,original,opposite,bounds,late,marker_margin,profile_margin):
    midpoint=(original[...,:2]+opposite[...,:2])/2
    marker=(current[...,:2]-midpoint)/bounds[:2]*np.sign(opposite[...,:2]-original[...,:2])
    D0=np.sqrt(np.mean(((current-original)/bounds)**2,axis=-1));D1=np.sqrt(np.mean(((current-opposite)/bounds)**2,axis=-1))
    margin=D0-D1;markers=bool(np.all(marker[late]>marker_margin));profile=bool(np.all(margin[late]>profile_margin))
    label='qualified_switch' if markers and profile else 'marker_only' if markers else 'profile_only' if profile else 'not_qualified'
    return dict(classification=label,qualified_switch=markers and profile,marker_inversion=markers,opposite_nearer=profile,
        final_marker_margins=marker[-1].tolist(),late_minimum_marker_margins=marker[late].min(0).tolist(),
        final_original_distance=float(D0[-1]),final_opposite_distance=float(D1[-1]),
        final_profile_margin=float(margin[-1]),late_minimum_profile_margin=float(margin[late].min()))


def summarize(root,cfg,records):
    tasks=plan(cfg);cache={t['key']:case(root,t['key']) for t in tasks};checks=[];outcomes=[];n=cfg['cells'];limits=cfg['limits']
    def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];s=case(cfg['source_root'],t['parent']);p=prepare(s,cfg,t['arm'],t['sign']);m=model(cfg,p)
        ref=case(cfg['parent_root'],t['reference']);x=y[:,:4*n].reshape(-1,n,4);r=ref['state'][:,:4*n].reshape(-1,n,4)
        check(key+':initial',float(not all(np.array_equal(p['state'],z) for z in [d['initial'],y[0],d['internal_state'][0]])),0.)
        check(key+':structure',float(not all(np.array_equal(p[k],d[k]) for k in p if k!='state')),0.)
        check(key+':source',float(not np.array_equal(d['source_initial'],s['state'][-1])),0.)
        check(key+':interval',max(abs(d['internal_times'][0]-cfg['start_time']),abs(d['internal_times'][-1]-cfg['duration'])),0.)
        check(key+':reference-times',float(not np.array_equal(d['times'],ref['times'])),0.)
        check(key+':unchanged-initial-ligand-budgets',np.max(abs(y[0,4*n:]-s['state'][-1,4*n:])),0.)
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            check(key+':box-'+label,max(0.,float(np.max(-z[:,:m.n_variables]/m.upper_bounds)),float(np.max(z[:,:m.n_variables]/m.upper_bounds-1))),limits['physical_box'])
            Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1];origin=cfg['parent_families']*cfg['initial_ligand_concentration']
            check(key+':budget-'+label,np.max(abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),limits['budget'])
        F=y[:,4*n:5*n]/d['capacities'];u=F/(cfg['parameters']['Kd']+F);u[:,p['forced_sites']]=p['forced_u']
        check(key+':occupancy',np.max(abs(u-d['input_occupancy'])),0.)
        check(key+':occupancy-box',max(0.,float(-d['input_occupancy'].min()),float(d['input_occupancy'].max()-1)),0.)
        f=OccupancyControl(m,p['conductances'],p['forced_sites'],p['forced_u'])
        changed=f.rhs(cfg['start_time'],y[0])-m.augmented_rhs(cfg['start_time'],y[0],p['conductances'])
        allowed=4*p['forced_sites']+3;mask=np.ones(len(changed),bool);mask[allowed]=False
        check(key+':initial-intervention-locality',np.max(abs(changed[mask])),0.)
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:m.n_variables]
            check(key+':path',np.max(abs(y[:,:m.n_variables]-other)/m.upper_bounds),limits['normalized_path'])
            eligible=(y[:,:m.n_variables]>limits['log_floor']*m.upper_bounds)&(other>limits['log_floor']*m.upper_bounds)
            check(key+':positive-log',np.max(abs(np.log(y[:,:m.n_variables][eligible])-np.log(other[eligible])),initial=0.),limits['positive_log_path'])
        if t['arm'] in ('native','sham'):
            check(key+':source-replay',np.max(abs(y[:,:m.n_variables]-ref['state'][:,:m.n_variables])/m.upper_bounds),limits['source_replay'])
            check(key+':source-budget-replay',np.max(abs(y[:,-2:]-ref['state'][:,-2:]))/max(1.,float(np.max(abs(ref['state'][:,-2:])))),limits['source_replay'])
        if t['arm']=='sham':
            native=cache[f"native-{t['sign']}-{t['variant']}"]
            check(key+':sham-exact',float(not all(np.array_equal(d[k],native[k]) for k in ['times','state','internal_times','internal_state','input_occupancy'])),0.)
        if t['sign']=='plus':
            other=cache[f"{t['arm']}-minus-{t['variant']}"];scales=np.r_[m.cell.upper_bounds,m.signal_upper_bound]
            def fields(z):return np.concatenate([z[:,:4*n].reshape(-1,n,4),(z[:,4*n:5*n]/d['capacities'])[...,None]],axis=2)
            check(key+':rotation',np.max(abs(np.roll(fields(y),cfg['minus_rotation'],axis=1)-fields(other['state']))/scales),limits['rotation'])
        rows=[];late=d['times']>=cfg['duration']-cfg['late_window']
        for site,opposite in zip(p['targets'],p['targets'][::-1]):
            item=switching(x[:,site],r[:,site],r[:,opposite],m.cell.upper_bounds,late,limits['marker_margin'],limits['profile_margin'])
            separation=np.sqrt(np.mean(((r[:,site]-r[:,opposite])/m.cell.upper_bounds)**2,axis=1))
            check(key+f':reference-separation-{site}',max(0.,limits['reference_separation']-separation.min()),0.)
            drive=float(changed[4*site+3]*np.sign(r[0,opposite,0]-r[0,site,0]))
            if t['arm'] in ('bounded_opposing','saturated_opposing'):check(key+f':opposing-drive-{site}',max(0.,limits['opposing_drive']-drive),0.)
            rows.append(dict(site=int(site),opposite_site=int(opposite),**item,initial_opposing_ERK_drive=drive,
                final_actual_signal=float(F[-1,site]),imposed_occupancy=None if site not in p['forced_sites'] else float(p['forced_u'][np.flatnonzero(p['forced_sites']==site)[0]])))
        outcomes.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],upper_signal=p['upper_signal'],bounded_high_u=p['bounded_high_u'],cells=rows))
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),checks=checks,failed_checks=[c for c in checks if not c['passed']],
        outcomes=outcomes,integrations=len(records),new_prefix_integrations=0,root_calls=0,fits=0,new_developmental_histories=0,
        withdrawal_performed=False,experimental_comparison_performed=False,late_outcomes_opened=False,reserved_reporter_outcomes_opened=False)


def run(root):
    cfg=read(PROTOCOL);root=Path(root);require(not root.exists(),'Preserve existing output')
    require(cfg['version']=='opposing-input-control-v1' and cfg['cells']==32,'Changed design')
    for path,pin in {**cfg['parent_receipts'],**cfg['source_files']}.items():require(digest(path)==pin,'Changed source '+path)
    for folder in [cfg['parent_root'],cfg['source_root']]:
        parent=Path(folder);r=read(parent/'result.json');require(r['complete'] and r['numerical_checks_passed'] and read(parent/'independent_audit.json')['passed'],'Parent not qualified')
        p=read(parent/'registration.json')['protocol']
        for k in ['parameters','ligand_parameters','edge_conductance','variants']:require(cfg[k]==p[k],'Changed coefficients')
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'embryo/graph_daughter_exchange.py',REPO/'embryo/graph_cleavage.py',
        REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py',
        REPO/'tests/test_opposing_input_control.py',REPO/'docs/opposing_input_control.md']
    pins={str(p):digest(p) for p in paths};tasks=plan(cfg)
    root.mkdir(parents=True);(root/'source').mkdir();(root/'cases').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=cfg,sources_sha256=pins,tasks=tasks))
    for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[name]='1'
    started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=cfg['execution']['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
        futures={pool.submit(solve_job,t,cfg,str(root)):t for t in tasks}
        for future in as_completed(futures):
            try:records.append(future.result())
            except Exception as error:
                write_new(root/'failure.json',dict(task=futures[future],error=repr(error),completed=len(records)))
                for pending in futures:pending.cancel()
                raise
            progress=dict(completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started,last=records[-1]['key'])
            tmp=root/'progress.tmp';tmp.write_text(json.dumps(progress,indent=2)+'\n');tmp.replace(root/'progress.json')
            if len(records)%4==0:print(json.dumps(progress),flush=True)
    require(all(digest(p)==h for p,h in pins.items()),'Source changed during execution')
    result=summarize(root,cfg,records);result['cases']=records;result['elapsed_seconds']=time.perf_counter()-started
    write_new(root/'result.json',result);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print(json.dumps(dict(complete=True,numerical_checks_passed=result['numerical_checks_passed'],failed_checks=result['failed_checks'],output=str(root))),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--execute',action='store_true')
    args=p.parse_args();require(args.execute,'Read the protocol and pass --execute');run(args.output)
