"""Reciprocal daughter-state transfer with dynamic and replayed site signals."""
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
from scipy.interpolate import CubicHermiteSpline

from .graph_cleavage import fields, model
from .network_formation import REPO, case, digest, read, require, write_new

PROTOCOL=REPO/'docs/graph_daughter_exchange_protocol.json'


def targets(cfg,sign):
    require(sign in cfg['signs'],'Unknown orientation')
    ids=np.asarray(cfg['targets_plus'],dtype=int)
    require(ids.shape==(2,) and ids[0]!=ids[1] and np.all((ids>=0)&(ids<cfg['cells'])),'Invalid target pair')
    return (ids+(cfg['minus_rotation'] if sign=='minus' else 0))%cfg['cells']


def prepare(source,cfg,arm,sign):
    n=cfg['cells'];require(arm in cfg['arms'],'Unknown arm')
    y=np.asarray(source['state'][-1]);c=np.asarray(source['capacities']);ids=targets(cfg,sign)
    require(y.shape==(5*n+2,) and c.shape==(n,) and np.isfinite(y).all(),'Invalid source')
    require(c[ids[0]]==c[ids[1]] and np.all(c>0),'State exchange requires equal positive target capacities')
    origin=np.arange(n);z=y.copy();x=z[:4*n].reshape(n,4)
    if arm.startswith('crossed'):
        x[ids]=x[ids[::-1]].copy();origin[ids]=origin[ids[::-1]].copy()
    elif arm=='sham':x[ids]=x[ids].copy()
    return dict(state=z,capacities=c.copy(),conductances=source['conductances'].copy(),targets=ids,
        origin=origin,site_family=source['family'].copy(),family=source['family'][origin].copy())


def reference_curve(cfg,native):
    c=native['capacities'];n=len(c);y=native['state'];F=y[:,4*n:5*n]/c
    N=y[:,np.arange(n)*4+1];p=cfg['ligand_parameters'];g=native['conductances'];K=-g.copy();np.fill_diagonal(K,g.sum(1))
    secretion=c*(p['basal']+p['vsf']*N**p['z']/(p['Kaf']**p['z']+N**p['z']))
    slopes=(secretion-p['kdf']*y[:,4*n:5*n]-F@K.T)/c
    return CubicHermiteSpline(native['times'],F,slopes,axis=0,extrapolate=False)


class SignalReplay:
    """Override only the selected intracellular inputs, never ligand budgets."""
    def __init__(self,base,g,ids,curve=None):
        self.base,self.g,self.ids,self.curve=base,g,ids,curve

    def rhs(self,t,y):
        d=self.base.augmented_rhs(t,y,self.g)
        if self.curve is not None:
            S=self.curve(t)
            for i in self.ids:d[4*i:4*i+4]=self.base.cell.rhs(y[4*i:4*i+4],S[i])
        return d

    def jacobian(self,t,y):
        J=self.base.augmented_jacobian(t,y,self.g)
        if self.curve is not None:
            S=self.curve(t);n=self.base.n_cells
            for i in self.ids:
                J[4*i:4*i+4,4*i:4*i+4]=self.base.cell.jacobian(y[4*i:4*i+4],S[i])
                J[4*i:4*i+4,4*n+i]=0.
        return J


def plan(cfg,stage):
    require(stage in ('native','dependent'),'Unknown stage')
    arms=['native'] if stage=='native' else [a for a in cfg['arms'] if a!='native']
    tasks=[dict(key=f'{a}-{s}-{v}',arm=a,sign=s,variant=v,
        parent=cfg['source_template'].format(sign=s,variant=v),native=f'native-{s}-{v}')
        for a in arms for s in cfg['signs'] for v in cfg['variants']]
    require(len(tasks)==cfg['execution'][stage+'_integrations'],'Changed bounded budget')
    return tasks


def solve_job(task,cfg,root):
    started=time.perf_counter();source=case(cfg['parent_root'],task['parent'])
    require(source['times'][-1]==cfg['start_time'] and np.array_equal(source['state'][-1],source['internal_state'][-1]),'Invalid source endpoint')
    p=prepare(source,cfg,task['arm'],task['sign']);m=model(cfg,p)
    curve=reference_curve(cfg,case(root,task['native'])) if task['arm']=='crossed_replay' else None
    fun=SignalReplay(m,p['conductances'],p['targets'],curve);v=cfg['variants'][task['variant']]
    times=np.linspace(cfg['start_time'],cfg['duration'],cfg['samples'])
    sol=solve_ivp(fun.rhs,(cfg['start_time'],cfg['duration']),p['state'],method=v['method'],
        rtol=v['rtol'],atol=v['atol'],max_step=cfg['max_step'],jac=fun.jacobian,dense_output=True)
    require(sol.success and sol.t[-1]==cfg['duration'],task['key']+': '+sol.message)
    y=sol.sol(times).T;y[0]=sol.y[:,0];y[-1]=sol.y[:,-1];S=fields(y,p['capacities'])[...,4].copy()
    if curve is not None:S[:,p['targets']]=curve(times)[:,p['targets']]
    require(np.isfinite(y).all() and np.isfinite(sol.y).all() and np.isfinite(S).all(),'Nonfinite trajectory')
    path=Path(root)/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve existing case')
    np.savez_compressed(path,times=times,state=y,internal_times=sol.t,internal_state=sol.y.T,perceived_signal=S,
        initial=p['state'],source_initial=source['state'][-1],**{k:v for k,v in p.items() if k!='state'})
    record=dict(task,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,njev=sol.njev,
        nlu=sol.nlu,internal_states=len(sol.t),sha256=digest(path))
    write_new(path.with_suffix('.json'),record);return record


def distances(current,donor,recipient,scales):
    D=np.sqrt(np.mean(((current-donor)/scales)**2,axis=-1))
    R=np.sqrt(np.mean(((current-recipient)/scales)**2,axis=-1))
    return D,R,R-D


def classify(margin,late,threshold):
    return 'donor_nearer' if np.all(margin[late]>threshold) else 'recipient_nearer' if np.all(margin[late]<-threshold) else 'mixed_or_unresolved'


def per_cell_outcomes(d,native,cfg,m):
    n=cfg['cells'];x=d['state'][:,:4*n].reshape(-1,n,4);ref=native['state'][:,:4*n].reshape(-1,n,4)
    late=d['times']>=cfg['duration']-cfg['late_window'];result=[];scales=m.cell.upper_bounds
    for site in d['targets']:
        origin=int(d['origin'][site]);D,R,margin=distances(x[:,site],ref[:,origin],ref[:,site],scales)
        F0=native['state'][0,4*n:5*n]/native['capacities'];donor=ref[0,origin]
        delta=float(m.cell.rhs(donor,F0[site])[3]-m.cell.rhs(donor,F0[origin])[3])
        neighbors=np.flatnonzero(d['conductances'][site]>0);neighbor=x[0,neighbors].mean(0)
        DN,RN,_=distances(neighbor,ref[0,origin],ref[0,site],scales)
        result.append(dict(site=int(site),origin=origin,origin_family=int(d['family'][site]),
            classification=classify(margin,late,cfg['limits']['nearness_margin']),
            final_donor_distance=float(D[-1]),final_recipient_distance=float(R[-1]),final_margin=float(margin[-1]),
            late_minimum_margin=float(margin[late].min()),late_maximum_margin=float(margin[late].max()),
            late_maximum_donor_distance=float(D[late].max()),late_maximum_recipient_distance=float(R[late].max()),
            initial_signal_shift_relative_to_donor=float(d['perceived_signal'][0,site]-F0[origin]),
            initial_direct_ERK_rate_shift=delta,
            initial_signal_reinforces_donor_G_direction=bool(delta*(ref[0,origin,0]-ref[0,site,0])>0),
            initial_neighbor_margin=float(DN-RN),final_actual_signal=float(d['state'][-1,4*n+site]/d['capacities'][site]),
            final_perceived_signal=float(d['perceived_signal'][-1,site]),
            final_native_recipient_signal=float(native['state'][-1,4*n+site]/native['capacities'][site])))
    other=np.setdiff1d(np.arange(n),d['targets']);response=np.sqrt(np.mean(((x[:,other]-ref[:,other])/scales)**2,axis=-1))
    return result,float(response.max())


def summarize(root,cfg,records):
    tasks=plan(cfg,'native')+plan(cfg,'dependent');cache={t['key']:case(root,t['key']) for t in tasks}
    checks=[];outcomes=[];n=cfg['cells'];limits=cfg['limits']
    def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];source=case(cfg['parent_root'],t['parent']);p=prepare(source,cfg,t['arm'],t['sign']);m=model(cfg,p)
        native=cache[t['native']];x=y[:,:4*n].reshape(-1,n,4);ref=native['state'][:,:4*n].reshape(-1,n,4)
        check(key+':initial',float(not all(np.array_equal(p['state'],v) for v in [d['initial'],y[0],d['internal_state'][0]])),0.)
        check(key+':structure',float(not all(np.array_equal(p[k],d[k]) for k in p if k!='state')),0.)
        check(key+':source',float(not np.array_equal(d['source_initial'],source['state'][-1])),0.)
        check(key+':interval',max(abs(d['internal_times'][0]-cfg['start_time']),abs(d['internal_times'][-1]-cfg['duration'])),0.)
        check(key+':unchanged-ligand-budgets',np.max(abs(y[0,4*n:]-source['state'][-1,4*n:])),0.)
        old=source['state'][-1,:4*n].reshape(n,4)
        check(key+':activity-total',np.max(abs(np.sum(x[0]*d['capacities'][:,None],0)-np.sum(old*d['capacities'][:,None],0))),limits['partition'])
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            check(key+':box-'+label,max(0.,float(np.max(-z[:,:m.n_variables]/m.upper_bounds)),float(np.max(z[:,:m.n_variables]/m.upper_bounds-1))),limits['physical_box'])
            Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1];origin=cfg['parent_families']*cfg['initial_ligand_concentration']
            check(key+':budget-'+label,np.max(abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])),limits['budget'])
        actual=fields(y,d['capacities'])[...,4];expected=actual.copy()
        if t['arm']=='crossed_replay':expected[:,d['targets']]=reference_curve(cfg,native)(d['times'])[:,d['targets']]
        check(key+':perceived-input',np.max(abs(d['perceived_signal']-expected))/m.signal_upper_bound,limits['source_replay'])
        if t['variant']!=cfg['primary_variant']:
            refcase=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:m.n_variables]
            check(key+':path',np.max(abs(y[:,:m.n_variables]-refcase)/m.upper_bounds),limits['normalized_path'])
            mask=(y[:,:m.n_variables]>limits['log_floor']*m.upper_bounds)&(refcase>limits['log_floor']*m.upper_bounds)
            check(key+':positive-log',np.max(abs(np.log(y[:,:m.n_variables][mask])-np.log(refcase[mask])),initial=0.),limits['positive_log_path'])
        if t['arm']=='native':
            curve=reference_curve(cfg,d);F=fields(d['internal_state'],d['capacities'])[...,4]
            check(key+':reference-interpolation',np.max(abs(curve(d['internal_times'])-F))/m.signal_upper_bound,limits['reference_interpolation'])
        if t['arm']=='sham':
            check(key+':sham-exact',float(not all(np.array_equal(d[k],native[k]) for k in ['times','state','internal_times','internal_state','perceived_signal'])),0.)
        if t['sign']=='plus':
            other=cache[f"{t['arm']}-minus-{t['variant']}"];scales=np.r_[m.cell.upper_bounds,m.signal_upper_bound]
            check(key+':rotation',np.max(abs(np.roll(fields(y,d['capacities']),cfg['minus_rotation'],axis=1)-fields(other['state'],other['capacities']))/scales),limits['rotation'])
        if t['arm'].startswith('crossed'):
            rows,response=per_cell_outcomes(d,native,cfg,m)
            for row in rows:
                j,k=row['site'],row['origin'];sep=np.sqrt(np.mean(((ref[:,j]-ref[:,k])/m.cell.upper_bounds)**2,axis=1))
                check(key+f':reference-separation-{j}',max(0.,limits['reference_separation']-sep.min()),0.)
                check(key+f':opposite-neighborhood-{j}',max(0.,limits['opposite_neighborhood']-row['initial_neighbor_margin']),0.)
            outcomes.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],cells=rows,maximum_unexchanged_profile_response=response))
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),checks=checks,failed_checks=[c for c in checks if not c['passed']],
        outcomes=outcomes,integrations=len(records),new_prefix_integrations=0,root_calls=0,fits=0,new_developmental_histories=0,
        experimental_comparison_performed=False,late_outcomes_opened=False,reserved_reporter_outcomes_opened=False)


def run(root):
    cfg=read(PROTOCOL);root=Path(root);require(not root.exists(),'Preserve existing output')
    require(cfg['version']=='graph-daughter-exchange-v1' and cfg['cells']==32,'Changed design')
    for p,h in {**cfg['parent_receipts'],**cfg['source_files']}.items():require(digest(p)==h,'Changed parent '+p)
    parent=Path(cfg['parent_root']);r=read(parent/'result.json');require(r['complete'] and r['numerical_checks_passed'] and read(parent/'independent_audit.json')['passed'],'Parent not qualified')
    original=read(parent/'registration.json')['protocol']
    for k in ['parameters','ligand_parameters','edge_conductance','variants']:require(cfg[k]==original[k],'Changed coefficients')
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'embryo/graph_cleavage.py',REPO/'embryo/network_formation.py',
        REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py',REPO/'tests/test_graph_daughter_exchange.py',REPO/'docs/graph_daughter_exchange.md']
    pins={str(p):digest(p) for p in paths};tasks=plan(cfg,'native')+plan(cfg,'dependent')
    root.mkdir(parents=True);(root/'source').mkdir();(root/'cases').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),protocol=cfg,sources_sha256=pins,tasks=tasks))
    for name in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[name]='1'
    started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=cfg['execution']['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
        for stage in ['native','dependent']:
            futures={pool.submit(solve_job,t,cfg,str(root)):t for t in plan(cfg,stage)}
            for future in as_completed(futures):
                try:records.append(future.result())
                except Exception as error:
                    write_new(root/'failure.json',dict(task=futures[future],error=repr(error),completed=len(records)))
                    for pending in futures:pending.cancel()
                    raise
                progress=dict(stage=stage,completed=len(records),total=len(tasks),elapsed_seconds=time.perf_counter()-started,last=records[-1]['key'])
                tmp=root/'progress.tmp';tmp.write_text(json.dumps(progress,indent=2)+'\n');tmp.replace(root/'progress.json')
                if len(records)%4==0:print(json.dumps(progress),flush=True)
    require(all(digest(p)==h for p,h in pins.items()),'Source changed during execution')
    r=summarize(root,cfg,records);r['cases']=records;r['elapsed_seconds']=time.perf_counter()-started
    write_new(root/'result.json',r);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print(json.dumps(dict(complete=True,numerical_checks_passed=r['numerical_checks_passed'],failed_checks=r['failed_checks'],output=str(root))),flush=True);return r


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--execute',action='store_true')
    args=p.parse_args();require(args.execute,'Read the protocol and pass --execute');run(args.output)
