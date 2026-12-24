"""Bounded, source-pinned temporary reception-cue assay; no mechanics or fits."""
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

from .network_formation import (REPO, case, cell_fields, digest, initial,
    make_model, read, require, ring, write_new)

PROTOCOL = REPO/'docs/regulatory_ligand_pulse_protocol.json'


class ReceptionCue:
    """Replace intracellular signal reading only; preserve full ligand budgets."""
    def __init__(self, cfg, context, amplitude):
        require(context in cfg['contexts'], 'Unknown context')
        require(np.isfinite(amplitude) and abs(amplitude)<1, 'Positive reception required')
        self.base = make_model(cfg, context)
        self.context, self.n = context, cfg['cells']
        self.weights = 1+amplitude*(-1.)**np.arange(self.n)
        self.g = ring(self.n, cfg['edge_conductance'])
        self.n_variables = self.base.n_variables
        self.upper_bounds = self.base.upper_bounds

    def rhs(self, t, state):
        y=np.asarray(state)
        require(y.shape==(self.n_variables+2,), 'Invalid augmented state')
        d=(self.base.augmented_rhs(t,y,self.g) if self.context=='local'
           else self.base.augmented_rhs(t,y))
        for i,w in enumerate(self.weights):
            j=4*self.n+(i if self.context=='local' else 0)
            d[4*i:4*i+4]=self.base.cell.rhs(y[4*i:4*i+4], w*y[j])
        return d

    def jacobian(self, t, state):
        y=np.asarray(state)
        J=(self.base.augmented_jacobian(t,y,self.g) if self.context=='local'
           else self.base.augmented_jacobian(t,y))
        for i,w in enumerate(self.weights):
            j=4*self.n+(i if self.context=='local' else 0)
            x=y[4*i:4*i+4];S=w*y[j]
            J[4*i:4*i+4,4*i:4*i+4]=self.base.cell.jacobian(x,S)
            J[4*i:4*i+4,j]=w*self.base.cell.signal_derivative(x,S)
        return J


def plan(cfg, stage):
    tasks=[]
    for context in cfg['contexts']:
        for variant in cfg['variants']:
            for name,a in [('zero',0.),('plus',cfg['cue']['amplitude']),('minus',-cfg['cue']['amplitude'])]:
                parent=f'{context}-{name}-{variant}-prefix'
                if stage=='prefix':
                    tasks.append(dict(key=parent,context=context,variant=variant,amplitude=a,stage=stage))
                else:
                    arms=['no_cue'] if name=='zero' else ['withdrawn_'+name,'maintained_'+name]
                    for arm in arms:
                        tasks.append(dict(key=f'{context}-{arm}-{variant}-suffix',context=context,
                            variant=variant,amplitude=a if arm.startswith('maintained') else 0.,
                            stage=stage,parent=parent,arm=arm))
    require(stage in ('prefix','suffix'), 'Unknown stage')
    require(len(tasks)==cfg['execution'][stage+'_integrations'], 'Changed bounded budget')
    return tasks


def solve_segment(task,cfg,root):
    started=time.perf_counter();m=ReceptionCue(cfg,task['context'],task['amplitude'])
    switch=cfg['cue']['end'];variant=cfg['variants'][task['variant']]
    if task['stage']=='prefix':
        # Uniform start; no receptor perturbation in this experiment.
        y0=initial(cfg,task['context'],'uniform');begin,end=0.,switch
    else:
        y0=case(root,task['parent'])['state'][-1].copy();begin,end=switch,cfg['duration']
    times=np.linspace(begin,end,int(round((end-begin)/cfg['max_step']))+1)
    sol=solve_ivp(m.rhs,(begin,end),y0,method=variant['method'],rtol=variant['rtol'],
        atol=variant['atol'],max_step=cfg['max_step'],jac=m.jacobian,dense_output=True)
    require(sol.success and sol.t[-1]==end,task['key']+': '+sol.message)
    sampled=sol.sol(times).T
    # Dense polynomial evaluation at a mesh point can introduce a last-bit
    # difference. Record actual solver endpoints for bitwise fork continuity.
    sampled[0]=sol.y[:,0];sampled[-1]=sol.y[:,-1]
    require(np.isfinite(sampled).all() and np.isfinite(sol.y).all(),'Nonfinite trajectory')
    path=Path(root)/'cases'/f"{task['key']}.npz"
    require(not path.exists(),'Preserve existing segment')
    np.savez_compressed(path,times=times,state=sampled,internal_times=sol.t,
                        internal_state=sol.y.T,initial=y0)
    record=dict(task,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,
        njev=sol.njev,nlu=sol.nlu,internal_states=len(sol.t),sha256=digest(path))
    write_new(path.with_suffix('.json'),record)
    return record


def trajectory(root,task):
    p=case(root,task['parent']);q=case(root,task['key'])
    return dict(times=np.r_[p['times'],q['times'][1:]],
        state=np.concatenate([p['state'],q['state'][1:]]),
        internal_times=np.r_[p['internal_times'],q['internal_times'][1:]],
        internal_state=np.concatenate([p['internal_state'],q['internal_state'][1:]]))


def metrics(data,context,cfg):
    fields=cell_fields(data['state'],context,cfg['cells'])
    scales=make_model(cfg,'well_mixed',1).upper_bounds
    z=fields[...,:2]/scales[:2];center=z-z.mean(axis=1,keepdims=True)
    ranges=np.ptp(z,axis=1);cov=np.mean(center[...,0]*center[...,1],axis=1)
    projection=np.mean(center*((-1.)**np.arange(cfg['cells']))[None,:,None],axis=1)
    resolved=(ranges>cfg['limits']['opposing_range']).all(axis=1)&(cov<0)
    late=data['times']>=cfg['duration']-cfg['late_window']
    idx=np.flatnonzero(data['times']==cfg['cue']['end'])[0]
    at_switch=bool(resolved[idx]);final=bool(resolved[late].all())
    same=bool(np.all(projection[late]*projection[idx]>0))
    classification=('retained' if final and at_switch and same else
        'delayed_formation' if final and not at_switch else
        'late_reoriented' if final else 'erased' if at_switch else 'not_established')
    F=fields[...,-1];v=(-1.)**np.arange(cfg['cells'])
    return dict(resolved_at_switch=at_switch,sustained_late=final,orientation_preserved=same,
        classification=classification,ranges_at_switch=ranges[idx].tolist(),
        final_ranges=ranges[-1].tolist(),late_minimum_ranges=ranges[late].min(axis=0).tolist(),
        projections_at_switch=projection[idx].tolist(),final_projections=projection[-1].tolist(),
        final_ligand_range=float(np.ptp(F[-1])),final_ligand_mean=float(F[-1].mean()),
        # Caller records maintained bias separately; withdrawn S=F at the end.
        ligand_contrast_projection=float(np.mean((F[-1]-F[-1].mean())*v)))


def summarize(root,cfg,records):
    checks=[];outcomes=[];primary=cfg['primary_variant'];limits=cfg['limits'];n=cfg['cells']
    def check(name,value,limit):
        checks.append(dict(name=name,value=float(value),limit=limit,
            passed=bool(np.isfinite(value) and value<=limit)))
    tasks=plan(cfg,'suffix');cache={t['key']:trajectory(root,t) for t in tasks}
    source=np.load(cfg['source_pair']['paths'],allow_pickle=False)
    scales=make_model(cfg,'well_mixed',1).upper_bounds
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];q=case(root,key);p=case(root,t['parent'])
        m=ReceptionCue(cfg,t['context'],t['amplitude']);size=m.n_variables
        check(key+':fork',float(not(np.array_equal(p['state'][-1],q['initial']) and
            np.array_equal(q['initial'],q['state'][0]) and
            np.array_equal(q['initial'],q['internal_state'][0]))),0.)
        check(key+':switch',max(abs(p['internal_times'][-1]-cfg['cue']['end']),
            abs(q['internal_times'][0]-cfg['cue']['end'])),0.)
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            check(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/m.upper_bounds)),
                float(np.max(z[:,:size]/m.upper_bounds-1))),limits['physical_box'])
            amount=z[:,4*n:4*n+n].sum(1) if t['context']=='local' else n*z[:,4*n]
            origin=n*cfg['initial_ligand_concentration'];P,D=z[:,-2],z[:,-1]
            error=abs(amount-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])
            check(key+':budget-'+label,error.max(),limits['budget'])
        if t['variant']!=primary:
            refkey=f"{t['context']}-{t['arm']}-{primary}-suffix"
            other=cache[refkey]['state'][:,:size]
            check(key+':path',np.max(abs(y[:,:size]-other)/m.upper_bounds),limits['normalized_path'])
            eligible=(y[:,:size]>limits['log_floor']*m.upper_bounds)&(other>limits['log_floor']*m.upper_bounds)
            check(key+':positive-log',np.max(abs(np.log(y[:,:size][eligible])-np.log(other[eligible])),initial=0.),limits['positive_log_path'])
        fields=cell_fields(y,t['context'],n)
        if t['arm']=='no_cue':
            check(key+':uniformity',np.max(np.ptp(fields/scales,axis=1)),limits['uniformity'])
            other_context='well_mixed' if t['context']=='local' else 'local'
            other=cache[f"{other_context}-no_cue-{t['variant']}-suffix"]['state']
            check(key+':common-reference',np.max(abs(fields-cell_fields(other,other_context,n))/scales),limits['uniform_reference'])
        elif t['arm'].endswith('plus'):
            other=cache[key.replace('_plus-','_minus-')]['state']
            check(key+':rotation',np.max(abs(np.roll(fields,1,axis=1)-cell_fields(other,t['context'],n))/scales),limits['rotation'])
        if t['context']=='well_mixed' and t['arm'].startswith('maintained'):
            sign='positive_mapping' if t['arm'].endswith('plus') else 'negative_mapping'
            oldkey=f"published__{cfg['source_pair'][sign]}__{t['variant']}"
            old=source[oldkey+'__sampled_states']
            expected=np.concatenate((old[:,:8].reshape(len(old),2,4)[:,np.arange(n)%2,:],
                np.broadcast_to(old[:,8,None,None],(len(old),n,1))),axis=2)
            check(key+':source-replay',np.max(abs(fields-expected)/scales),limits['source_replay'])
            oldbudget=source[oldkey+'__sampled_budgets']*n
            check(key+':source-budget-replay',np.max(abs(y[:,-2:]-oldbudget))/max(1.,float(np.max(abs(oldbudget)))),limits['source_replay'])
        if t['variant']==primary:
            outcome=metrics(d,t['context'],cfg)
            if not t['arm'].startswith('withdrawn'):
                outcome['classification']=('sustained_under_bias' if outcome['sustained_late'] else 'not_sustained_under_bias') if t['arm'].startswith('maintained') else 'no_cue_control'
            F=fields[-1,:,-1];weights=1+t['amplitude']*(-1.)**np.arange(n)
            outcomes.append(dict(context=t['context'],arm=t['arm'],**outcome,
                final_perceived_signal_range=float(np.ptp(F*weights))))
    source.close()
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),checks=checks,
        failed_checks=[c for c in checks if not c['passed']],outcomes=outcomes,
        segment_integrations=len(records),represented_trajectories=len(tasks),root_calls=0,fits=0,
        experimental_comparison_performed=False,new_developmental_histories=0,
        late_outcomes_opened=False,reserved_reporter_outcomes_opened=False)


def run(root):
    cfg=read(PROTOCOL);root=Path(root)
    require(not root.exists(),'Preserve existing output')
    require(cfg['version']=='regulatory-ligand-pulse-v1' and cfg['cells']==16,'Changed design')
    parent=read(REPO/cfg['parent_protocol'])
    require(digest(REPO/cfg['parent_protocol'])==cfg['parent_protocol_sha256'],'Changed parent protocol')
    require(cfg['parameters']==parent['parameters'] and cfg['ligand_parameters']==parent['ligand_parameters'],'Changed coefficients')
    for pathkey,hashkey in [('parent_configuration','parent_configuration_sha256'),('author_ode','author_ode_sha256')]:
        path=Path(cfg[pathkey]);path=path if path.is_absolute() else REPO/path
        require(digest(path)==cfg[hashkey],'Changed source '+pathkey)
    for key in ('summary','paths'):
        require(digest(cfg['source_pair'][key])==cfg['source_pair'][key+'_sha256'],'Changed source pair')
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',
        REPO/'embryo/tristable.py',REPO/'tests/test_ligand_pulse.py',REPO/'docs/regulatory_ligand_pulse.md',
        REPO/cfg['parent_protocol'],REPO/cfg['parent_configuration'],Path(cfg['author_ode'])]
    pins={str(p):digest(p) for p in paths}
    root.mkdir(parents=True);(root/'source').mkdir();(root/'cases').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),
        protocol=cfg,sources_sha256=pins,tasks=plan(cfg,'prefix')+plan(cfg,'suffix')))
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[name]='1'
    started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=cfg['execution']['workers'],mp_context=multiprocessing.get_context('spawn')) as pool:
        for stage in ('prefix','suffix'):
            futures={pool.submit(solve_segment,t,cfg,str(root)):t for t in plan(cfg,stage)}
            for future in as_completed(futures):
                try:records.append(future.result())
                except Exception as error:
                    write_new(root/'failure.json',dict(task=futures[future],error=repr(error),completed=len(records)))
                    for pending in futures:pending.cancel()
                    raise
                progress=dict(stage=stage,completed=len(records),total=cfg['execution']['maximum_total_integrations'],
                    elapsed_seconds=time.perf_counter()-started,last=records[-1]['key'])
                tmp=root/'progress.tmp';tmp.write_text(json.dumps(progress,indent=2)+'\n');tmp.replace(root/'progress.json')
                if len(records)%8==0:print(json.dumps(progress),flush=True)
    require(all(digest(p)==pins[str(p)] for p in paths),'Source changed during execution')
    result=summarize(root,cfg,records);result['elapsed_seconds']=time.perf_counter()-started;result['cases']=records
    write_new(root/'result.json',result)
    write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print(json.dumps(dict(complete=True,numerical_checks_passed=result['numerical_checks_passed'],failed_checks=result['failed_checks'],output=str(root))),flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--execute',action='store_true')
    args=parser.parse_args();require(args.execute,'Read the protocol and pass --execute');run(args.output)
