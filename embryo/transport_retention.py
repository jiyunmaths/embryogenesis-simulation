"""Post-cue local/shared ligand comparison from a common saved physical state."""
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

from .ligand_pulse import ReceptionCue, metrics
from .network_formation import REPO, case, cell_fields, digest, read, require, write_new

PROTOCOL=REPO/'docs/common_state_transport_protocol.json'


def map_shared(source,context,n):
    """Preserve cell states and total budgets; uniform F needs no mixing reset."""
    y=np.asarray(source)
    require(y.shape==(4*n+3,) and np.isfinite(y).all(),'Invalid shared augmented state')
    require(context in ('local','well_mixed'),'Unknown context')
    return y.copy() if context=='well_mixed' else np.r_[y[:4*n],np.full(n,y[4*n]),y[-2:]]


def plan(cfg):
    tasks=[]
    for context in cfg['contexts']:
        for name in cfg['starts']:
            for variant in cfg['variants']:
                tasks.append(dict(key=f'{context}-{name}-{variant}',context=context,start=name,variant=variant,
                    parent=f'well_mixed-{name}-{variant}-prefix',
                    replay=f"well_mixed-{'no_cue' if name=='zero' else 'withdrawn_'+name}-{variant}-suffix"))
    require(len(tasks)==cfg['execution']['maximum_total_integrations'],'Changed bounded budget')
    return tasks


def solve_job(task,cfg,root):
    started=time.perf_counter();m=ReceptionCue(cfg,task['context'],0.)
    source=case(cfg['parent_root'],task['parent'])
    require(source['times'][-1]==cfg['start_time'] and
        np.array_equal(source['state'][-1],source['internal_state'][-1]),'Invalid source endpoint')
    y0=map_shared(source['state'][-1],task['context'],cfg['cells'])
    times=np.linspace(cfg['start_time'],cfg['duration'],
        int(round((cfg['duration']-cfg['start_time'])/cfg['observation_interval']))+1)
    v=cfg['variants'][task['variant']]
    sol=solve_ivp(m.rhs,(cfg['start_time'],cfg['duration']),y0,method=v['method'],
        rtol=v['rtol'],atol=v['atol'],max_step=cfg['max_step'],jac=m.jacobian,dense_output=True)
    require(sol.success and sol.t[-1]==cfg['duration'],task['key']+': '+sol.message)
    sampled=sol.sol(times).T;sampled[0]=sol.y[:,0];sampled[-1]=sol.y[:,-1]
    require(np.isfinite(sampled).all() and np.isfinite(sol.y).all(),'Nonfinite trajectory')
    path=Path(root)/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve existing case')
    np.savez_compressed(path,times=times,state=sampled,internal_times=sol.t,
        internal_state=sol.y.T,initial=y0,source_initial=source['state'][-1])
    record=dict(task,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,
        njev=sol.njev,nlu=sol.nlu,internal_states=len(sol.t),sha256=digest(path))
    write_new(path.with_suffix('.json'),record)
    return record


def summarize(root,cfg,records):
    checks=[];outcomes=[];n=cfg['cells'];limits=cfg['limits'];tasks=plan(cfg)
    cache={t['key']:case(root,t['key']) for t in tasks}
    def check(name,value,limit):
        checks.append(dict(name=name,value=float(value),limit=limit,
            passed=bool(np.isfinite(value) and value<=limit)))
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];m=ReceptionCue(cfg,t['context'],0.);size=m.n_variables
        source=case(cfg['parent_root'],t['parent'])['state'][-1]
        expected=map_shared(source,t['context'],n)
        check(key+':source-mapping',float(not all(np.array_equal(expected,a) for a in
            [d['initial'],y[0],d['internal_state'][0]])),0.)
        check(key+':source-snapshot',float(not np.array_equal(source,d['source_initial'])),0.)
        check(key+':interval',max(abs(d['internal_times'][0]-cfg['start_time']),
            abs(d['internal_times'][-1]-cfg['duration'])),0.)
        fields=cell_fields(y,t['context'],n)
        other_context='well_mixed' if t['context']=='local' else 'local'
        pair=cache[f"{other_context}-{t['start']}-{t['variant']}"]
        check(key+':paired-initial-fields',np.max(abs(fields[0]-cell_fields(pair['state'][0],other_context,n))),0.)
        check(key+':paired-initial-budgets',np.max(abs(y[0,-2:]-pair['state'][0,-2:])),0.)
        if t['context']=='local':
            shared=ReceptionCue(cfg,'well_mixed',0.)
            dl=m.rhs(cfg['start_time'],y[0]);ds=shared.rhs(cfg['start_time'],pair['state'][0])
            check(key+':initial-cell-rhs',np.max(abs(dl[:4*n]-ds[:4*n])/m.upper_bounds[:4*n]),1e-12)
            check(key+':initial-mean-ligand-rhs',abs(dl[4*n:5*n].mean()-ds[4*n]),1e-12)
            check(key+':initial-budget-rhs',np.max(abs(dl[-2:]-ds[-2:])),1e-12)
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            check(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/m.upper_bounds)),
                float(np.max(z[:,:size]/m.upper_bounds-1))),limits['physical_box'])
            amount=z[:,4*n:5*n].sum(1) if t['context']=='local' else n*z[:,4*n]
            P,D=z[:,-2],z[:,-1];origin=n*cfg['initial_ligand_concentration']
            error=abs(amount-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])
            check(key+':budget-'+label,error.max(),limits['budget'])
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['context']}-{t['start']}-{cfg['primary_variant']}"]['state'][:,:size]
            check(key+':path',np.max(abs(y[:,:size]-other)/m.upper_bounds),limits['normalized_path'])
            eligible=(y[:,:size]>limits['log_floor']*m.upper_bounds)&(other>limits['log_floor']*m.upper_bounds)
            check(key+':positive-log',np.max(abs(np.log(y[:,:size][eligible])-np.log(other[eligible])),initial=0.),limits['positive_log_path'])
        if t['context']=='well_mixed':
            old=case(cfg['parent_root'],t['replay'])
            check(key+':replay-times',float(not np.array_equal(d['times'],old['times'])),0.)
            check(key+':source-replay',np.max(abs(y[:,:size]-old['state'][:,:size])/m.upper_bounds),limits['source_replay'])
            check(key+':source-budget-replay',np.max(abs(y[:,-2:]-old['state'][:,-2:]))/max(1.,float(np.max(abs(old['state'][:,-2:])))),limits['source_replay'])
        if t['start']=='zero':
            scales=np.r_[m.base.cell.upper_bounds,m.upper_bounds[4*n]]
            check(key+':uniformity',np.max(np.ptp(fields/scales,axis=1)),limits['uniformity'])
            check(key+':common-reference',np.max(abs(fields-cell_fields(pair['state'],other_context,n))/scales),limits['uniform_reference'])
        if t['start']=='plus':
            other=cache[key.replace('-plus-','-minus-')]['state']
            scales=np.r_[m.base.cell.upper_bounds,m.upper_bounds[4*n]]
            check(key+':rotation',np.max(abs(np.roll(fields,1,axis=1)-cell_fields(other,t['context'],n))/scales),limits['rotation'])
        outcome=metrics(d,t['context'],dict(cfg,cue=dict(end=cfg['start_time'])))
        if t['start']=='zero':outcome['classification']='no_cue_control'
        outcomes.append(dict(context=t['context'],start=t['start'],variant=t['variant'],**outcome))
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),checks=checks,
        failed_checks=[c for c in checks if not c['passed']],outcomes=outcomes,
        integrations=len(records),new_prefix_integrations=0,root_calls=0,fits=0,
        experimental_comparison_performed=False,new_developmental_histories=0,
        late_outcomes_opened=False,reserved_reporter_outcomes_opened=False)


def run(root):
    cfg=read(PROTOCOL);root=Path(root);require(not root.exists(),'Preserve existing output')
    require(cfg['version']=='common-state-transport-v1' and cfg['cells']==16,'Changed design')
    parent=Path(cfg['parent_root'])
    require(digest(REPO/cfg['parent_protocol'])==cfg['parent_protocol_sha256'],'Changed parent protocol')
    for name in ('result','registration','verification'):
        require(digest(parent/(name+'.json'))==cfg['parent_'+name+'_sha256'],'Changed parent '+name)
    require(digest(parent/'independent_audit.json')==cfg['parent_audit_sha256'],'Changed parent audit')
    accepted=read(parent/'result.json')
    require(accepted['complete'] and accepted['numerical_checks_passed'] and read(parent/'independent_audit.json')['passed'],'Parent not accepted')
    source_cfg=read(REPO/cfg['parent_protocol'])
    for name in ('parameters','ligand_parameters','edge_conductance','variants'):
        require(cfg[name]==source_cfg[name],'Changed source '+name)
    for path,pin in cfg['source_files'].items():require(digest(parent/path)==pin,'Changed source array '+path)
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'embryo/ligand_pulse.py',REPO/'embryo/network_formation.py',
        REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py',REPO/'tests/test_transport_retention.py',
        REPO/'docs/common_state_transport.md',REPO/cfg['parent_protocol']]
    pins={str(p):digest(p) for p in paths};tasks=plan(cfg)
    root.mkdir(parents=True);(root/'source').mkdir();(root/'cases').mkdir()
    for i,p in enumerate(paths):shutil.copyfile(p,root/'source'/f'{i:02d}-{p.name}')
    write_new(root/'registration.json',dict(registered_at_utc=datetime.now(timezone.utc).isoformat(),
        protocol=cfg,sources_sha256=pins,tasks=tasks))
    for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[name]='1'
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
    require(all(digest(p)==pins[str(p)] for p in paths),'Source changed during execution')
    result=summarize(root,cfg,records);result['elapsed_seconds']=time.perf_counter()-started;result['cases']=records
    write_new(root/'result.json',result)
    write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print(json.dumps(dict(complete=True,numerical_checks_passed=result['numerical_checks_passed'],failed_checks=result['failed_checks'],output=str(root))),flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--execute',action='store_true');args=parser.parse_args()
    require(args.execute,'Read the protocol and pass --execute');run(args.output)
