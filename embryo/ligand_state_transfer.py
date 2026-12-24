"""Bounded 2x2 inherited-state comparison under one local ligand law."""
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

PROTOCOL=REPO/'docs/ligand_state_transfer_protocol.json'


def compose(cell_source,cell_context,ligand_source,ligand_context,n):
    """Copy the intracellular block; ligand history includes its total budgets."""
    for source,context in [(cell_source,cell_context),(ligand_source,ligand_context)]:
        require(context in ('local','well_mixed'),'Unknown donor context')
        require(np.asarray(source).shape==(4*n+(n if context=='local' else 1)+2,)
                and np.isfinite(source).all(),'Invalid donor state')
    C=np.asarray(cell_source);L=np.asarray(ligand_source)
    amounts=L[4*n:-2].copy() if ligand_context=='local' else np.full(n,L[4*n])
    return np.r_[C[:4*n],amounts,L[-2:]]


def plan(cfg):
    result=[]
    for c in cfg['cell_donors']:
        for l in cfg['ligand_donors']:
            for sign in cfg['signs']:
                for variant in cfg['variants']:
                    result.append(dict(key=f'C-{c}-F-{l}-{sign}-{variant}',cell_donor=c,ligand_donor=l,
                        sign=sign,variant=variant,cell_parent=f'{c}-{sign}-{variant}-prefix',
                        ligand_parent=f'{l}-{sign}-{variant}-prefix'))
    require(len(result)==cfg['execution']['maximum_total_integrations'],'Changed bounded budget')
    return result


def replay_target(task,cfg):
    if task['cell_donor']==task['ligand_donor']=='local':
        return Path(cfg['parent_root']),f"local-withdrawn_{task['sign']}-{task['variant']}-suffix"
    if task['cell_donor']==task['ligand_donor']=='well_mixed':
        return Path(cfg['common_root']),f"local-{task['sign']}-{task['variant']}"
    return None


def source_state(cfg,key):
    d=case(cfg['parent_root'],key)
    require(d['times'][-1]==cfg['start_time'] and
        np.array_equal(d['state'][-1],d['internal_state'][-1]),'Invalid source endpoint')
    return d['state'][-1]


def solve_job(task,cfg,root):
    started=time.perf_counter();m=ReceptionCue(cfg,'local',0.)
    C=source_state(cfg,task['cell_parent']);L=source_state(cfg,task['ligand_parent'])
    y0=compose(C,task['cell_donor'],L,task['ligand_donor'],cfg['cells'])
    times=np.linspace(cfg['start_time'],cfg['duration'],cfg['samples']);v=cfg['variants'][task['variant']]
    sol=solve_ivp(m.rhs,(cfg['start_time'],cfg['duration']),y0,method=v['method'],rtol=v['rtol'],
        atol=v['atol'],max_step=cfg['max_step'],jac=m.jacobian,dense_output=True)
    require(sol.success and sol.t[-1]==cfg['duration'],task['key']+': '+sol.message)
    y=sol.sol(times).T;y[0]=sol.y[:,0];y[-1]=sol.y[:,-1]
    require(np.isfinite(y).all() and np.isfinite(sol.y).all(),'Nonfinite trajectory')
    path=Path(root)/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve existing case')
    np.savez_compressed(path,times=times,state=y,internal_times=sol.t,internal_state=sol.y.T,
        initial=y0,cell_source=C,ligand_source=L)
    record=dict(task,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,njev=sol.njev,
        nlu=sol.nlu,internal_states=len(sol.t),sha256=digest(path))
    write_new(path.with_suffix('.json'),record)
    return record


def interpret(outcomes,variant,sign):
    lookup={(o['cell_donor'],o['ligand_donor']):o['classification'] for o in outcomes
            if o['variant']==variant and o['sign']==sign}
    if lookup.get(('local','local'))!='erased' or lookup.get(('well_mixed','well_mixed'))!='retained':
        return 'baseline_outcomes_differ'
    a=lookup[('local','well_mixed')];b=lookup[('well_mixed','local')]
    return {('erased','retained'):'follows_intracellular_donor',
            ('retained','erased'):'follows_ligand_donor',
            ('retained','retained'):'either_block_replacement_rescues',
            ('erased','erased'):'both_shared_blocks_required'}.get((a,b),'unclassified')


def summarize(root,cfg,records):
    tasks=plan(cfg);cache={t['key']:case(root,t['key']) for t in tasks};checks=[];outcomes=[]
    n=cfg['cells'];limits=cfg['limits'];m=ReceptionCue(cfg,'local',0.);size=m.n_variables
    scales=np.r_[m.base.cell.upper_bounds,m.upper_bounds[4*n]]
    def check(name,value,limit):
        checks.append(dict(name=name,value=float(value),limit=limit,
            passed=bool(np.isfinite(value) and value<=limit)))
    def paired(t,c=None,l=None,sign=None,variant=None):
        return cache[f"C-{c or t['cell_donor']}-F-{l or t['ligand_donor']}-{sign or t['sign']}-{variant or t['variant']}"]
    for t in tasks:
        key=t['key'];d=cache[key];y=d['state'];C=source_state(cfg,t['cell_parent']);L=source_state(cfg,t['ligand_parent'])
        expected=compose(C,t['cell_donor'],L,t['ligand_donor'],n)
        check(key+':mapping',float(not all(np.array_equal(expected,v) for v in [d['initial'],y[0],d['internal_state'][0]])),0.)
        check(key+':source-snapshots',float(not(np.array_equal(C,d['cell_source']) and np.array_equal(L,d['ligand_source']))),0.)
        check(key+':interval',max(abs(d['internal_times'][0]-cfg['start_time']),abs(d['internal_times'][-1]-cfg['duration'])),0.)
        c2='local' if t['cell_donor']=='well_mixed' else 'well_mixed'
        l2='local' if t['ligand_donor']=='well_mixed' else 'well_mixed'
        check(key+':fixed-ligand-block',np.max(abs(y[0,4*n:]-paired(t,c=c2)['state'][0,4*n:])),0.)
        check(key+':fixed-cell-block',np.max(abs(y[0,:4*n]-paired(t,l=l2)['state'][0,:4*n])),0.)
        a=m.rhs(cfg['start_time'],y[0])[:4*n].reshape(n,4)
        b=m.rhs(cfg['start_time'],paired(t,l=l2)['state'][0])[:4*n].reshape(n,4)
        check(key+':fixed-cell-initial-GNR-rhs',np.max(abs(a[:,:3]-b[:,:3])),0.)
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            check(key+':box-'+label,max(0.,float(np.max(-z[:,:size]/m.upper_bounds)),float(np.max(z[:,:size]/m.upper_bounds-1))),limits['physical_box'])
            Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1];origin=n*cfg['initial_ligand_concentration']
            residual=abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])
            check(key+':budget-'+label,residual.max(),limits['budget'])
        if t['variant']!=cfg['primary_variant']:
            other=paired(t,variant=cfg['primary_variant'])['state'][:,:size]
            check(key+':path',np.max(abs(y[:,:size]-other)/m.upper_bounds),limits['normalized_path'])
            mask=(y[:,:size]>limits['log_floor']*m.upper_bounds)&(other>limits['log_floor']*m.upper_bounds)
            check(key+':positive-log',np.max(abs(np.log(y[:,:size][mask])-np.log(other[mask])),initial=0.),limits['positive_log_path'])
        target=replay_target(t,cfg)
        if target:
            old=case(*target)
            check(key+':replay-times',float(not np.array_equal(d['times'],old['times'])),0.)
            check(key+':source-replay',np.max(abs(y[:,:size]-old['state'][:,:size])/m.upper_bounds),limits['source_replay'])
            check(key+':source-budget-replay',np.max(abs(y[:,-2:]-old['state'][:,-2:]))/max(1.,float(np.max(abs(old['state'][:,-2:])))),limits['source_replay'])
        if t['sign']=='plus':
            f=cell_fields(y,'local',n);other=cell_fields(paired(t,sign='minus')['state'],'local',n)
            check(key+':rotation',np.max(abs(np.roll(f,1,axis=1)-other)/scales),limits['rotation'])
        outcomes.append(dict(cell_donor=t['cell_donor'],ligand_donor=t['ligand_donor'],sign=t['sign'],variant=t['variant'],
            **metrics(d,'local',dict(cfg,cue=dict(end=cfg['start_time'])))))
    conclusions=[dict(variant=v,sign=s,interpretation=interpret(outcomes,v,s)) for v in cfg['variants'] for s in cfg['signs']]
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),checks=checks,
        failed_checks=[c for c in checks if not c['passed']],outcomes=outcomes,interpretations=conclusions,
        integrations=len(records),new_prefix_integrations=0,root_calls=0,fits=0,new_developmental_histories=0,
        experimental_comparison_performed=False,late_outcomes_opened=False,reserved_reporter_outcomes_opened=False)


def run(root):
    cfg=read(PROTOCOL);root=Path(root);require(not root.exists(),'Preserve existing output')
    require(cfg['version']=='ligand-state-transfer-v1' and cfg['cells']==16,'Changed design')
    for path,pin in {**cfg['parent_receipts'],**cfg['source_files']}.items():require(digest(path)==pin,'Changed parent '+path)
    for folder in [cfg['parent_root'],cfg['common_root']]:
        r=read(Path(folder)/'result.json');a=read(Path(folder)/'independent_audit.json')
        require(r['complete'] and r['numerical_checks_passed'] and a['passed'],'Parent not qualified')
        p=read(Path(folder)/'registration.json')['protocol']
        for k in ['parameters','ligand_parameters','edge_conductance','variants']:require(cfg[k]==p[k],'Changed coefficients')
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'embryo/ligand_pulse.py',REPO/'embryo/network_formation.py',
        REPO/'embryo/spatial_ligand.py',REPO/'embryo/tristable.py',REPO/'tests/test_ligand_state_transfer.py',REPO/'docs/ligand_state_transfer.md']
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
    require(all(digest(p)==pin for p,pin in pins.items()),'Source changed during execution')
    r=summarize(root,cfg,records);r['cases']=records;r['elapsed_seconds']=time.perf_counter()-started
    write_new(root/'result.json',r);write_new(root/'completion.json',dict(result_sha256=digest(root/'result.json'),registration_sha256=digest(root/'registration.json')))
    print(json.dumps(dict(complete=True,numerical_checks_passed=r['numerical_checks_passed'],failed_checks=r['failed_checks'],output=str(root))),flush=True)
    return r


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--execute',action='store_true');args=parser.parse_args();require(args.execute,'Read the protocol and pass --execute');run(args.output)
