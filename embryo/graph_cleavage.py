"""One conservative graph cleavage with exact-lift and context controls."""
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

from .network_formation import REPO, case, digest, read, require, ring, write_new
from .spatial_ligand import SpatialLigandCircuit

PROTOCOL=REPO/'docs/graph_cleavage_protocol.json'


def prepare(source,cfg,arm):
    n=cfg['cells'];y=np.asarray(source)
    require(arm in cfg['arms'],'Unknown cleavage arm')
    require(y.shape==(5*n+2,) and np.isfinite(y).all(),'Invalid source state')
    require(cfg['parent_capacity']==1. and cfg['daughter_fraction']==.5,'This pilot uses equal cleavage only')
    parent=ring(n,cfg['edge_conductance'])
    if arm=='undivided':
        return dict(state=y.copy(),capacities=np.ones(n),family=np.arange(n),conductances=parent)
    cells=np.repeat(y[:4*n].reshape(n,4),2,axis=0)
    if arm=='ring_erased':cells[:]=y[:4*n].reshape(n,4).mean(axis=0)
    state=np.r_[cells.ravel(),np.repeat(y[4*n:5*n]/2,2),y[-2:]]
    if arm=='lifted':
        g=np.repeat(np.repeat(parent,2,axis=0),2,axis=1)/4
        for i in range(n):g[2*i,2*i+1]=g[2*i+1,2*i]=2*cfg['edge_conductance']
    else:g=ring(2*n,2*cfg['edge_conductance'])
    return dict(state=state,capacities=np.full(2*n,.5),family=np.repeat(np.arange(n),2),conductances=g)


def model(cfg,prepared):
    n=len(prepared['capacities'])
    return SpatialLigandCircuit(cfg['parameters'],cfg['ligand_parameters'],prepared['capacities'],n,
        initial_ligand_amounts=prepared['state'][4*n:5*n])


def fields(states,capacities):
    y=np.asarray(states);n=len(capacities)
    return np.concatenate([y[...,:4*n].reshape(*y.shape[:-1],n,4),
        (y[...,4*n:5*n]/capacities)[...,None]],axis=-1)


def family_fields(f,capacities,family):
    # Every family has fixed equal-capacity descendants in this pilot.
    return np.stack([np.average(f[...,family==i,:],axis=-2,weights=capacities[family==i])
                     for i in range(int(np.max(family))+1)],axis=-2)


def spectrum(prepared,parent_n):
    c=prepared['capacities'];g=prepared['conductances'];K=-g.copy();np.fill_diagonal(K,g.sum(1))
    H=K/np.sqrt(c[:,None]*c[None,:]);values=np.linalg.eigvalsh(H)
    v=((-1.)**np.arange(parent_n))[prepared['family']]
    lam=float(v@K@v/np.sum(c*v*v));residual=float(np.max(abs(K@v/c-lam*v)))
    return dict(eigenvalues=values.tolist(),inherited_motif_eigenvalue=lam,motif_residual=residual,
                capacity_sum=float(c.sum()),edge_conductance_maximum=float(g.max()))


def plan(cfg):
    tasks=[dict(key=f'{a}-{s}-{v}',arm=a,sign=s,variant=v,
        parent=cfg['source_template'].format(sign=s,variant=v))
        for a in cfg['arms'] for s in cfg['signs'] for v in cfg['variants']]
    require(len(tasks)==cfg['execution']['maximum_total_integrations'],'Changed bounded budget')
    return tasks


def solve_job(task,cfg,root):
    started=time.perf_counter();source=case(cfg['parent_root'],task['parent'])
    require(source['times'][-1]==cfg['start_time'] and np.array_equal(source['state'][-1],source['internal_state'][-1]),'Invalid source endpoint')
    p=prepare(source['state'][-1],cfg,task['arm']);m=model(cfg,p);g=p['conductances'];v=cfg['variants'][task['variant']]
    times=np.linspace(cfg['start_time'],cfg['duration'],cfg['samples'])
    sol=solve_ivp(lambda t,y:m.augmented_rhs(t,y,g),(cfg['start_time'],cfg['duration']),p['state'],
        method=v['method'],rtol=v['rtol'],atol=v['atol'],max_step=cfg['max_step'],
        jac=lambda t,y:m.augmented_jacobian(t,y,g),dense_output=True)
    require(sol.success and sol.t[-1]==cfg['duration'],task['key']+': '+sol.message)
    y=sol.sol(times).T;y[0]=sol.y[:,0];y[-1]=sol.y[:,-1]
    require(np.isfinite(y).all() and np.isfinite(sol.y).all(),'Nonfinite trajectory')
    path=Path(root)/'cases'/f"{task['key']}.npz";require(not path.exists(),'Preserve existing case')
    np.savez_compressed(path,times=times,state=y,internal_times=sol.t,internal_state=sol.y.T,
        initial=p['state'],capacities=p['capacities'],family=p['family'],conductances=g,source_initial=source['state'][-1])
    record=dict(task,success=True,seconds=time.perf_counter()-started,nfev=sol.nfev,njev=sol.njev,
        nlu=sol.nlu,internal_states=len(sol.t),sha256=digest(path))
    write_new(path.with_suffix('.json'),record);return record


def outcome(d,task,cfg,scales):
    c=d['capacities'];f=fields(d['state'],c);z=f[...,:2]/scales[:2]
    ranges=np.ptp(z,axis=1);center=z-z.mean(axis=1,keepdims=True)
    cov=np.mean(center[...,0]*center[...,1],axis=1)
    families=family_fields(f,c,d['family'])[...,:2]/scales[:2]
    v=(-1.)**np.arange(cfg['cells']);projections=np.mean((families-families.mean(1,keepdims=True))*v[None,:,None],axis=1)
    source=d['source_initial'][:4*cfg['cells']].reshape(cfg['cells'],4)[:,:2]/scales[:2]
    reference=np.mean((source-source.mean(0))*v[:,None],axis=0)
    late=d['times']>=cfg['duration']-cfg['late_window']
    sustained=bool(np.all(ranges[late]>cfg['limits']['opposing_range']) and np.all(cov[late]<0))
    same=bool(np.all(projections[late]*reference>0));reverse=bool(np.all(projections[late]*reference<0))
    if task['arm']=='ring_erased':
        classification='no_resolved_reconstruction' if not sustained else 'reconstructed_donor_aligned' if same else 'reconstructed_donor_reversed' if reverse else 'reconstructed_other'
    else:classification='lost' if not sustained else 'retained' if same else 'donor_reversed' if reverse else 'reorganized'
    return dict(sustained_opposing_contrast=sustained,classification=classification,
        initial_ranges=ranges[0].tolist(),final_ranges=ranges[-1].tolist(),late_minimum_ranges=ranges[late].min(0).tolist(),
        source_projection=reference.tolist(),final_family_projection=projections[-1].tolist(),
        donor_alignment_preserved=same,donor_alignment_reversed=reverse,final_ligand_range=float(np.ptp(f[-1,:,4])),
        daughter_activity_copy_imposed=task['arm'] in ('lifted','ring_inherit'),
        autonomous_identity_established=False)


def summarize(root,cfg,records):
    tasks=plan(cfg);cache={t['key']:case(root,t['key']) for t in tasks};checks=[];outcomes=[];spectra={}
    def check(name,value,limit):
        checks.append(dict(name=name,value=float(value),limit=limit,passed=bool(np.isfinite(value) and value<=limit)))
    limits=cfg['limits'];N=cfg['cells']
    for t in tasks:
        key=t['key'];d=cache[key];source=case(cfg['parent_root'],t['parent'])['state'][-1]
        p=prepare(source,cfg,t['arm']);m=model(cfg,p);c=d['capacities'];n=len(c);y=d['state'];f=fields(y,c)
        check(key+':initial',float(not all(np.array_equal(p['state'],a) for a in [d['initial'],y[0],d['internal_state'][0]])),0.)
        check(key+':structure',float(not all(np.array_equal(d[k],p[k]) for k in ['capacities','family','conductances'])),0.)
        check(key+':source',float(not np.array_equal(source,d['source_initial'])),0.)
        check(key+':interval',max(abs(d['internal_times'][0]-cfg['start_time']),abs(d['internal_times'][-1]-cfg['duration'])),0.)
        check(key+':capacity',abs(c.sum()-N),limits['partition'])
        check(key+':ligand-partition',abs(y[0,4*n:5*n].sum()-source[4*N:5*N].sum()),limits['partition'])
        check(key+':budget-partition',np.max(abs(y[0,-2:]-source[-2:])),0.)
        old=source[:4*N].reshape(N,4)
        check(key+':activity-total',np.max(abs(np.sum(f[0,:,:4]*c[:,None],axis=0)-old.sum(0))),limits['partition'])
        for label,z in [('internal',d['internal_state']),('sampled',y)]:
            check(key+':box-'+label,max(0.,float(np.max(-z[:,:m.n_variables]/m.upper_bounds)),float(np.max(z[:,:m.n_variables]/m.upper_bounds-1))),limits['physical_box'])
            Q=z[:,4*n:5*n].sum(1);P,D=z[:,-2],z[:,-1];origin=N*cfg['initial_ligand_concentration']
            residual=abs(Q-origin-P+D)/np.maximum.reduce([np.full(len(z),origin),abs(P),abs(D)])
            check(key+':budget-'+label,residual.max(),limits['budget'])
        if t['variant']!=cfg['primary_variant']:
            other=cache[f"{t['arm']}-{t['sign']}-{cfg['primary_variant']}"]['state'][:,:m.n_variables]
            check(key+':path',np.max(abs(y[:,:m.n_variables]-other)/m.upper_bounds),limits['normalized_path'])
            mask=(y[:,:m.n_variables]>limits['log_floor']*m.upper_bounds)&(other>limits['log_floor']*m.upper_bounds)
            check(key+':positive-log',np.max(abs(np.log(y[:,:m.n_variables][mask])-np.log(other[mask])),initial=0.),limits['positive_log_path'])
        scales=np.r_[m.cell.upper_bounds,m.signal_upper_bound]
        if t['arm']!='undivided':
            check(key+':sister-symmetry',np.max(abs(f[:,::2,:]-f[:,1::2,:])/scales),limits['uniformity'])
        if t['arm']=='lifted':
            parent=cache[f"undivided-{t['sign']}-{t['variant']}"]
            check(key+':lifted-path',np.max(abs(family_fields(f,c,d['family'])-fields(parent['state'],parent['capacities']))/scales),limits['lifted_path'])
            check(key+':lifted-budgets',np.max(abs(y[:,-2:]-parent['state'][:,-2:]))/max(1.,float(np.max(abs(parent['state'][:,-2:])))),limits['lifted_path'])
        if t['sign']=='plus':
            other=cache[f"{t['arm']}-minus-{t['variant']}"]
            check(key+':rotation',np.max(abs(np.roll(f,1 if t['arm']=='undivided' else 2,axis=1)-fields(other['state'],other['capacities']))/scales),limits['rotation'])
        if t['arm'] not in spectra:
            s=spectrum(p,N);spectra[t['arm']]=s
            check(t['arm']+':spectrum-psd',max(0.,-min(s['eigenvalues'])),limits['spectrum'])
            check(t['arm']+':motif-residual',s['motif_residual'],limits['spectrum'])
            check(t['arm']+':motif-eigenvalue',abs(s['inherited_motif_eigenvalue']-cfg['edge_conductance']*(4 if t['arm'] in ('undivided','lifted') else 8)),limits['spectrum'])
        outcomes.append(dict(arm=t['arm'],sign=t['sign'],variant=t['variant'],cells=n,**outcome(d,t,cfg,scales)))
    return dict(complete=True,numerical_checks_passed=all(c['passed'] for c in checks),checks=checks,
        failed_checks=[c for c in checks if not c['passed']],outcomes=outcomes,spectra=spectra,integrations=len(records),
        new_prefix_integrations=0,root_calls=0,fits=0,new_developmental_histories=0,
        experimental_comparison_performed=False,late_outcomes_opened=False,reserved_reporter_outcomes_opened=False)


def run(root):
    cfg=read(PROTOCOL);root=Path(root);require(not root.exists(),'Preserve existing output')
    require(cfg['version']=='graph-cleavage-pilot-v1' and cfg['cells']==16,'Changed design')
    for p,h in {**cfg['parent_receipts'],**cfg['source_files']}.items():require(digest(p)==h,'Changed source '+p)
    parent=Path(cfg['parent_root']);r=read(parent/'result.json');a=read(parent/'independent_audit.json')
    require(r['complete'] and r['numerical_checks_passed'] and a['passed'],'Parent not qualified')
    original=read(parent/'registration.json')['protocol']
    for k in ['parameters','ligand_parameters','edge_conductance','variants']:require(cfg[k]==original[k],'Changed coefficients')
    paths=[PROTOCOL,Path(__file__).resolve(),REPO/'embryo/network_formation.py',REPO/'embryo/spatial_ligand.py',
        REPO/'embryo/tristable.py',REPO/'tests/test_graph_cleavage.py',REPO/'docs/graph_cleavage.md']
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
    print(json.dumps(dict(complete=True,numerical_checks_passed=result['numerical_checks_passed'],failed_checks=result['failed_checks'],output=str(root))),flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--execute',action='store_true')
    args=p.parse_args();require(args.execute,'Read the protocol and pass --execute');run(args.output)
