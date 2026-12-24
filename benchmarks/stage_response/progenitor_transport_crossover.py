"""Execute one preregistered common-donor transport-context crossover."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context
import hashlib
import json
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import scipy

from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.progenitor_formation import production_bounds
from embryo.progenitor_transport_crossover import extract_initial, readouts, reference, simulate

REPO=Path(__file__).resolve().parents[2]


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path,value):
    path=Path(path);tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');tmp.replace(path)


def reference_worker(cfg,root,pi,context,method):
    with np.load(Path(root)/'initial.npz',allow_pickle=False) as z:initial=dict(z)
    row=reference(cfg,initial,pi,context,method)
    write_json(Path(root)/f'reference-{pi}-{context}-{method}.json',row)
    return row


def summarize(cfg,initial,data,refs,parent):
    result=readouts(cfg,initial,data);checks=[];lim=cfg['limits'];n=cfg['cells']
    B=production_bounds(cfg['parameters']);scale=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    def check(name,value,limit):
        checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('physical',not bool(data['all_physical'].all()),0)
    check('zero_projection',abs(data['correction']).max(),lim['projection'])
    for k,l in [('max_budget','relative_ligand_budget'),('max_transport','transport_sum'),('max_shared','shared_spread')]:check(k,data[k].max(),lim[l])
    check('source_uniform_ligand',np.ptp(initial['F'],axis=-1).max(),0.)
    check('fine_coarse_full_sampled_state',max(abs((data['state'][0]-data['state'][1])/B).max(),abs((data['ligand'][0]-data['ligand'][1])/cfg['initial_ligand']).max()),lim['fine_coarse_state'])
    check('fine_coarse_cell_window',abs((data['window_GN'][0]-data['window_GN'][1])/B[:2]).max(),lim['fine_coarse_window'])
    fractions=np.array([r['steps'][0]['band_fractions'] for r in result['rows']])-np.array([r['steps'][1]['band_fractions'] for r in result['rows']])
    check('fine_coarse_band_fractions',abs(fractions).max(),lim['fine_coarse_band_fraction'])
    check('fine_coarse_retained_flags',np.count_nonzero(np.array(result['retained'])[0]!=np.array(result['retained'])[1]),0)
    check('fine_coarse_opposing_flags',np.count_nonzero(np.array(result['opposing'])[0]!=np.array(result['opposing'])[1]),0)
    check('fine_coarse_effect_decisions',sum(a['resolved']!=b['resolved'] for row in result['rows'] for a,b in zip(row['steps'][0]['context_effect'],row['steps'][1]['context_effect'])),0)
    start=round(cfg['source']['time']/cfg['sample_interval']);ix=(0,slice(start,None),0,2,0)
    replay={}
    for name in ['state','ligand','block_GN','production','degradation']:
        replay[name]=float(abs(data[name][0,:,0]-parent[name][ix]).max())
        check('shared_replay/'+name,replay[name],lim['shared_replay'])
    max_ref=max_window=max_solver=max_ref_budget=0.;lookup={}
    for row in refs:
        pi=row['population_id'];ci=cfg['contexts'].index(row['context']);key=(pi,ci,row['method'])
        check('reference_success/'+str(key),not row['success'],0)
        if not row['success']:continue
        ref=np.array(row['state']);lookup[key]=ref
        for ri in range(2):
            actual=np.concatenate([data['state'][ri,:,ci,pi].reshape(len(data['times']),4*n),data['ligand'][ri,:,ci,pi]],-1)
            max_ref=max(max_ref,float(abs((actual-ref[1:,:5*n])/scale).max()))
            for ti,t in enumerate(cfg['readout_times']):
                k=round(t/cfg['sample_interval']);lo=round((t-cfg['readout_window'])/cfg['sample_interval'])
                refmean=((ref[k,5*n:7*n]-ref[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2)
                max_window=max(max_window,float(abs((data['window_GN'][ri,ti,ci,pi]-refmean)/B[:2]).max()))
        totals=ref[:,4*n:5*n].sum(-1);P,D=ref[:,-2],ref[:,-1]
        budget=abs(totals-initial['initial_total'][pi]-P+D)/np.maximum.reduce([np.full(len(P),initial['initial_total'][pi]),abs(P),abs(D)])
        max_ref_budget=max(max_ref_budget,float(budget.max()))
    for pi in cfg['references']['population_ids']:
        for ci in range(3):
            a=lookup[(pi,ci,'BDF')];b=lookup[(pi,ci,'Radau')]
            max_solver=max(max_solver,float(abs((a[:,:5*n]-b[:,:5*n])/scale).max()),float(abs((a[:,5*n:7*n]-b[:,5*n:7*n])/np.tile(B[:2]*cfg['duration'],n)).max()))
    check('full_reference_paths',max_ref,lim['reference_state'])
    check('reference_GN_windows',max_window,lim['reference_window'])
    check('BDF_Radau_agreement',max_solver,lim['reference_solver_difference'])
    check('reference_budget',max_ref_budget,lim['reference_budget'])
    result.update(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),checks=checks,
        reference_count=len(refs),replay=replay,populations=cfg['populations'],new_developmental_histories=0,
        replication='24 reused random preparations paired across transport contexts; cells, timesteps and solvers are nested controls.')
    return result


def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text());parent_root=Path(cfg['parent']['root'])
    for path,pin in cfg['parent']['hashes'].items():
        if sha(parent_root/path)!=pin:raise ValueError('Changed parent '+path)
    root=Path(output);root.mkdir(parents=True,exist_ok=False);shutil.copyfile(protocol,root/'registration.json')
    paths=[REPO/p for p in ['embryo/progenitor_transport_crossover.py','embryo/progenitor_formation.py','embryo/noise_formation.py','embryo/identity_state_map.py','embryo/tristable.py','benchmarks/stage_response/progenitor_transport_crossover.py','benchmarks/stage_response/progenitor_transport_crossover_audit.py','benchmarks/stage_response/source_snapshot.py','tests/test_progenitor_transport_crossover.py']]
    write_json(root/'sources.json',snapshot_sources(paths,REPO,root/'source'))
    write_json(root/'environment.json',dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1))
    started=time.perf_counter()
    with np.load(parent_root/'arrays.npz',allow_pickle=False) as z:parent=dict(z)
    initial=extract_initial(cfg,parent);np.savez_compressed(root/'initial.npz',**initial)
    def progress(t):write_json(root/'progress.json',dict(phase='Euler_continuations',time=t,complete=False,elapsed_seconds=time.perf_counter()-started))
    progress(0.)
    data=simulate(cfg,initial,progress);np.savez_compressed(root/'arrays.npz',**data)
    write_json(root/'progress.json',dict(phase='deterministic_references',references_complete=0,complete=False,elapsed_seconds=time.perf_counter()-started))
    refs=[]
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        jobs=[pool.submit(reference_worker,cfg,str(root),pi,context,method) for pi in cfg['references']['population_ids'] for context in cfg['contexts'] for method in cfg['references']['methods']]
        for job in as_completed(jobs):
            refs.append(job.result())
            write_json(root/'progress.json',dict(phase='deterministic_references',references_complete=len(refs),complete=False,elapsed_seconds=time.perf_counter()-started))
    refs.sort(key=lambda r:(r['population_id'],r['context'],r['method']))
    result=summarize(cfg,initial,data,refs,parent)
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),
        artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.json','.npz'] and p.name!='progress.json'})
    write_json(root/'result.json',result)
    write_json(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/progenitor_transport_crossover_protocol.json');p.add_argument('--output',required=True)
    args=p.parse_args();r=run(args.protocol,args.output)
    print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
