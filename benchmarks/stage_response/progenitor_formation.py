"""Execute the registered factorial progenitor-formation assay."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from multiprocessing import get_context
from pathlib import Path
import shutil
import time

import numpy as np

from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.noise_formation import activity_bands
from embryo.progenitor_formation import initial_profiles, production_bounds, references, simulate

REPO = Path(__file__).resolve().parents[2]


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def write_json(p, value):
    p = Path(p); tmp = p.with_suffix(p.suffix+'.tmp')
    tmp.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n'); tmp.replace(p)


def worker(cfg, root, index):
    root = Path(root); started = time.perf_counter()
    initial = dict(np.load(root/'initial.npz'))
    def progress(t):
        write_json(root/f'batch-{index}-progress.json', dict(time=t, complete=False, elapsed_seconds=time.perf_counter()-started))
    data = simulate(cfg, initial, cfg['batches'][index], progress)
    np.savez_compressed(root/f'batch-{index}.npz', **data)
    write_json(root/f'batch-{index}-progress.json', dict(time=cfg['duration'], complete=True, elapsed_seconds=time.perf_counter()-started))
    return index


def reference_worker(cfg, root, pi):
    cfg = dict(cfg, references=dict(cfg['references'], population_ids=[pi]))
    rows = references(cfg, dict(np.load(Path(root)/'initial.npz')))
    write_json(Path(root)/f'reference-{pi}.json', rows)
    return pi


def merge(cfg, root):
    handles = [np.load(Path(root)/f'batch-{i}.npz') for i in range(len(cfg['batches']))]
    axes = {k:5 for k in ['state','ligand','block_GN','production','degradation','window_GN','old_state','old_ligand']}
    axes.update(last_xi=2, hits=4, correction=4, upper_hits=4, ids=0)
    result = {}
    for key in handles[0].files:
        values = [h[key] for h in handles]
        if key in axes:
            result[key] = np.concatenate(values, axis=axes[key])
        elif key.startswith('max_'):
            result[key] = np.max(values, axis=0)
        elif key == 'all_physical':
            result[key] = np.all(values, axis=0)
        else:
            if not all(np.array_equal(values[0], v) for v in values[1:]):
                raise ValueError('Mismatched batch metadata '+key)
            result[key] = values[0]
    for h in handles:h.close()
    return result


def wilson(k, n):
    z=1.959963984540054; p=k/n; d=1+z*z/n
    c=(p+z*z/(2*n))/d; e=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d
    return [float(c-e), float(c+e)]


def paired(values):
    values=np.asarray(values,float);mean=float(values.mean());se=float(values.std(ddof=1)/np.sqrt(len(values)))
    return dict(mean=mean, standard_error=se, resolved=bool(abs(mean)>=.25 and abs(mean)>2*se))


def classify(cfg, data):
    B=production_bounds(cfg['parameters'])
    codes=activity_bands(data['window_GN'][...,0],data['window_GN'][...,1],B[:2])
    counts=np.stack([(codes==i).sum(-1) for i in range(4)],-1)
    opposing=(counts[...,0]>=2)&(counts[...,1]>=2)
    nearly=opposing&((counts[...,0]+counts[...,1])>=12)
    retained=opposing[:,1:].all(1)  # fixed 100,150,200 observations
    rows=[];contrasts={}
    for ai,a in enumerate(cfg['initial_amplitudes']):
        for li,w in enumerate(cfg['omega_levels']):
            for ci,c in enumerate(cfg['contexts']):
                by_step=[]
                for ri in range(2):
                    mask=retained[ri,ai,li,ci];k=int(mask.sum())
                    transitions=np.zeros((cfg['populations'],4,4),int)
                    for pi in range(cfg['populations']):
                        np.add.at(transitions[pi],(codes[ri,1,ai,li,ci,pi],codes[ri,3,ai,li,ci,pi]),1)
                    by_step.append(dict(retained_count=k,retained_fraction=k/cfg['populations'],retained_wilson95=wilson(k,cfg['populations']),
                        resolved_condition=k>=6,opposing_counts=opposing[ri,:,ai,li,ci].sum(-1).tolist(),
                        nearly_resolved_counts=nearly[ri,:,ai,li,ci].sum(-1).tolist(),
                        band_fractions=(counts[ri,:,ai,li,ci].mean(-2)/cfg['cells']).tolist(),
                        transitions_100_to_200=transitions.tolist(),
                        mean_cell_GN_sd=(data['window_GN'][ri,:,ai,li,ci]/B[:2]).std(-2).mean(-2).tolist()))
                rows.append(dict(amplitude=a,omega=w,context=c,steps=by_step))
                key=f'a{ai}/noise{li}/{c}'
                contrasts[key+'/initial_vs_homogeneous']=[paired(retained[r,ai,li,ci].astype(float)-retained[r,0,li,ci]) for r in range(2)]
                contrasts[key+'/noise_vs_off']=[paired(retained[r,ai,li,ci].astype(float)-retained[r,ai,0,ci]) for r in range(2)]
                if ci:
                    contrasts[key+'/shared_minus_local']=[paired(retained[r,ai,li,0].astype(float)-retained[r,ai,li,ci]) for r in range(2)]
    return dict(rows=rows,contrasts=contrasts),counts,codes


def summarize(cfg, initial, data, refs):
    result,counts,codes=classify(cfg,data)
    checks=[];B=production_bounds(cfg['parameters']);lim=cfg['limits']
    def check(name,value,limit):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(value<=limit)))
    check('finite_physical',not bool(data['all_physical'].all()),0)
    check('initial_mean',abs(initial['x'].mean(-2)-cfg['initial_cell']).max(),lim['initial_mean'])
    initial_codes=activity_bands(initial['x'][...,0],initial['x'][...,1],B[:2])
    check('no_initial_opposing_band_cells',((initial_codes==0)|(initial_codes==1)).sum(),0)
    for key,limit in [('max_uniform',lim['uniform_drift']),('max_shared',lim['shared_spread']),('max_budget',lim['relative_ligand_budget']),('max_transport',lim['transport_sum'])]:
        check(key,data[key].max(),limit)
    fractions=counts.mean(-2)/cfg['cells']
    check('timestep_band_fractions',abs(fractions[0]-fractions[1]).max(),lim['fine_coarse_band_fraction'])
    mean=(data['window_GN']/B[:2]).mean((-3,-2))
    check('timestep_mean_GN',abs(mean[0]-mean[1]).max(),lim['fine_coarse_mean_GN'])
    check('timestep_condition_decisions',sum(r['steps'][0]['resolved_condition']!=r['steps'][1]['resolved_condition'] for r in result['rows']),0)
    check('timestep_contrast_decisions',sum(v[0]['resolved']!=v[1]['resolved'] for v in result['contrasts'].values()),0)
    hits=data['hits']/data['steps'][:,None,None,None,None,None]/cfg['cells']
    rate=data['correction']/cfg['cells']/cfg['duration']/B
    check('projection_hit_fraction',hits.max(),lim['projection_hit_fraction'])
    check('normalized_projection_rate',rate.max(),lim['normalized_projection_rate'])
    reference_max=0.;solver_max=0.;lookup={}
    n=cfg['cells'];scale=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    for row in refs:
        check('reference_success/'+str((row['population_id'],row['amplitude_index'],row['context_index'],row['method'])),not row['success'],0)
        lookup[(row['population_id'],row['amplitude_index'],row['context_index'],row['method'])]=np.array(row['state'])
        pi,ai,ci=row['population_id'],row['amplitude_index'],row['context_index']
        samples=np.array([round(t/cfg['sample_interval'])-1 for t in cfg['readout_times']])
        for ri in range(2):
            observed=np.concatenate([data['state'][ri,samples,ai,0,ci,pi].reshape(len(samples),4*n),data['ligand'][ri,samples,ai,0,ci,pi]],axis=-1)
            reference_max=max(reference_max,float(abs((observed-row['state'])/scale).max()))
    for pi in cfg['references']['population_ids']:
        for ai in range(len(cfg['initial_amplitudes'])):
            for ci in range(len(cfg['contexts'])):
                solver_max=max(solver_max,float(abs((lookup[(pi,ai,ci,'BDF')]-lookup[(pi,ai,ci,'Radau')])/scale).max()))
    check('deterministic_reference',reference_max,lim['reference_endpoint'])
    check('reference_solver_difference',solver_max,lim['reference_solver_difference'])
    result.update(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),checks=checks,
        projection=dict(max_hit_fraction=float(hits.max()),max_normalized_rate=float(rate.max()),hits=data['hits'].sum((1,2,3,4)).tolist(),
                        upper_bound_exceedances=data['upper_hits'].sum((1,2,3,4)).tolist()),
        reference_max_difference=reference_max,reference_solver_difference=solver_max,
        population_ids=initial['ids'].tolist(),new_developmental_histories=0,
        replication='24 random initial/noise preparations paired across conditions; cells, contexts and timestep copies are not independent histories.')
    return result


def run(protocol, output):
    cfg=json.loads(Path(protocol).read_text());parent=Path(cfg['parent']['root'])
    for name,expected in cfg['parent']['hashes'].items():
        if sha(parent/name)!=expected:raise ValueError('Changed parent '+name)
    root=Path(output);root.mkdir(parents=True,exist_ok=False)
    shutil.copyfile(protocol,root/'registration.json')
    paths=[Path(__file__),Path(__file__).with_name('progenitor_formation_audit.py'),Path(__file__).with_name('source_snapshot.py'),REPO/'tests/test_progenitor_formation.py']
    paths += [REPO/'embryo'/f for f in ['progenitor_formation.py','identity_state_map.py','noise_formation.py','tristable.py']]
    write_json(root/'sources.json',snapshot_sources(paths,REPO,root/'source'))
    initial=initial_profiles(cfg);np.savez_compressed(root/'initial.npz',**initial)
    started=time.perf_counter()
    write_json(root/'progress.json',dict(phase='integrating',complete=False,workers=cfg['workers']))
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        jobs=[pool.submit(worker,cfg,str(root),i) for i in range(len(cfg['batches']))]
        for job in as_completed(jobs):job.result()
        write_json(root/'progress.json',dict(phase='deterministic_references',complete=False,elapsed_seconds=time.perf_counter()-started))
        jobs=[pool.submit(reference_worker,cfg,str(root),pi) for pi in cfg['references']['population_ids']]
        for job in as_completed(jobs):job.result()
    data=merge(cfg,root);np.savez_compressed(root/'arrays.npz',**data)
    refs=sum([json.loads((root/f'reference-{pi}.json').read_text()) for pi in cfg['references']['population_ids']],[])
    result=summarize(cfg,initial,data,refs)
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),
        artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.npz','.json'] and 'progress' not in p.name})
    write_json(root/'result.json',result)
    write_json(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/progenitor_formation_protocol.json');p.add_argument('--output',required=True)
    args=p.parse_args();r=run(args.protocol,args.output)
    print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
