"""One registered timestep refinement; frozen donor and existing adaptive references."""
from __future__ import annotations
import argparse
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
from embryo.progenitor_transport_crossover import simulate, readouts

REPO=Path(__file__).resolve().parents[2]
REPLAY=['state','ligand','block_GN','window_GN','production','degradation']

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write_json(path,value):
    path=Path(path);temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');temp.replace(path)

def expected_references(cfg):
    return {f'reference-{pi}-{context}-{method}.json' for pi in cfg['references']['population_ids']
        for context in cfg['contexts'] for method in cfg['references']['methods']}

def load_references(cfg,root):
    """Malformed/missing inputs are explicit failures, not skipped successes."""
    references={};failures=[]
    expected=expected_references(cfg)
    if set(cfg['reference_hashes'])!=expected:failures.append('registered_reference_set')
    for name in sorted(expected):
        path=Path(root)/name
        try:
            if sha(path)!=cfg['reference_hashes'].get(name):raise ValueError('hash')
            row=json.loads(path.read_text())
            key=f"reference-{row['population_id']}-{row['context']}-{row['method']}.json"
            a=np.asarray(row['state'])
            times=np.r_[0.,np.arange(1,round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval']]
            if key!=name or not row['success'] or a.shape!=(len(times),7*cfg['cells']+2) or not np.isfinite(a).all() or not np.array_equal(row['times'],times):raise ValueError('content')
            references[name]=row
        except (OSError,ValueError,TypeError,KeyError) as exc:failures.append(name+':'+str(exc))
    return references,failures

def summarize(cfg,initial,data,old,references,reference_failures):
    result=readouts(cfg,initial,data);checks=[];limits=cfg['limits'];n=cfg['cells']
    B=production_bounds(cfg['parameters']);scales=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    def check(name,value,limit=0.):
        checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('reference_coverage_failures',len(reference_failures))
    check('physical',not data['all_physical'].all())
    check('zero_projection',abs(data['correction']).max(),limits['projection'])
    for key,lim in [('max_budget','relative_ligand_budget'),('max_transport','transport_sum'),('max_shared','shared_spread')]:check(key,data[key].max(),limits[lim])
    for name in REPLAY:check('old_fine_replay/'+name,not np.array_equal(data[name][1],old[name][0]))
    check('source_uniform_ligand',np.ptp(initial['F'],axis=-1).max())
    check('fine_coarse_full_sampled_state',max(abs((data['state'][0]-data['state'][1])/B).max(),abs((data['ligand'][0]-data['ligand'][1])/cfg['initial_ligand']).max()),limits['fine_coarse_state'])
    check('fine_coarse_cell_window',abs((data['window_GN'][0]-data['window_GN'][1])/B[:2]).max(),limits['fine_coarse_window'])
    fractions=np.array([r['steps'][0]['band_fractions'] for r in result['rows']])-np.array([r['steps'][1]['band_fractions'] for r in result['rows']])
    check('fine_coarse_band_fractions',abs(fractions).max(),limits['fine_coarse_band_fraction'])
    for key in ['retained','opposing','codes']:check('fine_coarse_'+key,np.count_nonzero(np.asarray(result[key])[0]!=np.asarray(result[key])[1]))
    check('fine_coarse_effect_decisions',sum(a['resolved']!=b['resolved'] for row in result['rows'] for a,b in zip(row['steps'][0]['context_effect'],row['steps'][1]['context_effect'])))
    max_state=max_window=max_solver=max_budget=0.;by_step=np.zeros(2);windows=np.zeros(2);refcodes={}
    from embryo.noise_formation import activity_bands
    for name,row in references.items():
        pi=row['population_id'];ci=cfg['contexts'].index(row['context']);ref=np.asarray(row['state'])
        initial_augmented=np.r_[initial['x'][pi].ravel(),initial['F'][pi],np.zeros(2*n),initial['production'][pi],initial['degradation'][pi]]
        check('reference_initial/'+name,abs(ref[0]-initial_augmented).max())
        codes=[]
        for ri in range(2):
            actual=np.concatenate([data['state'][ri,:,ci,pi].reshape(len(data['times']),4*n),data['ligand'][ri,:,ci,pi]],-1)
            by_step[ri]=max(by_step[ri],float(abs((actual-ref[1:,:5*n])/scales).max()))
        for ti,t in enumerate(cfg['readout_times']):
            end=round(t/cfg['sample_interval']);begin=round((t-cfg['readout_window'])/cfg['sample_interval'])
            mean=((ref[end,5*n:7*n]-ref[begin,5*n:7*n])/cfg['readout_window']).reshape(n,2)
            codes.append(activity_bands(mean[:,0],mean[:,1],B[:2]))
            for ri in range(2):windows[ri]=max(windows[ri],float(abs((data['window_GN'][ri,ti,ci,pi]-mean)/B[:2]).max()))
        refcodes[name]=np.asarray(codes)
        for ri in range(2):check('reference_cell_bands/'+name+'/'+str(ri),np.count_nonzero(np.asarray(result['codes'])[ri,:,ci,pi]!=codes))
        P,D=ref[:,-2],ref[:,-1];origin=initial['initial_total'][pi]
        max_budget=max(max_budget,float((abs(ref[:,4*n:5*n].sum(-1)-origin-P+D)/np.maximum.reduce([np.full(len(P),origin),abs(P),abs(D)])).max()))
    for pi in cfg['references']['population_ids']:
        for c in cfg['contexts']:
            a=references.get(f'reference-{pi}-{c}-BDF.json');b=references.get(f'reference-{pi}-{c}-Radau.json')
            if a is None or b is None:continue
            a,b=np.asarray(a['state']),np.asarray(b['state'])
            augmented=np.r_[scales,np.tile(B[:2],n)*cfg['duration']]
            max_solver=max(max_solver,float(abs((a[:,:7*n]-b[:,:7*n])/augmented).max()))
    check('full_reference_paths',by_step.max(),limits['reference_state'])
    check('reference_GN_windows',windows.max(),limits['reference_window'])
    check('BDF_Radau_agreement',max_solver,limits['reference_solver_difference'])
    check('reference_budget',max_budget,limits['reference_budget'])
    result.update(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),checks=checks,
        reference_count=len(references),reference_failures=reference_failures,reference_path_error_by_step=by_step.tolist(),reference_window_error_by_step=windows.tolist(),
        populations=cfg['populations'],new_developmental_histories=0,
        replication='24 reused random preparations; cells, contexts, timesteps and solvers are nested controls. No new biology.')
    return result

def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text());prior=Path(cfg['prior_study']['root'])
    for name,pin in cfg['prior_study']['hashes'].items():
        if sha(prior/name)!=pin:raise ValueError('Changed prior artifact '+name)
    references,failures=load_references(cfg,prior)
    if failures:raise ValueError('Invalid pinned references: '+str(failures))
    root=Path(output);root.mkdir(parents=True,exist_ok=False);shutil.copyfile(protocol,root/'registration.json')
    paths=[REPO/name for name in ['benchmarks/stage_response/progenitor_crossover_accuracy.py','benchmarks/stage_response/progenitor_crossover_accuracy_audit.py','benchmarks/stage_response/source_snapshot.py','benchmarks/stage_response/progenitor_transport_crossover_audit.py','embryo/progenitor_transport_crossover.py','embryo/progenitor_formation.py','embryo/noise_formation.py','embryo/identity_state_map.py','embryo/tristable.py','tests/test_progenitor_crossover_accuracy.py']]
    write_json(root/'sources.json',snapshot_sources(paths,REPO,root/'source'))
    write_json(root/'environment.json',dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=1,threads_per_worker=1))
    shutil.copyfile(prior/'initial.npz',root/'initial.npz')
    with np.load(root/'initial.npz',allow_pickle=False) as z:initial=dict(z)
    with np.load(prior/'arrays.npz',allow_pickle=False) as z:old=dict(z)
    started=time.perf_counter()
    def progress(t):write_json(root/'progress.json',dict(phase='refined_continuations',time=t,complete=False,elapsed_seconds=time.perf_counter()-started))
    progress(0.);data=simulate(cfg,initial,progress);np.savez_compressed(root/'arrays.npz',**data)
    result=summarize(cfg,initial,data,old,references,[])
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.json','.npz'] and p.name!='progress.json'})
    write_json(root/'result.json',result);write_json(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']))
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/progenitor_crossover_accuracy_protocol.json');p.add_argument('--output',required=True)
    args=p.parse_args();result=run(args.protocol,args.output)
    print(json.dumps({key:result[key] for key in ['numerical_pass','elapsed_seconds','reference_path_error_by_step']}))
