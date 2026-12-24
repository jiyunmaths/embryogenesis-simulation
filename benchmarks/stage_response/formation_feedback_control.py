"""Run one bounded, baseline-matched formation feedback comparison."""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
import hashlib,json,platform,shutil,time
from pathlib import Path
import numpy as np
import scipy
from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.formation_feedback_control import simulate,reference,ARMS
from embryo.noise_formation import activity_bands
from embryo.progenitor_formation import production_bounds
REPO=Path(__file__).resolve().parents[2]

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write_json(path,value):
    path=Path(path);tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');tmp.replace(path)
def worker(cfg,root,bi):
    root=Path(root);initial=dict(np.load(root/'initial.npz',allow_pickle=False));started=time.perf_counter()
    def progress(t):write_json(root/f'batch-{bi}-progress.json',dict(time=t,complete=False,elapsed_seconds=time.perf_counter()-started))
    data=simulate(cfg,initial,cfg['batches'][bi],progress);np.savez_compressed(root/f'batch-{bi}.npz',**data)
    write_json(root/f'batch-{bi}-progress.json',dict(time=cfg['duration'],complete=True,elapsed_seconds=time.perf_counter()-started));return bi

def deterministic_worker(cfg,root):
    root=Path(root);initial=dict(np.load(root/'deterministic_initial.npz',allow_pickle=False));batch=dict(cfg['batches'][0],ids=[0,1])
    np.savez_compressed(root/'deterministic.npz',**simulate(cfg,initial,batch,noise=False));return True

def reference_worker(cfg,root,pi,arm,method):
    return reference(cfg,dict(np.load(Path(root)/'deterministic_initial.npz',allow_pickle=False)),pi,arm,method)

def merge(root,cfg):
    axes={key:3 for key in ['state','ligand','block_GN','production','degradation','window_GN','old_state','old_ligand']}
    axes.update(last_xi=2,last_bridge=1,hits=2,correction=2,upper_hits=2,ids=0)
    handles=[np.load(Path(root)/f'batch-{i}.npz',allow_pickle=False) for i in range(len(cfg['batches']))];result={}
    for key in handles[0].files:
        values=[h[key] for h in handles]
        if key in axes:result[key]=np.concatenate(values,axis=axes[key])
        elif key.startswith('max_'):result[key]=np.max(values,axis=0)
        elif key=='all_physical':result[key]=np.all(values,axis=0)
        else:
            if not all(np.array_equal(values[0],v) for v in values[1:]):raise ValueError('Batch metadata '+key)
            result[key]=values[0]
    for h in handles:h.close()
    return result

def paired(values):
    values=np.asarray(values,float);mean=float(values.mean());se=float(values.std(ddof=1)/np.sqrt(len(values)))
    return dict(mean=mean,standard_error=se,resolved=bool(abs(mean)>=.25 and abs(mean)>2*se))

def classify(cfg,data):
    B=production_bounds(cfg['parameters']);codes=activity_bands(data['window_GN'][...,0],data['window_GN'][...,1],B[:2])
    counts=np.stack([(codes==k).sum(-1) for k in range(4)],-1)
    opposing=(counts[...,0]>=2)&(counts[...,1]>=2);retained=opposing.all(1);nearly=opposing&((counts[...,0]+counts[...,1])>=12)
    rows=[]
    for ai,arm in enumerate(cfg['arms']):
        steps=[]
        for ri in range(2):
            transitions=np.zeros((cfg['populations'],4,4),int)
            for pi in range(cfg['populations']):np.add.at(transitions[pi],(codes[ri,0,ai,pi],codes[ri,-1,ai,pi]),1)
            steps.append(dict(retained_count=int(retained[ri,ai].sum()),retained_fraction=float(retained[ri,ai].mean()),opposing_counts=opposing[ri,:,ai].sum(-1).tolist(),nearly_resolved_counts=nearly[ri,:,ai].sum(-1).tolist(),band_fractions=(counts[ri,:,ai].mean(-2)/cfg['cells']).tolist(),mean_GN=(data['window_GN'][ri,:,ai]/B[:2]).mean((-3,-2)).tolist(),mean_cell_GN_sd=(data['window_GN'][ri,:,ai]/B[:2]).std(-2).mean(-2).tolist(),transitions_100_to_200=transitions.tolist()))
        rows.append(dict(arm=arm,steps=steps))
    contrasts={arm:[paired(retained[ri,0].astype(float)-retained[ri,ai]) for ri in range(2)] for ai,arm in enumerate(cfg['arms']) if ai}
    band_mismatches=[dict(time=cfg['readout_times'][ti],arm=cfg['arms'][ai],population_id=int(data['ids'][pi]),cell=int(cell),fine_code=int(codes[0,ti,ai,pi,cell]),coarse_code=int(codes[1,ti,ai,pi,cell])) for ti,ai,pi,cell in np.argwhere(codes[0]!=codes[1])]
    retained_mismatches=[dict(arm=cfg['arms'][ai],population_id=int(data['ids'][pi]),fine=bool(retained[0,ai,pi]),coarse=bool(retained[1,ai,pi])) for ai,pi in np.argwhere(retained[0]!=retained[1])]
    return dict(rows=rows,contrasts=contrasts,codes=codes.tolist(),opposing=opposing.tolist(),retained=retained.tolist(),mismatches=dict(cell_bands=band_mismatches,retained_preparations=retained_mismatches)),counts

def summarize(cfg,initial,data,det_initial,deterministic,refs,parent):
    result,counts=classify(cfg,data);checks=[];lim=cfg['limits'];B=production_bounds(cfg['parameters']);n=cfg['cells']
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('finite_physical',not data['all_physical'].all());check('initial_mean',abs(initial['x'].mean(-2)-cfg['initial_cell']).max(),lim['initial_mean'])
    code=activity_bands(initial['x'][...,0],initial['x'][...,1],B[:2]);check('no_initial_opposing_band_cells',((code==0)|(code==1)).sum())
    for key,l in [('max_budget','relative_ligand_budget'),('max_shared','shared_spread'),('max_transport','transport_sum')]:check(key,data[key].max(),lim[l])
    fractions=counts.mean(-2)/n;check('timestep_band_fractions',abs(fractions[0]-fractions[1]).max(),lim['fine_coarse_band_fraction'])
    mean=(data['window_GN']/B[:2]).mean((-3,-2));check('timestep_mean_GN',abs(mean[0]-mean[1]).max(),lim['fine_coarse_mean_GN'])
    retained=np.asarray(result['retained']);check('timestep_retained_fraction',abs(retained[0].mean(-1)-retained[1].mean(-1)).max(),lim['retained_fraction_step_difference'])
    check('timestep_contrast_decisions',sum(v[0]['resolved']!=v[1]['resolved'] for v in result['contrasts'].values()),lim['paired_decision_disagreements'])
    hits=data['hits']/data['steps'][:,None,None,None]/n;rate=data['correction']/n/cfg['duration']/B
    check('projection_hit_fraction',hits.max(),lim['projection_hit_fraction']);check('normalized_projection_rate',rate.max(),lim['normalized_projection_rate'])
    replay={}
    for key in ['state','ligand','block_GN','production','degradation']:
        replay[key]=bool(np.array_equal(data[key][1,:,0],parent[key][0,:,0,2,0]));check('parent_bitwise_replay/'+key,not replay[key])
    replay['window_GN']=bool(np.array_equal(data['window_GN'][1,:,0],parent['window_GN'][0,1:,0,2,0]));check('parent_bitwise_replay/window_GN',not replay['window_GN'])
    for key in ['hits','correction','upper_hits']:
        replay[key]=bool(np.array_equal(data[key][1,0],parent[key][0,0,2,0]));check('parent_bitwise_replay/'+key,not replay[key])
    check('deterministic_physical',not deterministic['all_physical'].all())
    check('deterministic_projection',abs(deterministic['correction']).max())
    check('deterministic_budget',deterministic['max_budget'].max(),lim['relative_ligand_budget'])
    expected={(pi,arm,method) for pi in cfg['references']['population_ids'] for arm in cfg['arms'] for method in cfg['references']['methods']}
    lookup={};path_errors=np.zeros(2);window_errors=np.zeros(2);solver=budget=0.;scale=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
    for row in refs:
        key=(row['population_id'],row['arm'],row['method']);check('reference_success/'+str(key),not row['success'])
        if not row['success']:continue
        a=np.asarray(row['state']);times=np.r_[0.,deterministic['times']]
        if a.shape!=(len(times),7*n+2) or not np.isfinite(a).all() or not np.array_equal(row['times'],times):check('reference_content/'+str(key),1.);continue
        if key in lookup:check('reference_duplicate/'+str(key),1.)
        lookup[key]=a;pi,arm,method=key;ai=cfg['arms'].index(arm)
        check('reference_initial/'+str(key),abs(a[0]-np.r_[det_initial['x'][pi].ravel(),det_initial['F'][pi],np.zeros(2*n+2)]).max())
        for ri in range(2):
            actual=np.concatenate([deterministic['state'][ri,:,ai,pi].reshape(len(times)-1,4*n),deterministic['ligand'][ri,:,ai,pi]],-1)
            path_errors[ri]=max(path_errors[ri],float(abs((actual-a[1:,:5*n])/scale).max()))
        for ti,t in enumerate(cfg['readout_times']):
            end=round(t/cfg['sample_interval']);start=round((t-cfg['readout_window'])/cfg['sample_interval']);w=((a[end,5*n:7*n]-a[start,5*n:7*n])/cfg['readout_window']).reshape(n,2)
            for ri in range(2):window_errors[ri]=max(window_errors[ri],float(abs((deterministic['window_GN'][ri,ti,ai,pi]-w)/B[:2]).max()))
        P,D=a[:,-2],a[:,-1];origin=det_initial['initial_total'][pi];budget=max(budget,float((abs(a[:,4*n:5*n].sum(-1)-origin-P+D)/np.maximum.reduce([np.full(len(P),origin),abs(P),abs(D)])).max()))
    check('reference_coverage',set(lookup)!=expected)
    for pi,arm,method in expected:
        if method!='BDF':continue
        a,b=lookup.get((pi,arm,'BDF')),lookup.get((pi,arm,'Radau'))
        if a is not None and b is not None:solver=max(solver,float(abs((a[:,:7*n]-b[:,:7*n])/np.r_[scale,np.tile(B[:2],n)*cfg['duration']]).max()))
    check('deterministic_reference_paths',path_errors.max(),lim['reference_endpoint']);check('deterministic_reference_windows',window_errors.max(),lim['reference_endpoint']);check('reference_solver_difference',solver,lim['reference_solver_difference']);check('reference_budget',budget,lim['relative_ligand_budget'])
    result.update(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),checks=checks,parent_replay=replay,reference_count=len(refs),reference_path_error_by_step=path_errors.tolist(),reference_window_error_by_step=window_errors.tolist(),reference_solver_difference=solver,
        projection=dict(max_hit_fraction=float(hits.max()),max_normalized_rate=float(rate.max()),hits=data['hits'].sum((1,2)).tolist(),upper_bound_exceedances=data['upper_hits'].sum((1,2)).tolist()),population_ids=initial['ids'].tolist(),new_developmental_histories=0,replication='24 reused random preparations paired across3 interventions; cells, arms, timesteps and deterministic references are nested controls.')
    return result

def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text());parent=Path(cfg['parent']['root'])
    for name,pin in cfg['parent']['hashes'].items():
        if sha(parent/name)!=pin:raise ValueError('Changed parent '+name)
    root=Path(output);root.mkdir(parents=True,exist_ok=False);shutil.copyfile(protocol,root/'registration.json')
    names=['embryo/formation_feedback_control.py','benchmarks/stage_response/formation_feedback_control.py','benchmarks/stage_response/formation_feedback_control_audit.py','tests/test_formation_feedback_control.py','tests/test_formation_feedback_control_audit.py','benchmarks/stage_response/source_snapshot.py','embryo/progenitor_formation.py','embryo/noise_formation.py','embryo/identity_state_map.py','embryo/tristable.py']
    write_json(root/'sources.json',snapshot_sources([REPO/p for p in names],REPO,root/'source'))
    write_json(root/'environment.json',dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1))
    with np.load(parent/'initial.npz',allow_pickle=False) as p:
        initial=dict(x=p['x'][0].copy(),F=p['F'][0].copy(),ids=p['ids'].copy());ai=cfg['references']['initial_amplitude_index'];ids=cfg['references']['population_ids']
        det_initial=dict(x=p['x'][ai,ids].copy(),F=p['F'][ai,ids].copy(),ids=p['ids'][ids].copy())
    initial['initial_total']=initial['F'].sum(-1);det_initial['initial_total']=det_initial['F'].sum(-1)
    np.savez_compressed(root/'initial.npz',**initial);np.savez_compressed(root/'deterministic_initial.npz',**det_initial)
    started=time.perf_counter();write_json(root/'progress.json',dict(phase='stochastic_batches',complete=False))
    refs=[]
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        for task in as_completed([pool.submit(worker,cfg,str(root),i) for i in range(len(cfg['batches']))]):task.result()
        write_json(root/'progress.json',dict(phase='deterministic_validation',complete=False,elapsed_seconds=time.perf_counter()-started))
        deterministic_job=pool.submit(deterministic_worker,cfg,str(root))
        for task in as_completed([pool.submit(reference_worker,cfg,str(root),pi,arm,method) for pi in cfg['references']['population_ids'] for arm in cfg['arms'] for method in cfg['references']['methods']]):refs.append(task.result())
        deterministic_job.result()
    refs.sort(key=lambda r:(r['population_id'],r['arm'],r['method']));write_json(root/'references.json',refs)
    data=merge(root,cfg);np.savez_compressed(root/'arrays.npz',**data)
    with np.load(root/'deterministic.npz',allow_pickle=False) as z:deterministic=dict(z)
    with np.load(parent/'arrays.npz',allow_pickle=False) as z:parent_data=dict(z)
    result=summarize(cfg,initial,data,det_initial,deterministic,refs,parent_data)
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.npz','.json'] and 'progress' not in p.name})
    write_json(root/'result.json',result);write_json(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']))
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/formation_feedback_control_protocol.json');p.add_argument('--output',required=True);a=p.parse_args();r=run(a.protocol,a.output)
    print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
