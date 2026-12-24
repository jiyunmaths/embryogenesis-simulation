"""Run one registered mature-profile partition comparison with scalar finite ligand."""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
import hashlib,json,platform,shutil,time
from pathlib import Path
import numpy as np
import scipy
from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.profile_partition import Equations,extract_initial,family_average,prepare,solve_case
from embryo.noise_formation import activity_bands,ligand_production
from embryo.progenitor_formation import production_bounds
REPO=Path(__file__).resolve().parents[2]

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write_json(path,value):
    path=Path(path);tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');tmp.replace(path)
def key(pi,arm,method):return f'{pi}-{arm}-{method}'
def worker(cfg,root,pi,arm,method):
    root=Path(root);started=time.perf_counter();initial=dict(np.load(root/'initial.npz',allow_pickle=False))
    data,record=solve_case(cfg,initial,pi,arm,method);k=key(pi,arm,method);path=root/'cases'/f'{k}.npz';np.savez_compressed(path,**data)
    record.update(key=k,elapsed_seconds=time.perf_counter()-started,sha256=sha(path));write_json(path.with_suffix('.json'),record);return record

def outcome(cfg,initial,pi,arm,method,data,undivided):
    B=production_bounds(cfg['parameters']);n=len(data['capacities']);family=data['family'];c=data['capacities'];N=cfg['cells'];dtags=activity_bands(initial['donor_GN'][pi,:,0],initial['donor_GN'][pi,:,1],B[:2])
    GN=data['window_GN']/B[:2];ref=undivided['window_GN'][:,family]/B[:2]
    codes=activity_bands(GN[...,0],GN[...,1],[1.,1.]);bandmatch=codes==dtags[family][None]
    distances=np.sqrt(np.mean((GN-ref)**2,-1));retained=bandmatch.all(0)&(distances<=cfg['limits']['profile_GN_distance']).all(0)
    indexes=[round(t/cfg['sample_interval']) for t in cfg['readout_times']]
    raw=data['state'][indexes,:4*n].reshape(len(indexes),n,4)
    rawref=undivided['state'][indexes,:4*N].reshape(len(indexes),N,4)[:,family]
    full_distances=np.sqrt(np.mean(((raw-rawref)/B)**2,-1))
    family_retained=np.array([retained[family==i].sum() for i in range(N)]);family_band=np.array([bandmatch[:,family==i].all(0).sum() for i in range(N)]);sizes=np.bincount(family,minlength=N)
    all_N=np.stack([(codes[:,family==i]==0).all(-1) for i in range(N)],-1);all_G=np.stack([(codes[:,family==i]==1).all(-1) for i in range(N)],-1)
    opposing=(all_N.sum(-1)>=2)&(all_G.sum(-1)>=2);source_opposing=bool((dtags==0).sum()>=2 and(dtags==1).sum()>=2)
    source_rate=np.sum(c*ligand_production(cfg['ligand_parameters'],data['initial_y'][:4*n].reshape(n,4)[:,1]));base_rate=ligand_production(cfg['ligand_parameters'],initial['x'][pi,:,1]).sum()
    return dict(key=key(pi,arm,method),population_id=int(initial['ids'][pi]),arm=arm,method=method,source_codes=dtags.tolist(),codes=codes.tolist(),GNnormalized=GN.tolist(),cell_rms_vs_undivided=distances.tolist(),raw_full_rms_vs_undivided=full_distances.tolist(),weighted_family_GN=family_average(GN,c,family).tolist(),retained_cell=retained.tolist(),family_retained_counts=family_retained.tolist(),family_band_counts=family_band.tolist(),family_retained=(family_retained==sizes).tolist(),family_sizes=sizes.tolist(),all_N=all_N.tolist(),all_G=all_G.tolist(),opposing=opposing.tolist(),source_opposing=source_opposing,retained_opposing=bool(source_opposing and opposing.all()),initial_source_rate=float(source_rate),initial_source_rate_change=float(source_rate-base_rate),initial_source_rate_relative_change=float((source_rate-base_rate)/base_rate))

def method_outcome_disagreements(a,b):
    return sum(np.count_nonzero(np.asarray(a[name])!=np.asarray(b[name])) for name in ['retained_cell','family_retained_counts','family_band_counts','retained_opposing'])

def summarize(cfg,initial,cache,records):
    checks=[];outcomes=[];B=production_bounds(cfg['parameters']);lim=cfg['limits'];N=cfg['cells'];Qscale=N*cfg['initial_ligand']
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    scale0=np.maximum.reduce([initial['initial_total'],abs(initial['production']),abs(initial['degradation'])])
    check('source_ligand_uniform',np.ptp(initial['F'],axis=-1).max(),lim['source_uniform_ligand']);check('source_Q_total',abs(initial['Q']-initial['F'].sum(-1)).max(),lim['initial_equality'])
    check('inherited_source_budget',(abs(initial['Q']-initial['initial_total']-initial['production']+initial['degradation'])/scale0).max(),lim['source_budget'])
    check('all_source_ids',not np.array_equal(initial['ids'],np.arange(cfg['populations'])))
    for pi in range(cfg['populations']):
        for arm in cfg['arms']:
            for method in cfg['methods']:
                k=key(pi,arm,method);d=cache[k];p=prepare(cfg,initial,pi,arm);c=d['capacities'];family=d['family'];n=len(c);eq=Equations(cfg,c);z=d['state'];physical_scales=np.r_[np.tile(B,n),Qscale]
                check(k+'/initial',not(np.array_equal(z[0],p['state']) and np.array_equal(d['initial_y'],p['state']) and np.array_equal(d['internal_state'][0],p['state'])))
                check(k+'/structure',not(np.array_equal(c,p['capacities']) and np.array_equal(family,p['family'])))
                check(k+'/capacity',abs(c.sum()-N),lim['partition'])
                x0=z[0,:4*n].reshape(n,4)
                check(k+'/GNR_amount_partition',abs((c[:,None]*x0[:,:3]).sum(0)-initial['x'][pi,:,:3].sum(0)).max(),lim['partition'])
                per_family=np.stack([(c[family==i,None]*x0[family==i,:3]).sum(0) for i in range(N)])
                check(k+'/GNR_amount_partition_each_mother',abs(per_family-initial['x'][pi,:,:3]).max(),lim['partition'])
                check(k+'/E_activity_copy',abs(x0[:,3]-initial['x'][pi,family,3]).max(),lim['initial_equality'])
                check(k+'/Q_budget_copy',abs(z[0,[4*n,-2,-1]]-[initial['Q'][pi],initial['production'][pi],initial['degradation'][pi]]).max(),lim['initial_equality'])
                check(k+'/zero_new_marker_quadrature',abs(z[0,4*n+1:6*n+1]).max(),lim['initial_equality'])
                check(k+'/signal',abs(d['signal']-z[:,4*n]/N).max(),lim['initial_equality'])
                check(k+'/stored_rhs',max(float(abs(eq.evaluate(y,False)[0]-rhs).max()) for y,rhs in zip(z,d['rhs'])),lim['independent_rhs'])
                for label,path in [('sampled',z),('accepted',d['internal_state'])]:
                    check(k+'/nonnegative_'+label,max(0.,float((-path[:,:4*n+1]/physical_scales).max())),lim['physical_negativity'])
                    check(k+'/finite_'+label,not np.isfinite(path).all())
                    E=path[:,3:4*n:4];check(k+'/E_box_'+label,max(0.,float((E-1).max()),float((-E).max())),lim['erk_box'])
                    Q,P,D=path[:,4*n],path[:,-2],path[:,-1];origin=initial['initial_total'][pi];scale=np.maximum.reduce([np.full(len(path),origin),abs(P),abs(D)])
                    check(k+'/budget_'+label,(abs(Q-origin-P+D)/scale).max(),lim['budget'])
                for ti,t in enumerate(cfg['readout_times']):
                    end=round(t/cfg['sample_interval']);start=round((t-cfg['readout_window'])/cfg['sample_interval']);window=((z[end,4*n+1:6*n+1]-z[start,4*n+1:6*n+1])/cfg['readout_window']).reshape(n,2)
                    check(k+'/window/'+str(ti),abs(window-d['window_GN'][ti]).max(),lim['initial_equality'])
                undiv=cache[key(pi,'undivided',method)];outcomes.append(outcome(cfg,initial,pi,arm,method,d,undiv))
                if arm=='copied':
                    parent_x=undiv['state'][:,:4*N].reshape(len(z),N,4);family_x=family_average(z[:,:4*n].reshape(len(z),n,4),c,family)
                    child_x=z[:,:4*n].reshape(len(z),n,4)
                    check(k+'/copy_path',max(float(abs((child_x-parent_x[:,family])/B).max()),float(abs(z[:,4*n]-undiv['state'][:,4*N]).max()/Qscale)),lim['copy_path'])
                    check(k+'/copy_family_path',abs((family_x-parent_x)/B).max(),lim['copy_path'])
                    check(k+'/copy_windows',abs((d['window_GN']-undiv['window_GN'][:,family])/B[:2]).max(),lim['copy_windows'])
                    check(k+'/copy_family_windows',abs((family_average(d['window_GN'],c,family)-undiv['window_GN'])/B[:2]).max(),lim['copy_windows'])
                    budgetscale=max(initial['initial_total'][pi],float(abs(z[:,-2:]).max()),float(abs(undiv['state'][:,-2:]).max()))
                    check(k+'/copy_budgets',abs(z[:,-2:]-undiv['state'][:,-2:]).max()/budgetscale,lim['copy_budget'])
                    source_change=outcomes[-1]['initial_source_rate_change'];check(k+'/copy_source_rate',abs(source_change),lim['partition'])
    outmap={row['key']:row for row in outcomes}
    for pi in range(cfg['populations']):
        for arm in cfg['arms']:
            a,b=[cache[key(pi,arm,m)] for m in cfg['methods']];n=len(a['capacities']);scales=np.r_[np.tile(B,n),Qscale]
            prefix=f'solvers/{pi}/{arm}'
            check(prefix+'/physical_path',abs((a['state'][:,:4*n+1]-b['state'][:,:4*n+1])/scales).max(),lim['solver_path'])
            check(prefix+'/windows',abs((a['window_GN']-b['window_GN'])/B[:2]).max(),lim['solver_windows'])
            scale=max(initial['initial_total'][pi],float(abs(a['state'][:,-2:]).max()),float(abs(b['state'][:,-2:]).max()))
            check(prefix+'/budget',abs(a['state'][:,-2:]-b['state'][:,-2:]).max()/scale,lim['solver_budget'])
            oa,ob=[outmap[key(pi,arm,m)] for m in cfg['methods']]
            check(prefix+'/cell_codes',np.count_nonzero(np.asarray(oa['codes'])!=np.asarray(ob['codes'])),lim['solver_cell_code_disagreements'])
            disagreements=method_outcome_disagreements(oa,ob)
            check(prefix+'/family_outcomes',disagreements,lim['solver_family_outcome_disagreements'])
    rows=[]
    for arm in cfg['arms']:
        for method in cfg['methods']:
            selected=[o for o in outcomes if o['arm']==arm and o['method']==method]
            rows.append(dict(arm=arm,method=method,retained_opposing_count=sum(o['retained_opposing'] for o in selected),mean_retained_maternal_family_fraction=float(np.mean([np.mean(o['family_retained']) for o in selected])),source_band_family_fractions=dict(all=float(np.mean([np.mean(np.asarray(o['family_band_counts'])==np.asarray(o['family_sizes'])) for o in selected])),some=float(np.mean([np.mean((np.asarray(o['family_band_counts'])>0)&(np.asarray(o['family_band_counts'])<np.asarray(o['family_sizes']))) for o in selected])),none=float(np.mean([np.mean(np.asarray(o['family_band_counts'])==0) for o in selected])))))
    tags=activity_bands(initial['donor_GN'][...,0],initial['donor_GN'][...,1],B[:2]);source_opposing=((tags==0).sum(-1)>=2)&((tags==1).sum(-1)>=2)
    return dict(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),checks=checks,outcomes=outcomes,rows=rows,records=records,source_codes=tags.tolist(),source_opposing_count=int(source_opposing.sum()),source_opposing_ids=initial['ids'][source_opposing].tolist(),population_ids=initial['ids'].tolist(),integrations=len(records),new_developmental_histories=0,replication='24 reused original mature preparations; daughters,16maternal families,3arms and2methods are nested observations. No biological inheritance or autonomous identity established.')

def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text());parent=Path(cfg['parent']['root'])
    for name,pin in cfg['parent']['hashes'].items():
        if sha(parent/name)!=pin:raise ValueError('Changed parent '+name)
    if cfg['execution']['maximum_integrations']!=cfg['populations']*len(cfg['arms'])*len(cfg['methods']):raise ValueError('Changed bounded budget')
    root=Path(output);root.mkdir(parents=True,exist_ok=False);(root/'cases').mkdir();shutil.copyfile(protocol,root/'registration.json')
    names=['embryo/profile_partition.py','benchmarks/stage_response/profile_partition.py','benchmarks/stage_response/profile_partition_audit.py','tests/test_profile_partition.py','tests/test_profile_partition_audit.py','benchmarks/stage_response/source_snapshot.py','embryo/progenitor_formation.py','embryo/noise_formation.py','embryo/tristable.py','embryo/identity_state_map.py']
    write_json(root/'sources.json',snapshot_sources([REPO/p for p in names],REPO,root/'source'))
    write_json(root/'environment.json',dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1))
    with np.load(parent/'arrays.npz',allow_pickle=False) as z:parent_data=dict(z)
    with np.load(parent/'initial.npz',allow_pickle=False) as z:parent_initial=dict(z)
    initial=extract_initial(cfg,parent_data,parent_initial);np.savez_compressed(root/'initial.npz',**initial);del parent_data,parent_initial
    started=time.perf_counter();records=[];jobs=[(pi,arm,method) for pi in range(cfg['populations']) for arm in cfg['arms'] for method in cfg['methods']]
    write_json(root/'progress.json',dict(phase='continuations',complete=False,completed=0,total=len(jobs)))
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        for job in as_completed([pool.submit(worker,cfg,str(root),*args) for args in jobs]):
            records.append(job.result());write_json(root/'progress.json',dict(phase='continuations',complete=False,completed=len(records),total=len(jobs),elapsed_seconds=time.perf_counter()-started))
    cache={key(pi,arm,method):dict(np.load(root/'cases'/f'{key(pi,arm,method)}.npz',allow_pickle=False)) for pi,arm,method in jobs}
    result=summarize(cfg,initial,cache,sorted(records,key=lambda r:r['key']))
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),artifact_hashes={str(p.relative_to(root)):sha(p) for p in root.rglob('*') if p.is_file() and p.suffix in ['.json','.npz'] and p.name!='progress.json'})
    write_json(root/'result.json',result);write_json(root/'progress.json',dict(phase='complete_audit_pending',complete=False,completed=len(jobs),elapsed_seconds=result['elapsed_seconds']));return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/profile_partition_protocol.json');p.add_argument('--output',required=True);a=p.parse_args();r=run(a.protocol,a.output);print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
