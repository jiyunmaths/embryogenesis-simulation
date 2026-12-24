"""One registered capacity-aware division during stochastic profile formation."""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
import hashlib,json,platform,shutil,time
from pathlib import Path
import numpy as np
import scipy
from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.growing_profile_formation import simulate,ARMS,ARRAY_STATS,SCALAR_STATS,CLASS_STATS,CLASS_META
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

def merge(root,cfg):
    histories={stage+'_'+field for stage in ['prefix',*ARMS] for field in ['state','ligand','block_GN','integral_GN','production','degradation']}
    marks={arm+'_'+field for arm in ARMS for field in ['window_GN','old_state','old_ligand','last_xi']}
    events={f'event_{label}_{field}' for label in ['before','after'] for field in ['state','F','integral_GN','P','D']}|{'event_old_state','event_old_ligand','event_last_xi','pre_window_GN'}
    totals={stage+'_'+field for stage in ['prefix',*ARMS] for field in ARRAY_STATS+CLASS_STATS}
    handles=[np.load(Path(root)/f'batch-{i}.npz',allow_pickle=False) for i in range(len(cfg['batches']))];result={}
    for key in handles[0].files:
        values=[h[key] for h in handles]
        axis=2 if key in histories|marks else 1 if key in events|totals|{'coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge'} else 0 if key in ['ids','event_coarse_xi','event_temporal_bridge'] else None
        if axis is not None:result[key]=np.concatenate(values,axis=axis)
        elif any(key==stage+'_'+field for stage in ['prefix',*ARMS] for field in ['max_budget','max_shared','max_transport']):result[key]=np.max(values,axis=0)
        elif key.endswith('_all_physical'):result[key]=np.all(values,axis=0)
        else:
            if not all(np.array_equal(values[0],v) for v in values[1:]):raise ValueError('Batch metadata '+key)
            result[key]=values[0]
    for h in handles:h.close()
    return result

def paired(values):
    values=np.asarray(values,float);mean=float(values.mean());se=float(values.std(ddof=1)/np.sqrt(len(values)))
    return dict(mean=mean,standard_error=se,resolved=bool(abs(mean)>=.25 and abs(mean)>2*se))

def classify(cfg,data):
    B=production_bounds(cfg['parameters']);Vtotal=float(cfg['cells']);cores={};rows=[];mismatches=[];retained_mismatches=[];opposing_mismatches=[]
    pre=activity_bands(data['pre_window_GN'][...,0],data['pre_window_GN'][...,1],B[:2]);instant=activity_bands(data['event_before_state'][...,0],data['event_before_state'][...,1],B[:2])
    preflag=((pre==0).sum(-1)>=2)&((pre==1).sum(-1)>=2);instantflag=((instant==0).sum(-1)>=2)&((instant==1).sum(-1)>=2)
    for arm in ARMS:
        V=data['capacities_'+arm];w=data[arm+'_window_GN']/B[:2];codes=activity_bands(w[...,0],w[...,1],[1.,1.]);counts=np.stack([(codes==k).sum(-1) for k in range(4)],-1)
        amounts=np.stack([((codes==k)*V).sum(-1) for k in range(4)],-1);capacity=(amounts[...,0]>=2)&(amounts[...,1]>=2);raw=(counts[...,0]>=2)&(counts[...,1]>=2)
        shape=codes.shape[:-1]+(cfg['cells'],-1);families=codes.reshape(shape);allN=(families==0).all(-1);allG=(families==1).all(-1);familyflag=(allN.sum(-1)>=2)&(allG.sum(-1)>=2)
        weighted=(w*V[None,None,None,:,None]).sum(-2)/Vtotal;mean=w.mean(-2);wsd=np.sqrt((((w-weighted[...,None,:])**2)*V[None,None,None,:,None]).sum(-2)/Vtotal)
        retained=capacity.all(1);observed=np.concatenate([preflag[:,None],capacity],1);times=np.r_[cfg['division_time'],cfg['readout_times']];first=np.where(observed.any(1),times[np.argmax(observed,axis=1)],-1.)
        core=dict(codes=codes,counts=counts,capacity_amounts=amounts,capacity_fractions=amounts/Vtotal,unweighted_fractions=counts/len(V),weighted_mean_GN=weighted,unweighted_mean_GN=mean,weighted_cell_GN_sd=wsd,unweighted_cell_GN_sd=w.std(-2),capacity_opposing=capacity,raw_opposing=raw,family_opposing=familyflag,all_N=allN,all_G=allG,retained_capacity=retained,preexisting=preflag,instant_preexisting=instantflag,maintenance=preflag&retained,new_formation=(~preflag)&retained,first_observed_opposing=first)
        cores[arm]={k:v.tolist() for k,v in core.items()}
        steps=[]
        for ri in range(2):
            steps.append(dict(retained_count=int(retained[ri].sum()),retained_fraction=float(retained[ri].mean()),capacity_opposing_counts=capacity[ri].sum(-1).tolist(),raw_opposing_counts=raw[ri].sum(-1).tolist(),family_opposing_counts=familyflag[ri].sum(-1).tolist(),capacity_band_fractions=(amounts[ri]/Vtotal).mean(-2).tolist(),cell_band_fractions=(counts[ri]/len(V)).mean(-2).tolist(),weighted_mean_GN=weighted[ri].mean(-2).tolist(),unweighted_mean_GN=mean[ri].mean(-2).tolist(),preexisting_count=int(preflag[ri].sum()),instant_preexisting_count=int(instantflag[ri].sum()),maintenance_count=int((preflag[ri]&retained[ri]).sum()),maintenance_eligible=int(preflag[ri].sum()),new_formation_count=int(((~preflag[ri])&retained[ri]).sum()),new_formation_eligible=int((~preflag[ri]).sum()),first_observed_opposing_counts=[int((first[ri]==t).sum()) for t in times],never_observed_count=int((first[ri]<0).sum())))
        rows.append(dict(arm=arm,steps=steps))
        for ti,pi,cell in np.argwhere(codes[0]!=codes[1]):mismatches.append(dict(arm=arm,time=cfg['readout_times'][ti],population_id=int(data['ids'][pi]),cell=int(cell),fine_code=int(codes[0,ti,pi,cell]),coarse_code=int(codes[1,ti,pi,cell])))
        for pi in np.flatnonzero(retained[0]!=retained[1]):retained_mismatches.append(dict(arm=arm,population_id=int(data['ids'][pi]),fine=bool(retained[0,pi]),coarse=bool(retained[1,pi])))
        for ti,pi in np.argwhere(capacity[0]!=capacity[1]):opposing_mismatches.append(dict(arm=arm,time=cfg['readout_times'][ti],population_id=int(data['ids'][pi]),fine=bool(capacity[0,ti,pi]),coarse=bool(capacity[1,ti,pi])))
    contrasts={'divided_minus_undivided':[paired(np.asarray(cores['divided']['retained_capacity'])[ri].astype(float)-np.asarray(cores['undivided']['retained_capacity'])[ri]) for ri in range(2)]}
    pre_mismatch=[dict(population_id=int(data['ids'][pi]),cell=int(cell),fine_code=int(pre[0,pi,cell]),coarse_code=int(pre[1,pi,cell])) for pi,cell in np.argwhere(pre[0]!=pre[1])]
    return dict(rows=rows,readouts=cores,contrasts=contrasts,mismatches=dict(cell_bands=mismatches,retained_preparations=retained_mismatches,capacity_opposing=opposing_mismatches,prewindow_bands=pre_mismatch),prewindow_codes=pre.tolist(),instant_event_codes=instant.tolist())

def selected_references(cfg):
    spec=cfg['references'];path=Path(spec['source_root'])/spec['source_file']
    if sha(path)!=spec['source_sha256']:raise ValueError('Changed reference source')
    return [r for r in json.loads(path.read_text()) if r['arm']==spec['select_arm'] and r['population_id'] in spec['population_ids'] and r['method'] in spec['methods']]

def summarize(cfg,initial,data,det_initial,deterministic,refs,parent):
    result=classify(cfg,data);checks=[];lim=cfg['limits'];B=production_bounds(cfg['parameters']);N=cfg['cells'];duration=cfg['duration'];event=cfg['division_time']
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('initial_exact_root',abs(initial['x']-cfg['initial_cell']).max(),lim['initial_mean']);check('initial_ligand_root',abs(initial['F']-cfg['initial_ligand']).max(),lim['initial_mean'])
    check('no_initial_opposing_band_cells',np.isin(activity_bands(initial['x'][...,0],initial['x'][...,1],B[:2]),[0,1]).sum())
    check('capacity_total_undivided',abs(data['capacities_undivided'].sum()-N),lim['event_conservation']);check('capacity_total_divided',abs(data['capacities_divided'].sum()-N),lim['event_conservation'])
    replay={}
    for field in ['state','ligand','block_GN','production','degradation']:
        actual=np.concatenate([data['prefix_'+field],data['undivided_'+field]],axis=1);expected=parent[field][:,:,0]
        replay[field]=bool(np.array_equal(actual,expected));check('baseline_bitwise/'+field,not replay[field])
    for field in ['window_GN','old_state','old_ligand']:replay[field]=bool(np.array_equal(data['undivided_'+field],parent[field][:,:,0]));check('baseline_bitwise/'+field,not replay[field])
    replay['last_xi']=bool(np.array_equal(data['undivided_last_xi'],parent['last_xi']));check('baseline_bitwise/last_xi',not replay['last_xi'])
    replay['coarse_xi']=bool(np.array_equal(data['coarse_xi'],parent['last_xi'][1]));check('baseline_bitwise/coarse_xi',not replay['coarse_xi'])
    replay['temporal_bridge']=bool(np.array_equal(data['temporal_bridge'],parent['last_bridge']));check('baseline_bitwise/temporal_bridge',not replay['temporal_bridge'])
    for field in ['hits','correction','upper_hits']:replay[field]=bool(np.array_equal(data['undivided_'+field],parent[field][:,0]));check('baseline_bitwise/'+field,not replay[field])
    for field in ['state','F','integral_GN']:
        before=data['event_before_'+field];after=data['event_after_'+field];check('event_copy/'+field,not np.array_equal(after,np.repeat(before,2,axis=2)))
        weighted=(after.reshape(after.shape[:2]+(N,2)+after.shape[3:])*np.asarray(cfg['daughter_fractions']).reshape((1,1,1,2)+(1,)*(after.ndim-3))).sum(3)
        check('event_per_mother_conservation/'+field,abs(weighted-before).max(),lim['event_conservation'])
    for field in ['P','D']:check('event_copy/'+field,not np.array_equal(data['event_after_'+field],data['event_before_'+field]))
    projection={}
    for arm in ARMS:
        V=data['capacities_'+arm];expected_time=N*duration if arm=='undivided' else N*event+2*N*(duration-event);expected_noise=N*cfg['noise_stop'] if arm=='undivided' else N*event+2*N*(cfg['noise_stop']-event)
        check(arm+'/cell_time',abs(data[arm+'_cell_time']-expected_time).max(),lim['event_conservation']);check(arm+'/noise_cell_time',abs(data[arm+'_noise_cell_time']-expected_noise).max(),lim['event_conservation'])
        check(arm+'/cell_steps',abs(data[arm+'_cell_steps']-expected_time/data['dt']).max());check(arm+'/capacity_steps',abs(data[arm+'_capacity_steps']-N*duration/data['dt']).max(),lim['event_conservation'])
        check(arm+'/physical',not data[arm+'_all_physical'].all())
        for field,key in [('max_budget','relative_ligand_budget'),('max_shared','shared_spread'),('max_transport','transport_sum')]:check(arm+'/'+field,data[arm+'_'+field].max(),lim[key])
        hit=data[arm+'_hits']/data[arm+'_cell_steps'][:,None,None];rate=data[arm+'_correction']/data[arm+'_cell_time'][:,None,None]/B
        check(arm+'/projection_hit_fraction',hit.max(),lim['projection_hit_fraction']);check(arm+'/normalized_projection_rate',rate.max(),lim['normalized_projection_rate'])
        projection[arm]=dict(max_hit_fraction=float(hit.max()),max_normalized_rate=float(rate.max()),actual_cell_time=data[arm+'_cell_time'].tolist(),actual_cell_steps=data[arm+'_cell_steps'].tolist(),hits=data[arm+'_hits'].sum(1).tolist(),weighted_hits=data[arm+'_weighted_hits'].sum(1).tolist(),noise_hits=data[arm+'_noise_hits'].sum(1).tolist(),upper_bound_exceedances=data[arm+'_upper_hits'].sum(1).tolist(),class_capacities=data[arm+'_class_capacities'][0].tolist(),postclass_hits=data[arm+'_class_hits'].sum(1).tolist(),postclass_correction=data[arm+'_class_correction'].sum(1).tolist(),postclass_noise_hits=data[arm+'_class_noise_hits'].sum(1).tolist(),postclass_noise_correction=data[arm+'_class_noise_correction'].sum(1).tolist(),postclass_cell_steps=data[arm+'_class_cell_steps'].tolist(),postclass_cell_time=data[arm+'_class_cell_time'].tolist(),postclass_noise_cell_steps=data[arm+'_class_noise_cell_steps'].tolist(),postclass_noise_cell_time=data[arm+'_class_noise_cell_time'].tolist())
        core=result['readouts'][arm]
        for key in ['capacity_fractions','unweighted_fractions','weighted_mean_GN','unweighted_mean_GN']:
            value=np.asarray(core[key]).mean(2);check(arm+'/timestep_'+key,abs(value[0]-value[1]).max(),lim['fine_coarse_mean_GN'] if 'mean_GN' in key else lim['fine_coarse_band_fraction'])
        retained=np.asarray(core['retained_capacity']);check(arm+'/timestep_retained_fraction',abs(retained[0].mean()-retained[1].mean()),lim['retained_fraction_step_difference'])
        full_block=np.concatenate([data['prefix_block_GN'],data[arm+'_block_GN']],axis=1) if arm=='undivided' else np.concatenate([np.repeat(data['prefix_block_GN'],2,axis=3),data[arm+'_block_GN']],axis=1)
        full_integral=np.concatenate([data['prefix_integral_GN'],data[arm+'_integral_GN']],axis=1) if arm=='undivided' else np.concatenate([np.repeat(data['prefix_integral_GN'],2,axis=3),data[arm+'_integral_GN']],axis=1)
        check(arm+'/integral_reconstruction',abs((full_integral-np.cumsum(full_block*cfg['sample_interval'],axis=1))/B[:2]/duration).max(),lim['integral_window_reconstruction'])
        for ti,t in enumerate(cfg['readout_times']):
            start=round((t-cfg['readout_window'])/cfg['sample_interval']);end=round(t/cfg['sample_interval']);direct=full_block[:,start:end].mean(1)
            check(arm+'/window_reconstruction/'+str(t),abs((direct-data[arm+'_window_GN'][:,ti])/B[:2]).max(),lim['window_reconstruction'])
            integral=(full_integral[:,end-1]-full_integral[:,start-1])/cfg['readout_window']
            check(arm+'/integral_window/'+str(t),abs((integral-data[arm+'_window_GN'][:,ti])/B[:2]).max(),lim['integral_window_reconstruction'])
        for field in ['hits','correction','noise_hits','noise_correction']:
            full=data[arm+'_'+field];prefix=data['prefix_'+field];classes=data[arm+'_class_'+field]
            check(arm+'/class_sum/'+field,(abs(classes.sum(2)-(full-prefix))/np.maximum(1.,abs(full-prefix))).max(),0. if 'hits' in field else lim['projection_accounting_relative'])
    check('timestep_paired_decision',result['contrasts']['divided_minus_undivided'][0]['resolved']!=result['contrasts']['divided_minus_undivided'][1]['resolved'])
    for field,target in [('state','state'),('ligand','F'),('integral_GN','integral_GN'),('production','P'),('degradation','D')]:check('event_prefix_sample/'+field,not np.array_equal(data['prefix_'+field][:,-1],data['event_before_'+target]))
    reference_errors=np.zeros(2);reference_windows=np.zeros(2);reference_lift=np.zeros(2);lookup={};scale=np.r_[np.tile(B,N),np.full(N,cfg['initial_ligand'])]
    for row in refs:
        key=(row['population_id'],row['method']);check('reference_success/'+str(key),not row['success'])
        if not row['success']:continue
        a=np.asarray(row['state']);times=np.r_[0.,data['prefix_times'],data['post_times']]
        if a.shape!=(len(times),7*N+2) or not np.isfinite(a).all() or not np.array_equal(row['times'],times):check('reference_content/'+str(key),1.);continue
        if key in lookup:check('reference_duplicate/'+str(key),1.)
        lookup[key]=a;pi=key[0]
        check('reference_initial/'+str(key),abs(a[0]-np.r_[det_initial['x'][pi].ravel(),det_initial['F'][pi],np.zeros(2*N+2)]).max())
        for arm in ARMS:
            family=np.arange(N) if arm=='undivided' else data['family_divided'];n=len(family)
            actualx=np.concatenate([deterministic['prefix_state'][:,:,pi][:,:,family],deterministic[arm+'_state'][:,:,pi]],axis=1);actualF=np.concatenate([deterministic['prefix_ligand'][:,:,pi][:,:,family],deterministic[arm+'_ligand'][:,:,pi]],axis=1)
            expectedx=a[1:,:4*N].reshape(-1,N,4)[:,family];expectedF=a[1:,4*N:5*N][:,family]
            for ri in range(2):reference_errors[ri]=max(reference_errors[ri],float(abs((actualx[ri]-expectedx)/B).max()),float(abs((actualF[ri]-expectedF)/cfg['initial_ligand']).max()))
            for ti,t in enumerate(cfg['readout_times']):
                end=round(t/cfg['sample_interval']);start=round((t-cfg['readout_window'])/cfg['sample_interval']);w=((a[end,5*N:7*N]-a[start,5*N:7*N])/cfg['readout_window']).reshape(N,2)[family]
                for ri in range(2):reference_windows[ri]=max(reference_windows[ri],float(abs((deterministic[arm+'_window_GN'][ri,ti,pi]-w)/B[:2]).max()))
        P,D=a[:,-2],a[:,-1];origin=det_initial['initial_total'][pi];check('reference_budget/'+str(key),(abs(a[:,4*N:5*N].sum(-1)-origin-P+D)/np.maximum.reduce([np.full(len(P),origin),abs(P),abs(D)])).max(),lim['relative_ligand_budget'])
    expected={(pi,m) for pi in cfg['references']['population_ids'] for m in cfg['references']['methods']};check('reference_coverage',set(lookup)!=expected)
    solver=0.
    for pi in cfg['references']['population_ids']:
        a,b=lookup.get((pi,'BDF')),lookup.get((pi,'Radau'))
        if a is not None and b is not None:solver=max(solver,float(abs((a[:,:7*N]-b[:,:7*N])/np.r_[scale,np.tile(B[:2],N)*duration]).max()))
    for ri in range(2):
        for field,normalizer in [('state',B),('ligand',cfg['initial_ligand']),('integral_GN',B[:2]*duration)]:
            actual=deterministic['divided_'+field][ri];expected=np.repeat(deterministic['undivided_'+field][ri],2,axis=2);reference_lift[ri]=max(reference_lift[ri],float(abs((actual-expected)/normalizer).max()))
        check('deterministic_lift/'+str(ri),reference_lift[ri],lim['copy_reference_lift'])
    for arm in ARMS:
        check('deterministic_physical/'+arm,not deterministic[arm+'_all_physical'].all());check('deterministic_projection/'+arm,abs(deterministic[arm+'_correction']).max());check('deterministic_budget/'+arm,deterministic[arm+'_max_budget'].max(),lim['relative_ligand_budget'])
    check('reference_paths',reference_errors.max(),lim['reference_endpoint']);check('reference_windows',reference_windows.max(),lim['reference_endpoint']);check('reference_solver_difference',solver,lim['reference_solver_difference'])
    result.update(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),checks=checks,baseline_replay=replay,reference_count=len(refs),reference_path_error_by_step=reference_errors.tolist(),reference_window_error_by_step=reference_windows.tolist(),reference_solver_difference=solver,deterministic_lift_error_by_step=reference_lift.tolist(),projection=projection,population_ids=initial['ids'].tolist(),new_developmental_histories=0,replication='24 reused random chemical preparations paired across2 size arms and2steps; cells/families/steps/references nested. No zygote histories or experimental lineage identities.')
    return result

def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text())
    for group in ['parent','baseline']:
        root=Path(cfg[group]['root'])
        for name,pin in cfg[group]['hashes'].items():
            if sha(root/name)!=pin:raise ValueError('Changed '+group+' '+name)
    root=Path(output);root.mkdir(parents=True,exist_ok=False);shutil.copyfile(protocol,root/'registration.json')
    names=['embryo/growing_profile_formation.py','benchmarks/stage_response/growing_profile_formation.py','benchmarks/stage_response/growing_profile_formation_audit.py','tests/test_growing_profile_formation.py','tests/test_growing_profile_formation_audit.py','tests/test_growing_profile_kernel.py','benchmarks/stage_response/source_snapshot.py','embryo/progenitor_formation.py','embryo/noise_formation.py','embryo/identity_state_map.py','embryo/tristable.py','embryo/formation_feedback_control.py','docs/formation_feedback_control_protocol.json','docs/growing_profile_formation_protocol.json','docs/growing_profile_formation_protocol.md','docs/growing_profile_formation.md','benchmarks/stage_response/growing_profile_uniform_spectrum.py','docs/growing_profile_uniform_spectrum.json','embryo/profile_partition.py','benchmarks/stage_response/growing_profile_formation_plot.py']
    write_json(root/'sources.json',snapshot_sources([REPO/p for p in names],REPO,root/'source'))
    write_json(root/'environment.json',dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1))
    baseline=Path(cfg['baseline']['root']);shutil.copyfile(baseline/'initial.npz',root/'initial.npz');shutil.copyfile(baseline/'deterministic_initial.npz',root/'deterministic_initial.npz');initial=dict(np.load(root/'initial.npz',allow_pickle=False));det_initial=dict(np.load(root/'deterministic_initial.npz',allow_pickle=False));refs=selected_references(cfg)
    write_json(root/'reference_index.json',[dict(population_id=r['population_id'],arm=r['arm'],method=r['method'],source_sha256=cfg['references']['source_sha256'],row_sha256=hashlib.sha256(json.dumps(r,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()) for r in refs])
    started=time.perf_counter();write_json(root/'progress.json',dict(phase='stochastic_batches',complete=False))
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        for task in as_completed([pool.submit(worker,cfg,str(root),i) for i in range(len(cfg['batches']))]):task.result()
        write_json(root/'progress.json',dict(phase='deterministic_validation',complete=False,elapsed_seconds=time.perf_counter()-started));pool.submit(deterministic_worker,cfg,str(root)).result()
    data=merge(root,cfg);np.savez_compressed(root/'arrays.npz',**data);deterministic=dict(np.load(root/'deterministic.npz',allow_pickle=False));parent=dict(np.load(baseline/'arrays.npz',allow_pickle=False));result=summarize(cfg,initial,data,det_initial,deterministic,refs,parent)
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.npz','.json'] and 'progress' not in p.name})
    write_json(root/'result.json',result);write_json(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']));return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/growing_profile_formation_protocol.json');p.add_argument('--output',required=True);a=p.parse_args();r=run(a.protocol,a.output);print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
