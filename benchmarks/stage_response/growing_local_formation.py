"""Registered shared-versus-local formation across one conservative division."""
from __future__ import annotations
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
import hashlib,json,platform,shutil,time
from pathlib import Path
import numpy as np
import scipy
from benchmarks.stage_response.source_snapshot import snapshot_sources
from embryo.growing_local_formation import simulate,reference,ARMS,ARRAY_STATS,SCALAR_STATS,CLASS_STATS,CLASS_META
from embryo.growing_local_transport import ring_geometry,cfl_number,geometry_receipt as transport_receipt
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

def summarize(cfg,initial,data,det_initial,deterministic,refs,shared,geometry):
    result=classify(cfg,data);checks=[];lim=cfg['limits'];B=production_bounds(cfg['parameters']);N=cfg['cells'];duration=cfg['duration'];event=cfg['division_time']
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    check('initial_exact_root',abs(initial['x']-cfg['initial_cell']).max(),lim['initial_mean']);check('initial_ligand_root',abs(initial['F']-cfg['initial_ligand']).max(),lim['initial_mean'])
    check('no_initial_opposing_band_cells',np.isin(activity_bands(initial['x'][...,0],initial['x'][...,1],B[:2]),[0,1]).sum())
    check('capacity_total_undivided',abs(data['capacities_undivided'].sum()-N),lim['event_conservation']);check('capacity_total_divided',abs(data['capacities_divided'].sum()-N),lim['event_conservation'])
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
        for field,key in [('max_budget','relative_ligand_budget'),('max_transport','transport_sum')]:check(arm+'/'+field,data[arm+'_'+field].max(),lim[key])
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
    for field,target in [('state','state'),('ligand','F'),('integral_GN','integral_GN'),('production','P'),('degradation','D')]:check('event_prefix_sample/'+field,not np.array_equal(data['prefix_'+field][:,-1],data['event_before_'+target]))
    for label,receipt in geometry.items():
        V=np.asarray(receipt['widths']);K=np.asarray(receipt['K']);L=np.asarray(receipt['laplacian']);eig=np.linalg.eigvalsh(K)
        check('geometry/'+label+'/length',abs(V.sum()-N),lim['event_conservation']);check('geometry/'+label+'/positive_widths',not(V>0).all());check('geometry/'+label+'/positive_faces',not(np.asarray(receipt['edge_conductances'])>0).all())
        check('geometry/'+label+'/symmetric_K',abs(K-K.T).max(),lim['geometry_symmetry']);check('geometry/'+label+'/constant_nullspace',abs(L.sum(-1)).max(),lim['geometry_nullspace']);check('geometry/'+label+'/weighted_conservation',abs(V@L).max(),lim['geometry_nullspace']);check('geometry/'+label+'/negative_K_eigenvalue',max(0.,-float(eig.min())),lim['geometry_negative_eigenvalue']);check('geometry/'+label+'/cfl',max(receipt['cfl_numbers']),lim['local_cfl'])
    reference_errors=np.zeros(2);reference_windows=np.zeros(2);solver=0.;lookup={}
    expected={(pi,arm,method) for pi in cfg['references']['population_ids'] for arm in ARMS for method in cfg['references']['methods']}
    for row in refs:
        key=(row['population_id'],row['arm'],row['method']);check('reference_success/'+str(key),not row['success'])
        for flag in ['prefix_success','post_success','prefix_reached_end','post_reached_end']:check('reference_'+flag+'/'+str(key),not row[flag])
        if not row['success']:continue
        pi,arm,method=key;n=N if arm=='undivided' else 2*N;V=np.ones(n) if arm=='undivided' else np.tile(cfg['daughter_fractions'],N)
        a=np.asarray(row['prefix_state']);b=np.asarray(row['post_state']);pt=np.r_[0.,data['prefix_times']];qt=np.r_[event,data['post_times']]
        valid=a.shape==(len(pt),7*N+2) and b.shape==(len(qt),7*n+2) and np.isfinite(a).all() and np.isfinite(b).all() and np.array_equal(row['prefix_times'],pt) and np.array_equal(row['post_times'],qt)
        check('reference_content/'+str(key),not valid)
        if not valid:continue
        check('reference_duplicate/'+str(key),key in lookup);lookup[key]=(a,b)
        check('reference_initial/'+str(key),abs(a[0]-np.r_[det_initial['x'][pi].ravel(),det_initial['F'][pi],np.zeros(2*N+2)]).max())
        before=np.asarray(row['event_before']);after=np.asarray(row['event_after']);check('reference_event_before/'+str(key),abs(before-a[-1]).max(),lim['reference_remap']);check('reference_event_after/'+str(key),abs(after-b[0]).max(),lim['reference_remap'])
        from embryo.growing_local_formation import lift_augmented
        lifted=lift_augmented(before,cfg['daughter_fractions']) if arm=='divided' else before
        check('reference_event_lift/'+str(key),abs(after-lifted).max(),lim['reference_remap'])
        check('reference_event_Q/'+str(key),abs((after[4*n:5*n]*V).sum()-before[4*N:5*N].sum()),lim['event_conservation'])
        for stage,states,v in [('prefix',a,np.ones(N)),('post',b,V)]:
            width=len(v);origin=det_initial['initial_total'][pi];Q=(states[:,4*width:5*width]*v).sum(-1);production,degradation=states[:,-2],states[:,-1];scale=np.maximum.reduce([np.full(len(states),origin),abs(production),abs(degradation)])
            check('reference_budget/'+str(key)+'/'+stage,(abs(Q-origin-production+degradation)/scale).max(),lim['relative_ligand_budget'])
            internal=np.asarray(row[stage+'_internal_state']);it=np.asarray(row[stage+'_internal_times']);check('reference_internal_content/'+str(key)+'/'+stage,internal.ndim!=2 or internal.shape!=(len(it),7*width+2) or not np.isfinite(internal).all() or not(np.diff(it)>0).all())
            if internal.ndim==2 and internal.shape==(len(it),7*width+2):
                check('reference_internal_endpoints/'+str(key)+'/'+stage,max(abs(internal[0]-states[0]).max(),abs(internal[-1]-states[-1]).max()),lim['reference_remap'])
                Q=(internal[:,4*width:5*width]*v).sum(-1);P,D=internal[:,-2],internal[:,-1];scale=np.maximum.reduce([np.full(len(P),origin),abs(P),abs(D)])
                check('reference_internal_budget/'+str(key)+'/'+stage,(abs(Q-origin-P+D)/scale).max(),lim['relative_ligand_budget']);check('reference_internal_physical/'+str(key)+'/'+stage,not((internal[:,:5*width]>=0).all() and(internal[:,:4*width].reshape(-1,width,4)[...,3]<=1).all()))
        for ri in range(2):
            prefix=np.concatenate([deterministic['prefix_state'][ri,:,pi].reshape(len(pt)-1,4*N),deterministic['prefix_ligand'][ri,:,pi]],-1)
            post=np.concatenate([deterministic[arm+'_state'][ri,:,pi].reshape(len(qt)-1,4*n),deterministic[arm+'_ligand'][ri,:,pi]],-1)
            reference_errors[ri]=max(reference_errors[ri],float(abs((prefix-a[1:,:5*N])/np.r_[np.tile(B,N),np.full(N,cfg['initial_ligand'])]).max()),float(abs((post-b[1:,:5*n])/np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]).max()))
        for ti,t in enumerate(cfg['readout_times']):
            end=round((t-event)/cfg['sample_interval']);start=round((t-cfg['readout_window']-event)/cfg['sample_interval']);window=((b[end,5*n:7*n]-b[start,5*n:7*n])/cfg['readout_window']).reshape(n,2)
            for ri in range(2):reference_windows[ri]=max(reference_windows[ri],float(abs((deterministic[arm+'_window_GN'][ri,ti,pi]-window)/B[:2]).max()))
    check('reference_coverage',set(lookup)!=expected)
    for pi,arm in [(pi,arm) for pi in cfg['references']['population_ids'] for arm in ARMS]:
        one,two=lookup.get((pi,arm,'BDF')),lookup.get((pi,arm,'Radau'))
        if one is None or two is None:continue
        for stage,(a,b) in enumerate(zip(one,two)):
            n=N if stage==0 or arm=='undivided' else 2*N;scale=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand']),np.tile(B[:2],n)*duration]
            solver=max(solver,float(abs((a[:,:7*n]-b[:,:7*n])/scale).max()))
    for arm in ARMS:
        check('deterministic_physical/'+arm,not deterministic[arm+'_all_physical'].all());check('deterministic_projection/'+arm,abs(deterministic[arm+'_correction']).max());check('deterministic_budget/'+arm,deterministic[arm+'_max_budget'].max(),lim['relative_ligand_budget']);check('deterministic_transport/'+arm,deterministic[arm+'_max_transport'].max(),lim['transport_sum'])
    check('reference_paths',reference_errors.max(),lim['reference_endpoint']);check('reference_windows',reference_windows.max(),lim['reference_endpoint']);check('reference_solver_difference',solver,lim['reference_solver_difference'])
    local=result;shared_result=classify(cfg,shared);contexts={'shared':shared_result,'local':local};contrasts={}
    for context in ['shared','local']:
        r=contexts[context]['readouts'];contrasts[context+'_divided_minus_undivided']=[paired(np.asarray(r['divided']['retained_capacity'])[ri].astype(float)-np.asarray(r['undivided']['retained_capacity'])[ri]) for ri in range(2)]
    rlocal=local['readouts'];rshared=shared_result['readouts']
    for arm in ARMS:contrasts['local_minus_shared_'+arm]=[paired(np.asarray(rlocal[arm]['retained_capacity'])[ri].astype(float)-np.asarray(rshared[arm]['retained_capacity'])[ri]) for ri in range(2)]
    contrasts['difference_of_differences']=[paired(np.asarray(rlocal['divided']['retained_capacity'])[ri].astype(float)-np.asarray(rlocal['undivided']['retained_capacity'])[ri]-np.asarray(rshared['divided']['retained_capacity'])[ri]+np.asarray(rshared['undivided']['retained_capacity'])[ri].astype(float)) for ri in range(2)]
    for name,value in contrasts.items():check('timestep_paired_decision/'+name,value[0]['resolved']!=value[1]['resolved'],lim['paired_decision_disagreements'])
    return dict(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),checks=checks,contexts=contexts,rows=[dict(row,context=context) for context,value in contexts.items() for row in value['rows']],contrasts=contrasts,projection=projection,reference_count=len(refs),reference_path_error_by_step=reference_errors.tolist(),reference_window_error_by_step=reference_windows.tolist(),reference_solver_difference=solver,population_ids=initial['ids'].tolist(),new_developmental_histories=0,replication='24 reused chemical preparations; shared controls reused by hash, local2arms newly integrated, preparation-level paired contrasts. No3D mechanics, new zygotes or experimentally calibrated identities.')

def serial(value):
    if isinstance(value,np.ndarray):return value.tolist()
    if isinstance(value,np.generic):return value.item()
    if isinstance(value,dict):return {k:serial(v) for k,v in value.items()}
    return value

def geometry_receipt(cfg):
    result={}
    for label,V in [('prefix',np.ones(cfg['cells'])),('divided',np.tile(cfg['daughter_fractions'],cfg['cells']))]:
        result[label]=transport_receipt(V,cfg['diffusivity'],[cfg['fine_step'],2*cfg['fine_step']],cfg['ligand_parameters']['kdf'])
    return result

def reference_worker(cfg,root,pi,arm,method):return reference(cfg,dict(np.load(Path(root)/'deterministic_initial.npz',allow_pickle=False)),pi,arm,method)

def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text())
    for group in ['parent','shared']:
        parent=Path(cfg[group]['root'])
        for name,pin in cfg[group]['hashes'].items():
            if sha(parent/name)!=pin:raise ValueError('Changed '+group+' '+name)
    refspec=cfg['shared_references']
    if sha(Path(refspec['source_root'])/refspec['source_file'])!=refspec['source_sha256']:raise ValueError('Changed shared reference source')
    geometry=geometry_receipt(cfg)
    if max(max(g['cfl_numbers']) for g in geometry.values())>cfg['limits']['local_cfl']:raise ValueError('Registered local positivity CFL fails; no timestep rescue')
    root=Path(output);root.mkdir(parents=True,exist_ok=False);shutil.copyfile(protocol,root/'registration.json')
    names=['embryo/growing_local_formation.py','embryo/growing_local_transport.py','benchmarks/stage_response/growing_local_formation.py','benchmarks/stage_response/growing_local_formation_audit.py','tests/test_growing_local_formation.py','tests/test_growing_local_formation_audit.py','tests/test_growing_local_transport.py','docs/growing_local_formation_protocol.json','docs/growing_local_formation.md','benchmarks/stage_response/growing_local_spectrum.py','docs/growing_local_uniform_spectrum.json','benchmarks/stage_response/source_snapshot.py','embryo/progenitor_formation.py','embryo/noise_formation.py','embryo/identity_state_map.py','embryo/tristable.py','embryo/growing_profile_formation.py','docs/growing_profile_formation_protocol.json','docs/growing_local_transport_preflight.json','benchmarks/stage_response/growing_local_formation_plot.py','tests/test_growing_local_physics.py','docs/progenitor_formation_protocol.json']
    write_json(root/'sources.json',snapshot_sources([REPO/p for p in names],REPO,root/'source'));write_json(root/'geometry.json',geometry);shutil.copyfile(REPO/'docs/growing_local_transport_preflight.json',root/'transport_preflight.json')
    write_json(root/'environment.json',dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1))
    sharedroot=Path(cfg['shared']['root']);shutil.copyfile(sharedroot/'initial.npz',root/'initial.npz');shutil.copyfile(sharedroot/'deterministic_initial.npz',root/'deterministic_initial.npz');initial=dict(np.load(root/'initial.npz',allow_pickle=False));det_initial=dict(np.load(root/'deterministic_initial.npz',allow_pickle=False))
    write_json(root/'shared_reference_index.json',json.loads((sharedroot/'reference_index.json').read_text()));started=time.perf_counter();write_json(root/'progress.json',dict(phase='local_stochastic_batches',complete=False))
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        for task in as_completed([pool.submit(worker,cfg,str(root),i) for i in range(len(cfg['batches']))]):task.result()
        write_json(root/'progress.json',dict(phase='local_deterministic_validation',complete=False,elapsed_seconds=time.perf_counter()-started));jobs=[pool.submit(deterministic_worker,cfg,str(root))];refs=[]
        for task in as_completed([pool.submit(reference_worker,cfg,str(root),pi,arm,method) for pi in cfg['references']['population_ids'] for arm in ARMS for method in cfg['references']['methods']]):refs.append(task.result())
        jobs[0].result()
    refs.sort(key=lambda r:(r['population_id'],r['arm'],r['method']));write_json(root/'references.json',refs)
    data=merge(root,cfg);np.savez_compressed(root/'arrays.npz',**data);det=dict(np.load(root/'deterministic.npz',allow_pickle=False));shared=dict(np.load(sharedroot/'arrays.npz',allow_pickle=False));result=summarize(cfg,initial,data,det_initial,det,refs,shared,geometry)
    shared_result=json.loads((sharedroot/'result.json').read_text());shared_audit=json.loads((sharedroot/'independent_audit.json').read_text());qualified=bool(shared_result['numerical_pass'] and shared_audit['qualified']);result['checks'].append(dict(name='qualified_shared_controls',value=float(not qualified),limit=0.,passed=qualified));result['numerical_pass'] &= qualified
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.npz','.json'] and 'progress' not in p.name})
    write_json(root/'result.json',result);write_json(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']));return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/growing_local_formation_protocol.json');p.add_argument('--output',required=True);a=p.parse_args();r=run(a.protocol,a.output);print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
