"""Bounded transport/noise decomposition resumed from qualified local prefixes."""
from __future__ import annotations
import argparse,hashlib,json,platform,shutil,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
import numpy as np
import scipy
from benchmarks.stage_response.source_snapshot import snapshot_sources
from benchmarks.stage_response.growing_profile_formation import classify as profile_classify,paired
from embryo.division_mechanism import simulate,validate,extract_source,NEW_ARMS,ARRAY_STATS,SCALAR_STATS,CLASS_STATS,CLASS_META
from embryo.growing_local_formation import lift_augmented
from embryo.growing_local_transport import ring_geometry,cfl_number
from embryo.division_transport_control import parent_rate_geometry,control_cfl
from embryo.progenitor_formation import production_bounds
REPO=Path(__file__).resolve().parents[2]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write_json(path,value):
    path=Path(path);tmp=path.with_suffix(path.suffix+'.tmp');tmp.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n');tmp.replace(path)
def serial(v):
    if isinstance(v,np.ndarray):return v.tolist()
    if isinstance(v,np.generic):return v.item()
    if isinstance(v,dict):return {k:serial(x) for k,x in v.items()}
    return v

def worker(cfg,root,bi):
    root=Path(root);source=dict(np.load(root/'initial.npz',allow_pickle=False));started=time.perf_counter()
    def progress(t):write_json(root/f'batch-{bi}-progress.json',dict(time=t,complete=False,elapsed_seconds=time.perf_counter()-started))
    data=simulate(cfg,source,cfg['batches'][bi],progress);np.savez_compressed(root/f'batch-{bi}.npz',**data);write_json(root/f'batch-{bi}-progress.json',dict(time=cfg['duration'],complete=True,elapsed_seconds=time.perf_counter()-started));return bi

def deterministic_worker(cfg,root):
    root=Path(root);source=dict(np.load(root/'deterministic_initial.npz',allow_pickle=False));batch=dict(cfg['batches'][0],ids=[0,1]);np.savez_compressed(root/'deterministic.npz',**simulate(cfg,source,batch,noise=False))

def merge(root,cfg):
    handles=[np.load(Path(root)/f'batch-{i}.npz',allow_pickle=False) for i in range(len(cfg['batches']))];out={}
    histories={'state','ligand','block_GN','integral_GN','production','degradation','window_GN','old_state','old_ligand'};events={'event_after_state','event_after_F','event_after_integral_GN','event_after_P','event_after_D','first_state','first_ligand','first_production','first_degradation'}
    for key in handles[0].files:
        vals=[h[key] for h in handles];axis=3 if key in histories else 2 if key in events|set(ARRAY_STATS+CLASS_STATS)|{'last_xi'} else 1 if key in ['first_xi','coarse_xi','temporal_bridge','branch_xi','branch_temporal_bridge'] else 0 if key in ['ids','resume_coarse_xi','resume_temporal_bridge'] else None
        if axis is not None:out[key]=np.concatenate(vals,axis=axis)
        elif key.startswith('max_'):out[key]=np.max(vals,axis=0)
        elif key=='all_physical':out[key]=np.all(vals,axis=0)
        else:
            if not all(np.array_equal(vals[0],v) for v in vals[1:]):raise ValueError('Batchmetadata '+key)
            out[key]=vals[0]
    for h in handles:h.close()
    return out

def classify(cfg,data,source,baseline):
    readouts={};rows=[];mismatches={k:[] for k in ['cell_bands','retained_preparations','capacity_opposing']};prewindow=None;instant=None
    for arm in cfg['arms']:
        GN=baseline['divided_window_GN'] if arm=='geo_capacity' else data['window_GN'][:,:,cfg['new_arms'].index(arm)]
        view=dict(ids=source['ids'],capacities_undivided=np.ones(cfg['cells']),capacities_divided=np.tile(cfg['daughter_fractions'],cfg['cells']),undivided_window_GN=baseline['undivided_window_GN'],divided_window_GN=GN,pre_window_GN=source['pre_window_GN'],event_before_state=source['x'])
        result=profile_classify(cfg,view);readouts[arm]=result['readouts']['divided'];rows.append(dict(result['rows'][1],arm=arm))
        for field in mismatches:
            for m in result['mismatches'][field]:
                if m['arm']=='divided':mismatches[field].append(dict(m,arm=arm))
        prewindow=result['prewindow_codes'];instant=result['instant_event_codes'];pre_mismatches=result['mismatches']['prewindow_bands']
    contrasts={name:[paired(np.asarray(readouts[a]['retained_capacity'])[ri].astype(float)-np.asarray(readouts[b]['retained_capacity'])[ri]) for ri in range(2)] for name,(a,b) in cfg['contrast_pairs'].items()}
    contrasts[cfg['interaction_key']]=[paired(np.asarray(readouts['geo_capacity']['retained_capacity'])[ri].astype(float)-np.asarray(readouts['geo_fixed']['retained_capacity'])[ri]-np.asarray(readouts['parent_capacity']['retained_capacity'])[ri]+np.asarray(readouts['parent_fixed']['retained_capacity'])[ri].astype(float)) for ri in range(2)]
    mismatches['prewindow_bands']=pre_mismatches
    return dict(readouts=readouts,rows=rows,contrasts=contrasts,mismatches=mismatches,prewindow_codes=prewindow,instant_event_codes=instant)

def references(cfg):
    path=Path(cfg['source']['root'])/'references.json';rows=json.loads(path.read_text());result=[];index=[]
    for row in rows:
        if row['population_id'] not in cfg['references']['population_ids'] or row['method'] not in cfg['references']['methods']:continue
        transport='geometric' if row['arm']=='divided' else 'parent_rate';lift=transport=='parent_rate';copy=dict(row,transport=transport)
        if lift:
            for key in ['post_state','post_internal_state']:copy[key]=[lift_augmented(np.asarray(y),cfg['daughter_fractions']).tolist() for y in row[key]]
            copy['event_after']=lift_augmented(np.asarray(row['event_after']),cfg['daughter_fractions']).tolist()
        result.append(copy);index.append(dict(transport=transport,population_id=row['population_id'],method=row['method'],source_arm=row['arm'],lifted=lift,source_sha256=cfg['source']['hashes']['references.json'],row_sha256=hashlib.sha256(json.dumps(row,sort_keys=True,separators=(',',':'),allow_nan=False).encode()).hexdigest()))
    return result,index

def geometry_receipt(cfg):
    V=np.tile(cfg['daughter_fractions'],cfg['cells']);dt=[cfg['fine_step'],2*cfg['fine_step']];geo=ring_geometry(V,cfg['diffusivity']);parent=parent_rate_geometry(cfg['cells'],cfg['daughter_fractions'],cfg['diffusivity']);geo['cfl']=[cfl_number(V,geo['edge_conductances'],h,cfg['ligand_parameters']['kdf']) for h in dt];parent['cfl']=[control_cfl(parent,h,cfg['ligand_parameters']['kdf']) for h in dt];return serial(dict(geometric=geo,parent_rate=parent))

def summarize(cfg,source,data,det_source,det,baseline,old_det,refs,geometry):
    result=classify(cfg,data,source,baseline);checks=[];lim=cfg['limits'];B=production_bounds(cfg['parameters']);N=cfg['cells'];event=cfg['division_time'];duration=cfg['duration'];V=np.tile(cfg['daughter_fractions'],N);posttime=duration-event
    def check(name,value,limit=0.):checks.append(dict(name=name,value=float(value),limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    for field,key in [('state','x'),('F','F'),('integral_GN','integral_GN')]:
        expected=np.repeat(source[key],2,axis=2);check('restore/'+field,not np.array_equal(data['event_after_'+field],np.broadcast_to(expected[:,None],data['event_after_'+field].shape)),lim['restore'])
    for field,key in [('P','production'),('D','degradation')]:check('restore/'+field,not np.array_equal(data['event_after_'+field],np.broadcast_to(source[key][:,None],data['event_after_'+field].shape)),lim['restore'])
    parent=geometry['parent_rate'];L=np.asarray(parent['laplacian']);P=np.asarray(parent['copy_lift']);R=np.asarray(parent['family_average']);Lp=np.asarray(parent['parent_laplacian'])
    for name,value in [('RP',abs(R@P-np.eye(N)).max()),('LP',abs(L@P-P@Lp).max()),('RL',abs(R@L-Lp@R).max())]:check('operator/'+name,value,lim['operator_identity'])
    for name,g in geometry.items():
        K=np.asarray(g['K']);L=np.asarray(g['laplacian']);check('operator/'+name+'/symmetric',abs(K-K.T).max(),lim['geometry_symmetry']);check('operator/'+name+'/constant',abs(L.sum(-1)).max(),lim['geometry_nullspace']);check('operator/'+name+'/conservative',abs(V@L).max(),lim['geometry_nullspace']);check('operator/'+name+'/positive_K',max(0.,-float(np.linalg.eigvalsh(K).min())),lim['geometry_negative_eigenvalue']);check('operator/'+name+'/cfl',max(g['cfl']),lim['local_cfl'])
    projection={}
    for ai,arm in enumerate(cfg['new_arms']):
        core=result['readouts'][arm];check(arm+'/physical',not data['all_physical'][:,ai].all())
        for field,key in [('max_budget','relative_ligand_budget'),('max_transport','transport_sum')]:check(arm+'/'+field,data[field][:,ai].max(),lim[key])
        expectedtime=N*event+2*N*posttime;expectednoise=N*event+2*N*(cfg['noise_stop']-event)
        for field,expected in [('cell_time',np.full(2,expectedtime)),('cell_steps',expectedtime/data['dt']),('noise_cell_time',np.full(2,expectednoise)),('noise_cell_steps',expectednoise/data['dt']),('capacity_steps',N*duration/data['dt']),('noise_capacity_steps',N*cfg['noise_stop']/data['dt'])]:check(arm+'/opportunities/'+field,abs(data[field][:,ai]-expected).max(),lim['event_conservation'])
        hit=data['hits'][:,ai]/data['cell_steps'][:,ai,None,None];rate=data['correction'][:,ai]/data['cell_time'][:,ai,None,None]/B;check(arm+'/projection_hit_fraction',hit.max(),lim['projection_hit_fraction']);check(arm+'/normalized_projection_rate',rate.max(),lim['normalized_projection_rate']);projection[arm]=dict(max_hit_fraction=float(hit.max()),max_normalized_rate=float(rate.max()))
        for field in ['capacity_fractions','unweighted_fractions','weighted_mean_GN','unweighted_mean_GN']:
            a=np.asarray(core[field]).mean(2);check(arm+'/timestep/'+field,abs(a[0]-a[1]).max(),lim['fine_coarse_mean_GN'] if 'mean_GN' in field else lim['fine_coarse_band_fraction'])
        a=np.asarray(core['retained_capacity']);check(arm+'/timestep/retained',abs(a[0].mean()-a[1].mean()),lim['retained_fraction_step_difference'])
        for field in ['hits','correction','noise_hits','noise_correction']:
            post=data[field][:,ai]-source[field];classes=data['class_'+field][:,ai].sum(-2);check(arm+'/class_accounting/'+field,(abs(post-classes)/np.maximum(1.,abs(post))).max(),0. if 'hits' in field else lim['projection_accounting_relative'])
        origin=source['initial_total'];Q=(data['ligand'][:,:,ai]*V).sum(-1);prod=data['production'][:,:,ai];loss=data['degradation'][:,:,ai];scale=np.maximum.reduce([np.broadcast_to(origin,Q.shape),abs(prod),abs(loss)]);check(arm+'/sampled_budget',(abs(Q-origin-prod+loss)/scale).max(),lim['relative_ligand_budget'])
        integral=data['integral_GN'][:,:,ai];start=np.repeat(source['integral_GN'],2,axis=2)[:,None];diff=np.diff(np.concatenate([start,integral],axis=1),axis=1)/cfg['sample_interval'];check(arm+'/integral_blocks',abs((diff-data['block_GN'][:,:,ai])/B[:2]).max(),lim['integral_window_reconstruction'])
        for ti,t in enumerate(cfg['readout_times']):
            end=round((t-event)/cfg['sample_interval']);begin=round((t-cfg['readout_window']-event)/cfg['sample_interval']);window=data['block_GN'][:,begin:end,ai].mean(1);check(arm+'/window/'+str(t),abs((window-data['window_GN'][:,ti,ai])/B[:2]).max(),lim['window_reconstruction']);fromI=(integral[:,end-1]-integral[:,begin-1])/cfg['readout_window'];check(arm+'/integral_window/'+str(t),abs((fromI-data['window_GN'][:,ti,ai])/B[:2]).max(),lim['integral_window_reconstruction'])
    for name,c in result['contrasts'].items():check('decision/'+name,c[0]['resolved']!=c[1]['resolved'],lim['paired_decision_disagreements'])
    path=np.zeros(2);windows=np.zeros(2);solver=0.;lookup={};comparison_count=0
    for row in refs:
        key=(row['population_id'],row['transport'],row['method']);check('reference_success/'+str(key),not row['success']);a=np.asarray(row['post_state']);pi=row['population_id'];valid=a.shape==(len(data['times'])+1,14*N+2) and np.isfinite(a).all() and np.array_equal(row['post_times'],np.r_[event,data['times']]);check('reference_content/'+str(key),not valid)
        if not row['success'] or not valid:continue
        check('reference_duplicate/'+str(key),key in lookup);lookup[key]=a
        initial=np.asarray(row['event_after']);check('reference_start/'+str(key),abs(a[0]-initial).max(),lim['reference_remap'])
        for stage in ['prefix','post']:
            states=np.asarray(row[stage+'_internal_state']);n=(states.shape[-1]-2)//7;vol=np.ones(N) if stage=='prefix' else V;origin=det_source['initial_total'][pi];q=(states[:,4*n:5*n]*vol).sum(-1);pr,de=states[:,-2],states[:,-1];scale=np.maximum.reduce([np.full(len(q),origin),abs(pr),abs(de)]);check('reference_budget/'+str(key)+'/'+stage,(abs(q-origin-pr+de)/scale).max(),lim['relative_ligand_budget'])
        for ai,arm in enumerate(cfg['new_arms']):
            if cfg['arm_settings'][arm]['transport']!=row['transport']:continue
            comparison_count+=1
            for ri in range(2):
                actual=np.concatenate([det['state'][ri,:,ai,pi].reshape(len(data['times']),8*N),det['ligand'][ri,:,ai,pi]],-1);path[ri]=max(path[ri],float(abs((actual-a[1:,:10*N])/np.r_[np.tile(B,2*N),np.full(2*N,cfg['initial_ligand'])]).max()))
            for ti,t in enumerate(cfg['readout_times']):
                end=round((t-event)/cfg['sample_interval']);start=round((t-cfg['readout_window']-event)/cfg['sample_interval']);w=((a[end,10*N:14*N]-a[start,10*N:14*N])/cfg['readout_window']).reshape(2*N,2)
                for ri in range(2):windows[ri]=max(windows[ri],float(abs((det['window_GN'][ri,ti,ai,pi]-w)/B[:2]).max()))
    expected={(pi,tr,m) for pi in cfg['references']['population_ids'] for tr in ['geometric','parent_rate'] for m in cfg['references']['methods']};check('reference_coverage',set(lookup)!=expected);check('reference_comparison_count',comparison_count!=12)
    for pi,tr in [(pi,tr) for pi in cfg['references']['population_ids'] for tr in ['geometric','parent_rate']]:
        a,b=lookup.get((pi,tr,'BDF')),lookup.get((pi,tr,'Radau'))
        if a is not None and b is not None:solver=max(solver,float(abs((a[:,:14*N]-b[:,:14*N])/np.r_[np.tile(B,2*N),np.full(2*N,cfg['initial_ligand']),np.tile(B[:2],2*N)*duration]).max()))
    lift=np.zeros((2,3))
    for ai,arm in enumerate(cfg['new_arms']):
        for ri in range(2):
            for field,norm in [('state',B),('ligand',cfg['initial_ligand']),('integral_GN',B[:2]*duration)]:
                expected=old_det['divided_'+field][ri] if cfg['arm_settings'][arm]['transport']=='geometric' else np.repeat(old_det['undivided_'+field][ri],2,axis=2);lift[ri,ai]=max(lift[ri,ai],float(abs((det[field][ri,:,ai]-expected)/norm).max()))
            check('deterministic_lift/'+arm+'/'+str(ri),lift[ri,ai],lim['exact_lift'])
        check('deterministic_physical/'+arm,not det['all_physical'][:,ai].all());check('deterministic_projection/'+arm,abs(det['correction'][:,ai]).max());check('deterministic_budget/'+arm,det['max_budget'][:,ai].max(),lim['relative_ligand_budget'])
    check('reference_paths',path.max(),lim['reference_endpoint']);check('reference_windows',windows.max(),lim['reference_endpoint']);check('reference_solver_difference',solver,lim['reference_solver_difference'])
    result.update(version=cfg['version'],complete=True,numerical_pass=all(c['passed'] for c in checks),checks=checks,projection=projection,reference_unique_source_count=len(refs),reference_comparison_count=comparison_count,reference_path_error_by_step=path.tolist(),reference_window_error_by_step=windows.tolist(),reference_solver_difference=solver,deterministic_lift_error=lift.tolist(),population_ids=source['ids'].tolist(),new_developmental_histories=0,replication='24 paired reused chemical preparations; one inherited prefix, three new continuations and one hash-reused baseline, no new developmental histories.')
    return result

def run(protocol,output):
    cfg=json.loads(Path(protocol).read_text());oldroot=Path(cfg['source']['root'])
    for name,pin in cfg['source']['hashes'].items():
        if sha(oldroot/name)!=pin:raise ValueError('Changed source '+name)
    validate(cfg);oldcfg=json.loads((oldroot/'registration.json').read_text())
    for key in ['parameters','ligand_parameters','cells','initial_cell','initial_ligand','omega','diffusivity','daughter_fractions','batches','fine_step','coarse_factor','division_time','noise_stop','duration','sample_interval','readout_window','readout_times']:
        if cfg[key]!=oldcfg[key]:raise ValueError('Changed inherited '+key)
    expected_settings={'geo_capacity':dict(transport='geometric',noise='capacity'),'geo_fixed':dict(transport='geometric',noise='unit'),'parent_capacity':dict(transport='parent_rate',noise='capacity'),'parent_fixed':dict(transport='parent_rate',noise='unit')}
    if cfg['arms']!=list(expected_settings) or cfg['arm_settings']!=expected_settings:raise ValueError('Changed registered factorial settings')
    preflight=json.loads((REPO/cfg['operator_preflight']['receipt']).read_text())
    if not preflight['passed']:raise ValueError('Operator preflight failed')
    for path,pin in preflight['input_hashes'].items():
        if sha(REPO/path)!=pin:raise ValueError('Changed operator input '+path)
    geometry=geometry_receipt(cfg)
    if max(max(g['cfl']) for g in geometry.values())>cfg['limits']['local_cfl']:raise ValueError('Declared positivity CFL fails')
    root=Path(output);root.mkdir(parents=True,exist_ok=False);shutil.copyfile(protocol,root/'registration.json')
    names=['embryo/division_mechanism.py','embryo/division_transport_control.py','benchmarks/stage_response/division_mechanism.py','benchmarks/stage_response/division_mechanism_audit.py','tests/test_division_mechanism.py','tests/test_division_mechanism_audit.py','tests/test_division_transport_control.py','docs/division_mechanism_protocol.json','docs/division_mechanism.md','docs/division_mechanism_operator_preflight.json','benchmarks/stage_response/division_mechanism_preflight.py','benchmarks/stage_response/source_snapshot.py','benchmarks/stage_response/growing_profile_formation.py','benchmarks/stage_response/growing_local_formation_audit.py','embryo/growing_local_formation.py','embryo/growing_profile_formation.py','embryo/growing_local_transport.py','embryo/progenitor_formation.py','embryo/noise_formation.py','embryo/identity_state_map.py','embryo/tristable.py','benchmarks/stage_response/division_mechanism_plot.py']
    write_json(root/'sources.json',snapshot_sources([REPO/p for p in names],REPO,root/'source'));shutil.copyfile(REPO/'docs/division_mechanism_operator_preflight.json',root/'operator_preflight.json');write_json(root/'geometry.json',geometry)
    baseline=dict(np.load(oldroot/'arrays.npz',allow_pickle=False));oldinitial=dict(np.load(oldroot/'initial.npz',allow_pickle=False));source=extract_source(baseline,oldinitial);old_det=dict(np.load(oldroot/'deterministic.npz',allow_pickle=False));old_det_initial=dict(np.load(oldroot/'deterministic_initial.npz',allow_pickle=False));det_source=extract_source(old_det,old_det_initial);np.savez_compressed(root/'initial.npz',**source);np.savez_compressed(root/'deterministic_initial.npz',**det_source);refs,index=references(cfg);write_json(root/'reference_index.json',index);write_json(root/'references.json',refs)
    write_json(root/'environment.json',dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,workers=cfg['workers'],threads_per_worker=1));started=time.perf_counter();write_json(root/'progress.json',dict(phase='postdivision_stochastic',complete=False))
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        for job in as_completed([pool.submit(worker,cfg,str(root),i) for i in range(len(cfg['batches']))]):job.result()
        write_json(root/'progress.json',dict(phase='deterministic_continuations',complete=False,elapsed_seconds=time.perf_counter()-started));pool.submit(deterministic_worker,cfg,str(root)).result()
    data=merge(root,cfg);np.savez_compressed(root/'arrays.npz',**data);det=dict(np.load(root/'deterministic.npz',allow_pickle=False));result=summarize(cfg,source,data,det_source,det,baseline,old_det,refs,geometry);qualified=json.loads((oldroot/'result.json').read_text())['numerical_pass'] and json.loads((oldroot/'independent_audit.json').read_text())['qualified'];result['checks'].append(dict(name='qualified_source',value=float(not qualified),limit=0.,passed=bool(qualified)));result['numerical_pass'] &= bool(qualified)
    result.update(elapsed_seconds=time.perf_counter()-started,protocol_sha256=sha(root/'registration.json'),artifact_hashes={p.name:sha(p) for p in root.iterdir() if p.suffix in ['.json','.npz'] and 'progress' not in p.name});write_json(root/'result.json',result);write_json(root/'progress.json',dict(phase='complete_audit_pending',complete=False,elapsed_seconds=result['elapsed_seconds']));return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--protocol',default='docs/division_mechanism_protocol.json');p.add_argument('--output',required=True);a=p.parse_args();r=run(a.protocol,a.output);print(json.dumps(dict(numerical_pass=r['numerical_pass'],elapsed_seconds=r['elapsed_seconds'])))
