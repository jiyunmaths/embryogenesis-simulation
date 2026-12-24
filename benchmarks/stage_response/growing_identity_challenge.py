"""A bounded fresh-root formation, local instruction and division experiment."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
from functools import lru_cache
import hashlib,json,os,platform,shutil,time,traceback
from pathlib import Path

import numpy as np

from embryo import growing_identity_prefix as prefix
from embryo import growing_identity_challenge as kernel
from embryo.noise_formation import cell_terms,ligand_production
from embryo.progenitor_formation import production_bounds
from embryo.growing_local_transport import ring_geometry,cfl_number
from benchmarks.stage_response.growing_identity_challenge_readouts import prefix_observation,summarize
from benchmarks.stage_response.source_snapshot import snapshot_sources

REPO=Path(__file__).resolve().parents[2]
PROTOCOL='docs/growing_identity_challenge_protocol.json'
PRECHECK='docs/growing_identity_challenge_precheck.json'
METHOD='docs/growing_identity_challenge.md'


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def serial(value):
    if isinstance(value,np.ndarray):return value.tolist()
    if isinstance(value,np.generic):return value.item()
    if isinstance(value,dict):return {key:serial(v) for key,v in value.items()}
    if isinstance(value,(list,tuple)):return [serial(v) for v in value]
    return value


def write(path,value):
    path=Path(path);temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(serial(value),indent=2,allow_nan=False)+'\n');temporary.replace(path)


def load(path):
    with np.load(path,allow_pickle=False) as handle:return {name:handle[name] for name in handle.files}


def source_names(include_receipt=True,protocol=PROTOCOL,precheck=PRECHECK,method=METHOD):
    names=['embryo/growing_identity_prefix.py','embryo/growing_identity_challenge.py',
        'benchmarks/stage_response/growing_identity_challenge.py',
        'benchmarks/stage_response/growing_identity_challenge_readouts.py',
        'benchmarks/stage_response/growing_identity_challenge_audit.py',
        'benchmarks/stage_response/growing_identity_challenge_precheck.py',
        'benchmarks/stage_response/growing_identity_challenge_plot.py',
        'tests/test_growing_identity_prefix.py','tests/test_growing_identity_challenge.py',
        'tests/test_growing_identity_challenge_runner.py','tests/test_growing_identity_challenge_audit.py',
        'tests/test_growing_identity_challenge_integration.py','tests/test_growing_identity_challenge_workflow.py',
        protocol,method,
        'embryo/communication_formation.py','embryo/growing_local_transport.py',
        'embryo/fresh_identity_formation.py','embryo/identity_state_map.py',
        'embryo/progenitor_formation.py','embryo/formation_feedback_control.py',
        'embryo/noise_formation.py','embryo/identity_common_garden.py','embryo/tristable.py',
        'benchmarks/stage_response/communication_identity_audit.py',
        'benchmarks/stage_response/source_snapshot.py']
    return names+([precheck] if include_receipt else [])


def validate(cfg):
    prefix.validate(cfg);kernel.validate(cfg)
    if cfg['primary_solver'] not in cfg['solvers'] or cfg['workers']<1:
        raise ValueError('Declared primary solver and positive worker count required')
    expected=len(cfg['contexts'])*len(cfg['counts'])*len(cfg['cues'])*2*len(cfg['solvers'])*cfg['populations']
    if cfg['maximum_case_paths']!=expected or cfg['maximum_segments']!=3*expected:
        raise ValueError('Declared bounded path and segment counts differ')
    seeds=[b[name] for b in cfg['batches'] for name in ['noise_seed','bridge_seed','branch_seed','branch_bridge_seed']]
    if len(set(seeds))!=len(seeds):raise ValueError('All four registered stream families must be distinct')


def assert_frozen(root):
    root=Path(root)
    for name,pin in json.loads((root/'sources.json').read_text()).items():
        for base in (REPO,root/'source'):
            if sha(base/name)!=pin:raise ValueError('Frozen source changed: '+str(base/name))
    cfg=json.loads((root/'registration.json').read_text());protocol=cfg.get('registration_paths',{}).get('protocol',PROTOCOL)
    if sha(root/'registration.json')!=sha(root/'source'/protocol):
        raise ValueError('Registration differs from frozen source')


def check_row(name,value,limit=0.):
    value=float(value);return dict(name=name,value=value,limit=float(limit),passed=bool(np.isfinite(value) and value<=limit))


def prefix_worker(cfg,root,bi):
    root=Path(root);started=time.perf_counter()
    def progress(t):write(root/f'prefix-batch-{bi}-progress.json',dict(time=t,complete=False,seconds=time.perf_counter()-started))
    data=prefix.simulate(cfg,cfg['batches'][bi],progress)
    files={}
    for (context,count),values in data.items():
        name=f'prefix-{context}-{count}-batch-{bi}.npz';np.savez_compressed(root/name,**values);files[name]=sha(root/name)
    record=dict(batch=bi,ids=cfg['batches'][bi]['ids'],complete=True,time=100.,seconds=time.perf_counter()-started,files=files)
    write(root/f'prefix-batch-{bi}-progress.json',record);return record


def merge_prefix(cfg,root,context,count):
    result={}
    axes={name:3 for name in ['state','old_state','noise_amount','projection_amount','old_noise_amount','old_projection_amount','block_GN']}
    axes.update({name:2 for name in ['GNR_origin','F_origin','first_old_state','first_new_state','hits','correction','weighted_hits','weighted_correction','upper_hits','class_hits','class_correction']})
    axes.update(first_xi=1,last_xi=2,coarse_xi=1,temporal_bridge=1,branch_xi=1,branch_temporal_bridge=1)
    for bi in range(len(cfg['batches'])):
        values=load(Path(root)/f'prefix-{context}-{count}-batch-{bi}.npz')
        if not result:result=values;continue
        for name,value in values.items():
            field=name.split('_',1)[1] if name.startswith(('phase0_','phase1_')) else name
            axis=axes.get(field) if name.startswith(('phase0_','phase1_')) else 0 if name=='ids' else 3 if name=='window_GN' else None
            if axis is not None:result[name]=np.concatenate([result[name],value],axis=axis)
            elif field.startswith('max_'):result[name]=np.maximum(result[name],value)
            elif field=='all_physical':result[name]&=value
            elif not np.array_equal(result[name],value):raise ValueError('Inconsistent prefix metadata: '+name)
    if not np.array_equal(result['ids'],np.arange(cfg['populations'])):raise ValueError('Ordered all-preparation coverage required')
    return result


def expected_step(cfg,old,dt,xi,V,g,context,noise):
    """Vectorized Euler receipt reconstruction, distinct from the Numba loop."""
    old=np.asarray(old);n=len(V);shape=old.shape[:-1];x=old[...,:4*n].reshape(shape+(n,4));F=old[...,4*n:5*n]
    terms=cell_terms(cfg['parameters'],*[x[...,j] for j in range(4)],F)
    P=np.stack([terms[0],terms[2],terms[4]],-1);D=np.stack([terms[1],terms[3],terms[5]],-1)
    W=np.sqrt(dt*(P+D)/(cfg['omega']*V[:,None]))*xi
    W=np.where(np.asarray(noise)[...,None,None],W,0.)
    raw=x.copy();raw[...,:3]+=dt*(P-D)+W;raw[...,3]+=dt*terms[6]
    new=np.maximum(raw,0.);new[...,3]=np.minimum(new[...,3],1.)
    q=ligand_production(cfg['ligand_parameters'],x[...,1]);decay=cfg['ligand_parameters']['kdf']*F
    if context=='shared':flow=V*(np.sum(V*q,axis=-1,keepdims=True)/V.sum()-q)
    else:
        face=g*(np.roll(F,-1,axis=-1)-F);flow=face-np.roll(face,1,axis=-1)
    out=old.copy();out[...,:4*n]=new.reshape(shape+(4*n,));out[...,4*n:5*n]=F+dt*(q-decay+flow/V)
    out[...,5*n:7*n]+=dt*new[...,:2].reshape(shape+(2*n,))
    out[...,7*n:10*n]+=dt*(V[:,None]*P).reshape(shape+(3*n,))
    out[...,10*n:13*n]+=dt*(V[:,None]*D).reshape(shape+(3*n,))
    out[...,13*n:14*n]+=dt*V*q;out[...,14*n:15*n]+=dt*V*decay;out[...,15*n:16*n]+=dt*flow
    return out,V[:,None]*W,V[:,None]*(new[...,:3]-raw[...,:3])


def prefix_checks(cfg,data):
    lim=cfg['limits'];B=production_bounds(cfg['parameters']);context=str(data['context']);count=str(data['population']);gates=[]
    def add(name,value,key=None):gates.append(check_row(f'prefix/{context}/{count}/{name}',value,lim[key] if key else 0.))
    for phase in range(2):
        p=f'phase{phase}_';V=data[p+'capacities'];n=len(V);z=data[p+'state'];shape=z.shape[:-1]
        x=z[...,:4*n].reshape(shape+(n,4));P=z[...,7*n:10*n].reshape(shape+(n,3));D=z[...,10*n:13*n].reshape(shape+(n,3))
        G0=data[p+'GNR_origin'][:,None];F0=data[p+'F_origin'][:,None]
        residual=V[:,None]*x[...,:3]-G0-P+D-data[p+'noise_amount']-data[p+'projection_amount']
        scale=np.maximum.reduce([np.broadcast_to(abs(G0),P.shape),abs(P),abs(D),np.full_like(P,1e-300)])
        add(f'{phase}/gene_budget',abs(residual/scale).max(),'relative_gene_budget')
        FP=z[...,13*n:14*n];FD=z[...,14*n:15*n];T=z[...,15*n:16*n]
        residual=V*z[...,4*n:5*n]-F0-FP+FD-T
        scale=np.maximum.reduce([np.broadcast_to(abs(F0),FP.shape),abs(FP),abs(FD),np.full_like(FP,1e-300)])
        add(f'{phase}/ligand_budget',abs(residual/scale).max(),'relative_ligand_budget')
        add(f'{phase}/transport_sum',abs(T.sum(-1)).max(),'transport_sum')
        for field,key in [('max_gene_budget','relative_gene_budget'),('max_ligand_budget','relative_ligand_budget'),('max_transport_sum','transport_sum')]:add(f'{phase}/all_step/{field}',data[p+field].max(),key)
        add(f'{phase}/all_step_physical',not data[p+'all_physical'].all())
        add(f'{phase}/finite',not np.isfinite(z).all())
        add(f'{phase}/physical',max(0.,-float(z[...,:5*n].min()),float(x[...,3].max()-1)),'physical_box')
        add(f'{phase}/total_capacity',abs(V.sum()-cfg['cells']),'event_conservation')
        add(f'{phase}/noiseoff_root',max(float(abs((x[:,:,1]-cfg['initial_cell'])/B).max()),float(abs(z[:,:,1,...,4*n:5*n]-cfg['initial_ligand']).max()/cfg['initial_ligand'])),'noiseoff_root_motion')
        add(f'{phase}/noiseoff_amount',abs(data[p+'noise_amount'][:,:,1]).max())
        add(f'{phase}/noiseoff_projection',data[p+'hits'][:,1].max())
        if context=='shared':add(f'{phase}/shared_spread',np.ptp(z[...,4*n:5*n],axis=-1).max(),'shared_spread')
        duration=float(data[p+'times'][-1]-data[p+'times'][0]);geo=ring_geometry(V,cfg['diffusivity'])
        for ri,dt in enumerate(data['dt']):
            steps=data[p+'steps'][ri]
            add(f'{phase}/{ri}/projection_hits',(data[p+'hits'][ri]/(steps*n)).max(),'projection_hit_fraction')
            add(f'{phase}/{ri}/projection_rate',(data[p+'correction'][ri]/(duration*n*B)).max(),'normalized_projection_rate')
            add(f'{phase}/{ri}/capacity_projection_hits',(data[p+'weighted_hits'][ri]/(steps*V.sum())).max(),'projection_hit_fraction')
            add(f'{phase}/{ri}/capacity_projection_rate',(data[p+'weighted_correction'][ri]/(duration*V.sum()*B)).max(),'normalized_projection_rate')
            for vi,nclass in enumerate(data[p+'class_counts']):
                add(f'{phase}/{ri}/{vi}/class_hits',(data[p+'class_hits'][ri,:,:,vi]/(steps*nclass)).max(),'projection_hit_fraction')
                add(f'{phase}/{ri}/{vi}/class_rate',(data[p+'class_correction'][ri,:,:,vi]/(duration*nclass*B)).max(),'normalized_projection_rate')
            add(f'{phase}/{ri}/CFL',cfl_number(V,geo['edge_conductances'],dt,cfg['ligand_parameters']['kdf']),'local_cfl')
            old=data[p+'old_state'][ri,1:];xi=data[p+'last_xi'][ri,1:,None]
            expected,W,C=expected_step(cfg,old,dt,xi,V,geo['edge_conductances'],context,np.array([True,False])[None,:,None])
            add(f'{phase}/{ri}/sample_update',abs(expected-z[ri,1:]).max(),'independent_sample_update')
            add(f'{phase}/{ri}/sample_noise',abs(W-(data[p+'noise_amount'][ri,1:]-data[p+'old_noise_amount'][ri,1:])).max(),'independent_sample_update')
            add(f'{phase}/{ri}/sample_projection',abs(C-(data[p+'projection_amount'][ri,1:]-data[p+'old_projection_amount'][ri,1:])).max(),'independent_sample_update')
    before=data['phase0_state'][:,-1];after=data['phase1_state'][:,0]
    for ri in range(2):
      for ci in range(2):
       for pi in range(cfg['populations']):
        source={name:data['phase0_'+name].copy() for name in ['capacities','ancestor','path','parent_index','generation']}
        source.update({name:data['phase0_'+name][ri,ci,pi] for name in ['GNR_origin','F_origin']})
        source.update({name:data['phase0_'+name][ri,-1,ci,pi] for name in ['noise_amount','projection_amount']})
        expected,meta=kernel.divide_concentrations(cfg,before[ri,ci,pi],source) if count=='growing' else (before[ri,ci,pi],source)
        add(f'birth/{ri}/{ci}/{pi}/state',not np.array_equal(expected,after[ri,ci,pi]))
    n=len(data['phase1_capacities']);times=data['phase1_times'];z=data['phase1_state']
    for wi,t in enumerate(cfg['prefix_readout_times']):
        hi=round((t-times[0])/cfg['sample_interval']);lo=hi-round(cfg['readout_window']/cfg['sample_interval'])
        window=((z[:,hi,...,5*n:7*n]-z[:,lo,...,5*n:7*n])/cfg['readout_window']).reshape(data['window_GN'][:,wi].shape)
        add(f'window/{wi}',abs(window-data['window_GN'][:,wi]).max(),'window_reconstruction')
    obs=prefix_observation(cfg,data);V=data['phase1_capacities'];fractions=(obs['capacities']/V.sum()).mean(-2)
    add('paired_capacity_band',abs(fractions[0]-fractions[1]).max(),'fine_coarse_band_fraction')
    mean=((data['window_GN']/B[:2])*V[:,None]).sum(-2).mean(-2)/V.sum()
    add('paired_mean_GN',abs(mean[0]-mean[1]).max(),'fine_coarse_mean_GN')
    add('paired_opposing_fraction',abs(obs['opposing'][0].mean(-1)-obs['opposing'][1].mean(-1)).max(),'retained_fraction_step_difference')
    initial=data['phase0_state'][:,0];n=cfg['cells']
    add('initial_GNRE',not np.array_equal(initial[...,:4*n].reshape(initial.shape[:-1]+(n,4)),np.broadcast_to(cfg['initial_cell'],initial.shape[:-1]+(n,4))))
    add('initial_F',not np.array_equal(initial[...,4*n:5*n],np.full(initial.shape[:-1]+(n,),cfg['initial_ligand'])))
    return gates


def reference_worker(cfg,root,context,count,solver):
    values,diag=kernel.prefix_reference(cfg,context,count,solver)
    name=f'reference-{context}-{count}-{solver}.npz';np.savez_compressed(Path(root)/name,**values)
    return dict(context=context,population=count,solver=solver,file=name,sha256=sha(Path(root)/name),**diag)


def deterministic_worker(cfg,root):
    small=dict(cfg,populations=1,batches=[dict(cfg['batches'][0],ids=[0])]);wave=1+.2*(-1.)**np.arange(cfg['cells'])
    override=dict(x=(np.asarray(cfg['initial_cell'])[None,:]*wave[:,None])[None],
        shared_F=np.full((1,cfg['cells']),cfg['initial_ligand']),local_F=cfg['initial_ligand']*wave[None])
    values=prefix.simulate(small,small['batches'][0],initial_override=override,noise=False)
    for (context,count),data in values.items():np.savez_compressed(Path(root)/f'deterministic-{context}-{count}.npz',**data)
    return True


def reference_checks(cfg,root):
    out=[];B=production_bounds(cfg['parameters']);lim=cfg['limits']
    for context in cfg['contexts']:
     for count in cfg['counts']:
        det=load(Path(root)/f'deterministic-{context}-{count}.npz');refs={solver:load(Path(root)/f'reference-{context}-{count}-{solver}.npz') for solver in cfg['solvers']}
        n=len(det['phase1_capacities']);scale=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
        for solver,ref in refs.items():
          for ri in range(2):
            endpoint=det['phase1_state'][ri,-1,0,0,:5*n]
            out.append(check_row(f'reference/{context}/{count}/{solver}/{ri}/endpoint',abs((endpoint-ref['checkpoint_state'][:5*n])/scale).max(),lim['reference_endpoint']))
        a,b=refs.values()
        out.append(check_row(f'reference/{context}/{count}/solver',abs((a['checkpoint_state'][:5*n]-b['checkpoint_state'][:5*n])/scale).max(),lim['reference_solver_difference']))
    return out


def case_key(context,count,ri,pi,cue,solver):return f'{context}-{count}-r{ri}-p{pi:02d}-{cue}-{solver}'


@lru_cache(maxsize=1)
def cached_prefix(path):
    # Each worker processes ordered arms, so one immutable cached prefix avoids
    # decompression for each of its adaptive cases without accumulating arms.
    return load(path)


def case_worker(cfg,root,task):
    root=Path(root);context,count,ri,pi,cue,solver=[task[k] for k in ['context','population','source_clock','pi','cue','solver']]
    source=prefix.checkpoint(cached_prefix(str(root/f'prefix-{context}-{count}.npz')),ri,pi)
    started=time.perf_counter();values,diag=kernel.solve_case(cfg,source,task,probe=(pi==0 and ri==0))
    filename='cases/'+task['key']+'.npz';np.savez_compressed(root/filename,**values)
    return dict(task,file=filename,sha256=sha(root/filename),seconds=time.perf_counter()-started,**diag)


def suffix_checks(cfg,cases,prefixes=None):
    gates=[];lim=cfg['limits'];B=production_bounds(cfg['parameters'])
    for key,data in cases.items():
        label=case_key(*key);context,count,ri,pi,cue,solver=key
        other=cases[(context,count,ri,pi,cue,'Radau')] if solver=='BDF' else None
        if prefixes is not None:
            source=prefix.checkpoint(prefixes[(context,count)],ri,pi)
            for field in ['state','accepted_state','GN90','GN100']:
                gates.append(check_row(f'{label}/checkpoint/{field}',not np.array_equal(data['checkpoint_'+field],source[field]),lim['checkpoint_equality']))
        for phase in range(3):
            p=f'phase{phase}_'
            meta={name[len(p):]:value for name,value in data.items() if name.startswith(p) and name[len(p):] in set(kernel.META_KEYS)|set(kernel.AMOUNT_META_KEYS)|{'challenge_parent_index'}}
            n=len(meta['capacities']);V=meta['capacities']
            for kind in ['state','internal_state']:
                z=data[p+kind];gene,ligand=kernel.balance_residuals(z,meta)
                P=z[...,7*n:10*n].reshape(-1,n,3);D=z[...,10*n:13*n].reshape(-1,n,3)
                gs=np.maximum.reduce([np.broadcast_to(abs(meta['GNR_origin']),P.shape),abs(P),abs(D),np.full_like(P,1e-300)])
                fs=np.maximum.reduce([np.broadcast_to(abs(meta['F_origin']),z[...,13*n:14*n].shape),abs(z[...,13*n:14*n]),abs(z[...,14*n:15*n]),np.full_like(z[...,13*n:14*n],1e-300)])
                gates.extend([check_row(f'{label}/{phase}/{kind}/gene_budget',abs(gene/gs).max(),lim['relative_gene_budget']),
                    check_row(f'{label}/{phase}/{kind}/ligand_budget',abs(ligand/fs).max(),lim['relative_ligand_budget']),
                    check_row(f'{label}/{phase}/{kind}/transport',abs(z[...,15*n:16*n].sum(-1)).max(),lim['transport_sum'])])
            if solver=='BDF':
                scale=np.r_[np.tile(B,n),np.full(n,cfg['initial_ligand'])]
                gates.append(check_row(f'{label}/{phase}/solver_path',abs((data[p+'state'][:,:5*n]-other[p+'state'][:,:5*n])/scale).max(),lim['solver_path']))
        for wi in range(3):
            p=f'w{wi}_';phase=int(data[p+'phase_index']);n=len(data[p+'capacities']);times=data[f'phase{phase}_times'];z=data[f'phase{phase}_state'];time=float(data[p+'time'])
            hi=round(time-times[0]);lo=hi-round(cfg['readout_window'])
            expected=((z[hi,5*n:7*n]-z[lo,5*n:7*n])/cfg['readout_window']).reshape(n,2)
            gates.append(check_row(f'{label}/{wi}/window',abs(expected-data[p+'GN']).max(),lim['window_reconstruction']))
            if solver=='BDF':gates.append(check_row(f'{label}/{wi}/solver_window',abs((data[p+'GN']-other[p+'GN'])/B[:2]).max(),lim['solver_window']))
    return gates


class SavedCases:
    """Load at most one current path and its paired numerical alternative."""
    def __init__(self,root,receipts):
        self.root=Path(root);self.paths={(r['context'],r['population'],r['source_clock'],r['pi'],r['cue'],r['solver']):r['file'] for r in receipts}
    def __getitem__(self,key):return load(self.root/self.paths[key])
    def items(self):
        for key in self.paths:yield key,self[key]
    def observations(self):
        out={}
        for key,path in self.paths.items():
            with np.load(self.root/path,allow_pickle=False) as handle:
                out[key]={name:handle[name] for name in handle.files if name.startswith('w') or name in ['context','population','target_parent']}
        return out


def produce(cfg,root,progress=None):
    """Registered root already exists and is source-frozen before integration."""
    validate(cfg);root=Path(root);started=time.perf_counter();records=[];references=[]
    (root/'cases').mkdir(exist_ok=False)
    np.savez_compressed(root/'initial0.npz',ids=np.arange(cfg['populations']),
        GNRE=np.broadcast_to(cfg['initial_cell'],(cfg['populations'],cfg['cells'],4)),
        F=np.full((cfg['populations'],cfg['cells']),cfg['initial_ligand']),capacities=np.ones(cfg['cells']))
    def notify(phase,completed,total):
        state=dict(phase=phase,completed=completed,total=total,complete=False,elapsed_seconds=time.perf_counter()-started)
        write(root/'progress.json',state)
        if progress:progress(state)
    with ProcessPoolExecutor(max_workers=cfg['workers'],mp_context=get_context('spawn')) as pool:
        jobs=[pool.submit(prefix_worker,cfg,str(root),bi) for bi in range(len(cfg['batches']))]
        for future in as_completed(jobs):records.append(future.result());notify('prefix_batches',len(records),len(jobs))
        jobs=[pool.submit(reference_worker,cfg,str(root),context,count,solver) for context in cfg['contexts'] for count in cfg['counts'] for solver in cfg['solvers']]
        jobs.append(pool.submit(deterministic_worker,cfg,str(root)))
        for future in as_completed(jobs):
            row=future.result()
            if isinstance(row,dict):references.append(row)
        write(root/'reference_index.json',references)
        prefixes={(context,count):merge_prefix(cfg,root,context,count) for context in cfg['contexts'] for count in cfg['counts']}
        gates=[];targets={}
        for (context,count),data in prefixes.items():
            np.savez_compressed(root/f'prefix-{context}-{count}.npz',**data);gates.extend(prefix_checks(cfg,data))
            targets[(context,count)]=prefix_observation(cfg,data)['targets']
        gates.extend(reference_checks(cfg,root))
        np.savez_compressed(root/'targets100.npz',**{f'{context}-{count}':v for (context,count),v in targets.items()})
        write(root/'prefix_qualification.json',dict(complete=True,numerical_pass=all(g['passed'] for g in gates),checks=gates,targets_selected_using='Only both90/100windows in both source clocks; no future selection.'))
        if not all(g['passed'] for g in gates):
            result=dict(complete=False,numerical_pass=False,checks=gates,prefix_batches=records,reference_count=len(references),suffix_cases=0,stopped='Prefix numerical gates failed; no suffix interpretation or rescue.')
            write(root/'result.json',result);return result
        tasks=[]
        for context in cfg['contexts']:
         for count in cfg['counts']:
          for ri in range(2):
           for pi in range(cfg['populations']):
            for cue in cfg['cues']:
             for solver in cfg['solvers']:
              tasks.append(dict(context=context,population=count,source_clock=ri,pi=pi,cue=cue,solver=solver,
                target_parent=int(targets[(context,count)][pi]),key=case_key(context,count,ri,pi,cue,solver)))
        if len(tasks)!=cfg['maximum_case_paths']:raise ValueError('Bounded task coverage differs')
        write(root/'tasks.json',tasks);receipts=[]
        jobs=[pool.submit(case_worker,cfg,str(root),task) for task in tasks]
        for future in as_completed(jobs):receipts.append(future.result());notify('adaptive_cases',len(receipts),len(tasks))
    write(root/'case_index.json',receipts)
    cases=SavedCases(root,receipts)
    gates.extend(suffix_checks(cfg,cases,prefixes));observations=summarize(cfg,prefixes,cases.observations())
    gates.append(check_row('target_response_disagreements',len(observations['target_response_disagreements']),cfg['limits']['target_decision_disagreements']))
    gates.append(check_row('paired_effect_decision_disagreements',observations['paired_effect_decision_disagreements'],cfg['limits']['paired_effect_decision_disagreements']))
    result=dict(version=cfg['version'],complete=True,numerical_pass=all(g['passed'] for g in gates),checks=gates,
        prefix_batches=records,reference_count=len(references),suffix_cases=len(receipts),segments=sum(len(r['segments']) for r in receipts),
        preparations=cfg['populations'],new_independent_preparations=cfg['populations'] if cfg.get('cohort',{}).get('kind')=='independent' else 0,new_developmental_histories=0,
        elapsed_seconds=time.perf_counter()-started,**observations)
    write(root/'result.json',result)
    write(root/'progress.json',dict(phase='producer_complete',completed=len(receipts),total=len(tasks),complete=True,
        numerical_pass=result['numerical_pass'],independently_qualified=False,elapsed_seconds=time.perf_counter()-started))
    return result


def run(protocol,root):
    protocol,root=Path(protocol),Path(root);cfg=json.loads(protocol.read_text());validate(cfg)
    paths=cfg.get('registration_paths',dict(protocol=PROTOCOL,precheck=PRECHECK,method=METHOD))
    if set(paths)!=set(['protocol','precheck','method']):raise ValueError('All three actual registration paths must be declared')
    if protocol.resolve()!=(REPO/paths['protocol']).resolve():raise ValueError('Actual protocol path differs from registration_paths')
    precheck=json.loads((REPO/paths['precheck']).read_text())
    if not precheck['passed'] or precheck['protocol_sha256']!=sha(protocol):raise ValueError('Passing exact-protocol source-only receipt required')
    for name,pin in precheck['scientific_source_hashes'].items():
        if sha(REPO/name)!=pin:raise ValueError('Source changed after precheck: '+name)
    for group,reference in cfg['references'].items():
        for name,pin in reference['hashes'].items():
            if sha(Path(reference['root'])/name)!=pin:raise ValueError('Pinned parent changed: '+group+'/'+name)
    root.mkdir(parents=True,exist_ok=False);shutil.copyfile(protocol,root/'registration.json');shutil.copyfile(REPO/paths['precheck'],root/'precheck.json')
    write(root/'sources.json',snapshot_sources([REPO/name for name in source_names(**paths)],REPO,root/'source'))
    import scipy,numba
    write(root/'provenance.json',dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__,
        platform=platform.platform(),workers=cfg['workers'],threads={k:os.environ.get(k) for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']},
        start='Identical unprimed model root at0; no parent endpoint loaded.',
        new_independent_preparations=cfg['populations'] if cfg.get('cohort',{}).get('kind')=='independent' else 0,
        cohort=cfg.get('cohort',dict(kind='reused_maternal')),new_developmental_histories=0))
    assert_frozen(root)
    try:result=produce(cfg,root);assert_frozen(root)
    except Exception as error:
        write(root/'failure.json',dict(error=repr(error),traceback=traceback.format_exc()))
        result=dict(complete=False,numerical_pass=False,error=repr(error));write(root/'result.json',result)
        raise
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--protocol',default=str(REPO/PROTOCOL));parser.add_argument('--output',required=True)
    args=parser.parse_args();print(json.dumps(run(args.protocol,args.output)))
