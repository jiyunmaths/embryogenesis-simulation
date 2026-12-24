"""Bounded production stage for matched communication formation controls.

Registration, source freezing and parent inventory protection are owned by the
combined study launcher. This module only writes ROOT/formation. Shared-pool
physical trajectories are recomputed as a numerical implementation anchor;
scientific shared readouts always use the immutable qualified parent arrays.
"""
from __future__ import annotations

import hashlib
import json
import time
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import csc_matrix

from embryo.communication_formation import CONTEXTS,simulate,validate
from embryo.progenitor_formation import production_bounds
from embryo.noise_formation import ligand_production
from embryo.tristable import TristableCircuit,_hill_derivative
from benchmarks.stage_response.communication_formation_readouts import checks,observe,paired


OWNED_SOURCES = ['embryo/communication_formation.py',
    'benchmarks/stage_response/communication_formation.py',
    'benchmarks/stage_response/communication_formation_readouts.py',
    'tests/test_communication_formation.py','tests/test_communication_formation_readouts.py']


def clean(value):
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,np.generic):return clean(value.item())
    if isinstance(value,dict):return {key:clean(item) for key,item in value.items()}
    if isinstance(value,(list,tuple)):return [clean(item) for item in value]
    if isinstance(value,float) and not np.isfinite(value):return None
    return value


def sha(path):
    digest=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):digest.update(block)
    return digest.hexdigest()


def write(path,value):
    path=Path(path);temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(clean(value),indent=2,allow_nan=False)+'\n');temporary.replace(path)


def load(path):
    with np.load(path,allow_pickle=False) as values:return dict(values)


def worker(cfg,stage,context,bi):
    stage=Path(stage);started=time.perf_counter()
    progress=stage/f'{context}-batch-{bi}-progress.json'
    def report(t):write(progress,dict(context=context,batch=bi,time=t,complete=False,elapsed_seconds=time.perf_counter()-started))
    data=simulate(cfg,cfg['batches'][bi],context,report)
    path=stage/f'{context}-batch-{bi}.npz';np.savez_compressed(path,**data)
    result=dict(context=context,batch=bi,ids=cfg['batches'][bi]['ids'],complete=True,
        time=cfg['duration'],elapsed_seconds=time.perf_counter()-started,sha256=sha(path))
    write(progress,result)
    return result


def merge(stage,cfg,context):
    """Batch IDs are contiguous, but shape/axis contracts remain explicit."""
    axes={name:3 for name in ['state','ligand','block_GN','integral_GN','production','degradation',
        'window_GN','old_state','old_ligand','gene_production','gene_degradation','gene_noise',
        'gene_projection','cell_ligand_production','cell_ligand_degradation','cell_transport',
        'sample_old_state','sample_old_ligand']}
    axes.update(last_xi=2,last_bridge=1,sample_last_xi=2,sample_last_bridge=1,
        hits=2,correction=2,upper_hits=2,initial_total=1,final_state=2,final_ligand=2,
        final_production=2,final_degradation=2,ids=0)
    result={}
    for bi in range(len(cfg['batches'])):
        values=load(Path(stage)/f'{context}-batch-{bi}.npz')
        if not result:result=values;continue
        for name,value in values.items():
            if name in axes:result[name]=np.concatenate([result[name],value],axis=axes[name])
            elif name.startswith('max_'):result[name]=np.maximum(result[name],value)
            elif name=='all_physical':result[name]=result[name]&value
            elif not np.array_equal(result[name],value):raise ValueError('Inconsistent formation metadata '+name)
    if not np.array_equal(result['ids'],np.arange(cfg['populations'])):
        raise ValueError('Registered batches must cover every preparation exactly once in order')
    return result


def anchor_checks(cfg,actual,parent,limits):
    """All samples and both noise conditions; no endpoint-only acceptance."""
    out=[];B=production_bounds(cfg['parameters'])
    def check(name,value,limit=0.):
        value=float(value);out.append(dict(name=name,value=value,limit=float(limit),
            passed=bool(np.isfinite(value) and value<=limit)))
    for name in ['times','ids','dt','conditions','capacities','initial_total','last_xi','last_bridge','last_noise_on']:
        check('shared_anchor/exact/'+name,not np.array_equal(actual[name],parent[name]))
    for name in ['state','old_state','final_state']:
        check('shared_anchor/'+name,abs((actual[name]-parent[name])/B).max(),limits.get('shared_anchor_state',1e-6))
    for name in ['window_GN','block_GN','integral_GN']:
        scale=B[:2] if name!='integral_GN' else B[:2]*max(1.,cfg['duration'])
        check('shared_anchor/'+name,abs((actual[name]-parent[name])/scale).max(),limits.get('shared_anchor_window',1e-6))
    for name in ['ligand','old_ligand','final_ligand']:
        check('shared_anchor/'+name,abs(actual[name]-parent[name]).max(),limits.get('shared_anchor_state',1e-6))
    for name in ['production','degradation','final_production','final_degradation']:
        scale=np.maximum(abs(parent[name]),cfg['cells']*cfg['initial_ligand'])
        check('shared_anchor/'+name,abs((actual[name]-parent[name])/scale).max(),limits.get('shared_anchor_counter',1e-8))
    parent_obs=observe(cfg,parent);actual_obs=observe(cfg,actual)
    check('shared_anchor/bands',np.count_nonzero(parent_obs['codes']!=actual_obs['codes']))
    check('shared_anchor/retained',np.count_nonzero(parent_obs['retained']!=actual_obs['retained']))
    return out


def homogeneous_reference(cfg,context,method):
    """Adaptive reference independent of the compiled EM rate implementation.

    Homogeneity makes the endogenous three contexts identical, but fixed S0
    remains a distinct reception rule. This symmetry reduction validates only
    noise-off trajectories; it supplies no evidence for noisy path convergence.
    """
    if context not in CONTEXTS or method not in ['BDF','Radau']:
        raise ValueError('Declared context and adaptive reference solver required')
    p,l=cfg['parameters'],cfg['ligand_parameters'];n=cfg['cells']
    circuit=TristableCircuit(p,cfg['common_signal'])
    y0=np.r_[cfg['initial_cell'],cfg['initial_ligand'],np.zeros(4)]
    def rhs(t,y):
        S=cfg['common_signal'] if context=='common' else y[4]
        q=ligand_production(l,y[1])
        return np.r_[circuit.rhs(y[:4],S),q-l['kdf']*y[4],y[:2],n*q,n*l['kdf']*y[4]]
    def jac(t,y):
        S=cfg['common_signal'] if context=='common' else y[4]
        J=np.zeros((9,9));J[:4,:4]=circuit.jacobian(y[:4],S)
        if context!='common':J[:4,4]=circuit.signal_derivative(y[:4],S)
        qprime=l['vsf']*_hill_derivative(y[1],l['Kaf'],l['z'])
        J[4,1]=qprime;J[4,4]=-l['kdf'];J[5,0]=J[6,1]=1.
        J[7,1]=n*qprime;J[8,4]=n*l['kdf']
        return csc_matrix(J)
    times=np.arange(round(cfg['duration']/cfg['sample_interval'])+1)*cfg['sample_interval']
    sol=solve_ivp(rhs,(0.,cfg['duration']),y0,method=method,jac=jac,
        rtol=1e-11,atol=1e-13,t_eval=times)
    if not sol.success or sol.t[-1]!=cfg['duration']:raise RuntimeError(sol.message)
    probe=np.unique([0,len(times)//2,len(times)-1])
    return dict(times=sol.t,state=sol.y.T,method=np.array(method),context=np.array(context),
        probe_times=sol.t[probe],probe_states=sol.y.T[probe],
        probe_rhs=np.stack([rhs(t,y) for t,y in zip(sol.t[probe],sol.y.T[probe])]),
        probe_jacobian=np.stack([jac(t,y).toarray() for t,y in zip(sol.t[probe],sol.y.T[probe])]),
        nfev=np.array(sol.nfev),njev=np.array(sol.njev),nlu=np.array(sol.nlu),
        initial_total=np.array(n*cfg['initial_ligand']))


def reference_checks(cfg,data,references,context,limits):
    out=[];B=production_bounds(cfg['parameters'])
    def check(name,value,limit=0.):
        value=float(value);out.append(dict(name=f'reference/{context}/{name}',value=value,
            limit=float(limit),passed=bool(np.isfinite(value) and value<=limit)))
    for method,ref in references.items():
        check(method+'/clock',not np.array_equal(ref['times'],data['times']))
        for ri in range(2):
            check(f'{method}/state/{ri}',abs((data['state'][ri,:,1]-ref['state'][:,None,None,:4])/B).max(),limits.get('deterministic_reference',1e-5))
            check(f'{method}/ligand/{ri}',abs(data['ligand'][ri,:,1]-ref['state'][:,None,None,4]).max(),limits.get('deterministic_reference',1e-5))
            check(f'{method}/production/{ri}',abs(data['production'][ri,:,1]-ref['state'][:,None,7]).max(),limits.get('deterministic_reference',1e-5))
            check(f'{method}/degradation/{ri}',abs(data['degradation'][ri,:,1]-ref['state'][:,None,8]).max(),limits.get('deterministic_reference',1e-5))
            for wi,timepoint in enumerate(cfg['readout_times']):
                hi=round(timepoint/cfg['sample_interval']);lo=round((timepoint-cfg['readout_window'])/cfg['sample_interval'])
                W=(ref['state'][hi,5:7]-ref['state'][lo,5:7])/cfg['readout_window']
                check(f'{method}/window/{ri}/{wi}',abs((data['window_GN'][ri,wi,1]-W)/B[:2]).max(),limits.get('deterministic_reference',1e-5))
    scale=np.r_[B,max(cfg['initial_ligand'],1e-12),B[:2]*max(cfg['duration'],1.),np.full(2,max(cfg['cells']*cfg['initial_ligand']*cfg['duration'],1.))]
    check('BDF_Radau',abs((references['BDF']['state']-references['Radau']['state'])/scale).max(),limits.get('deterministic_solver',1e-6))
    return out


def produce_stage(cfg,root,progress=None):
    """Run a frozen flat formation config, never overwriting an existing stage.

    The caller must freeze sources and registration first. Exactly four shared
    anchor batches precede new-context runs. Failures are preserved; no timestep,
    amplitude, seed or context is substituted after a failed numerical gate.
    """
    validate(cfg);root=Path(root);stage=root/'formation'
    if stage.exists():raise FileExistsError(stage)
    stage.mkdir(parents=True)
    started=time.perf_counter();workers=min(int(cfg['workers']),len(cfg['batches']))
    reference=cfg['references']['fresh'];parent_path=Path(reference['root'])/'formation.npz'
    pins=reference['hashes']
    if 'formation.npz' not in pins or sha(parent_path)!=pins['formation.npz']:
        raise ValueError('Immutable complete parent formation hash required')
    parent=load(parent_path);limits=cfg['formation_limits']
    records=[]
    def run_contexts(contexts):
        tasks=[(context,bi) for context in contexts for bi in range(len(cfg['batches']))]
        with ProcessPoolExecutor(max_workers=workers,mp_context=get_context('spawn')) as pool:
            pending={pool.submit(worker,cfg,str(stage),context,bi):(context,bi) for context,bi in tasks}
            for future in as_completed(pending):
                row=future.result();records.append(row)
                write(stage/'status.json',dict(complete=False,completed_batches=len(records),
                    total_batches=len(CONTEXTS)*len(cfg['batches']),elapsed_seconds=time.perf_counter()-started,last=row))
                if progress:progress(dict(stage='formation',completed_batches=len(records),total_batches=len(CONTEXTS)*len(cfg['batches'])))
    run_contexts(['shared'])
    anchor=merge(stage,cfg,'shared');np.savez_compressed(stage/'shared.npz',**anchor)
    gates=anchor_checks(cfg,anchor,parent,limits)+checks(cfg,anchor,'shared',limits)
    anchor_receipt=dict(complete=True,passed=all(row['passed'] for row in gates),checks=gates,
        parent_sha256=sha(parent_path),recomputed_sha256=sha(stage/'shared.npz'),
        interpretation='Implementation anchor only; parent shared arrays remain the scientific source.')
    write(stage/'anchor.json',anchor_receipt)
    if not anchor_receipt['passed']:
        write(stage/'result.json',dict(complete=False,numerical_pass=False,stage='anchor',checks=gates))
        raise RuntimeError('Shared implementation anchor failed before new outcomes')
    del anchor
    run_contexts(CONTEXTS[1:])
    data={'shared':parent}
    for context in CONTEXTS[1:]:
        values=merge(stage,cfg,context);np.savez_compressed(stage/f'{context}.npz',**values)
        gates.extend([dict(row,context=context) for row in checks(cfg,values,context,limits)])
        data[context]=values
    reference_files={}
    for context in CONTEXTS:
        references={}
        for method in ['BDF','Radau']:
            values=homogeneous_reference(cfg,context,method)
            filename=f'reference-{context}-{method}.npz'
            np.savez_compressed(stage/filename,**values);references[method]=values
            reference_files[filename]=sha(stage/filename)
        gates.extend(reference_checks(cfg,data[context],references,context,limits))
    passed=all(row['passed'] for row in gates)
    result=dict(complete=True,numerical_pass=passed,checks=gates,batches=records,
        seconds=time.perf_counter()-started,preparations=cfg['populations'],
        new_independent_preparations=0,source='fresh-identity-v1 matched raw Brownian streams',
        shared_scientific_source=dict(path=str(parent_path),sha256=sha(parent_path)),
        anchor=dict(path='anchor.json',sha256=sha(stage/'anchor.json')),reference_files=reference_files)
    if passed:
        observations={context:observe(cfg,values) for context,values in data.items()}
        result['observations']=observations
        result.update(paired(cfg,observations))
        value=result['paired_effect_decision_disagreements']
        limit=limits.get('paired_effect_decision_disagreements',0)
        gate=dict(name='paired_effect_decision_disagreements',value=value,limit=limit,passed=value<=limit)
        gates.append(gate);passed=passed and gate['passed'];result['numerical_pass']=passed
    write(stage/'result.json',result)
    write(stage/'status.json',dict(complete=True,numerical_pass=passed,
        completed_batches=len(records),total_batches=len(CONTEXTS)*len(cfg['batches']),
        elapsed_seconds=time.perf_counter()-started))
    return result
