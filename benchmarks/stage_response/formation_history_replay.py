"""Bounded synchronous donor/receiver formation stage for frozen protocols."""
from __future__ import annotations

import time
from concurrent.futures import ProcessPoolExecutor,as_completed
from multiprocessing import get_context
from pathlib import Path

import numpy as np

from embryo.formation_history_replay import ROLES,simulate,validate
from benchmarks.stage_response.communication_formation import (sha,write,load,
    anchor_checks,reference_checks)
from benchmarks.stage_response.communication_formation_readouts import checks
from benchmarks.stage_response.formation_history_replay_readouts import summarize


OWNED_SOURCES=['embryo/formation_history_replay.py',
    'benchmarks/stage_response/formation_history_replay.py',
    'benchmarks/stage_response/formation_history_replay_readouts.py',
    'tests/test_formation_history_replay.py','tests/test_formation_history_replay_readouts.py']


def worker(cfg,stage,bi):
    stage=Path(stage);started=time.perf_counter();batch=cfg['batches'][bi]
    def progress(t):write(stage/f'batch-{bi}-progress.json',dict(batch=bi,time=t,complete=False,seconds=time.perf_counter()-started))
    outputs=simulate(cfg,batch,progress);files={}
    for role,data in outputs.items():
        filename=f'{role}-batch-{bi}.npz';np.savez_compressed(stage/filename,**data);files[filename]=sha(stage/filename)
    receipt=dict(batch=bi,ids=batch['ids'],complete=True,time=cfg['duration'],seconds=time.perf_counter()-started,files=files)
    write(stage/f'batch-{bi}-progress.json',receipt)
    return receipt


def merge(stage,cfg,role):
    axes={name:3 for name in ['state','ligand','block_GN','integral_GN','production','degradation',
        'window_GN','old_state','old_ligand','old_signal','gene_production','gene_degradation','gene_noise',
        'gene_projection','cell_ligand_production','cell_ligand_degradation','cell_transport',
        'sample_old_state','sample_old_ligand','sample_old_signal']}
    axes.update(last_xi=2,last_bridge=1,sample_last_xi=2,sample_last_bridge=1,
        hits=2,correction=2,upper_hits=2,initial_total=1,final_state=2,final_ligand=2,
        final_production=2,final_degradation=2,ids=0,donor_ids=0,pair_ids=0)
    result={}
    for bi in range(len(cfg['batches'])):
        values=load(Path(stage)/f'{role}-batch-{bi}.npz')
        if not result:result=values;continue
        for name,value in values.items():
            if name in axes:result[name]=np.concatenate([result[name],value],axis=axes[name])
            elif name.startswith('max_'):result[name]=np.maximum(result[name],value)
            elif name=='all_physical':result[name]=result[name]&value
            elif not np.array_equal(result[name],value):raise ValueError('Inconsistent replay metadata '+name)
    if not np.array_equal(result['ids'],np.arange(cfg['populations'])):raise ValueError('All registered IDs required in order')
    return result


def self_checks(donor,receiver):
    names=['state','ligand','window_GN','block_GN','integral_GN','production','degradation',
        'gene_production','gene_degradation','gene_noise','gene_projection','cell_ligand_production',
        'cell_ligand_degradation','cell_transport','sample_old_state','sample_old_ligand',
        'sample_last_xi','sample_last_bridge','sample_noise_on','hits','correction','upper_hits']
    return [dict(name='self_replay/exact/'+name,value=int(not np.array_equal(donor[name],receiver[name])),
        limit=0,passed=bool(np.array_equal(donor[name],receiver[name]))) for name in names]


def source_checks(cfg,data):
    donor=data['donor_closed_shared'];out=[]
    for role,values in data.items():
        indexes=np.arange(cfg['populations']) if role!='cross_replay' else np.asarray(cfg['permutation'])
        expected=np.take(donor['sample_old_ligand'],indexes,axis=3)
        exact=np.array_equal(values['sample_old_signal'],expected)
        out.append(dict(name=f'input_source/{role}',value=int(not exact),limit=0,passed=bool(exact)))
    return out


def parent_file(cfg,reference,name):
    parent=cfg['references'][reference];path=Path(parent['root'])/name
    if name not in parent['hashes'] or sha(path)!=parent['hashes'][name]:
        raise ValueError(f'Pinned immutable parent file required: {reference}/{name}')
    return path


def produce_stage(cfg,root,progress=None):
    """Produce ROOT/history_replay after external registration/source freeze."""
    validate(cfg);root=Path(root);stage=root/'history_replay'
    if stage.exists():raise FileExistsError(stage)
    fresh=parent_file(cfg,'fresh','formation.npz')
    common=parent_file(cfg,'communication','formation/common.npz')
    references={method:load(parent_file(cfg,'communication',f'formation/reference-shared-{method}.npz')) for method in ['BDF','Radau']}
    limits=cfg.get('limits',cfg.get('history_limits',cfg.get('formation_limits')))
    if limits is None:raise ValueError('Registered history/formation numerical limits required')
    stage.mkdir(parents=True);started=time.perf_counter();records=[]
    with ProcessPoolExecutor(max_workers=min(cfg['workers'],len(cfg['batches'])),mp_context=get_context('spawn')) as pool:
        pending={pool.submit(worker,cfg,str(stage),bi):bi for bi in range(len(cfg['batches']))}
        for future in as_completed(pending):
            row=future.result();records.append(row)
            write(stage/'status.json',dict(complete=False,completed_batches=len(records),total_batches=len(cfg['batches']),seconds=time.perf_counter()-started,last=row))
            if progress:progress(dict(stage='history_replay',completed_batches=len(records),total_batches=len(cfg['batches'])))
    data={role:merge(stage,cfg,role) for role in ROLES}
    for role,values in data.items():np.savez_compressed(stage/f'{role}.npz',**values)
    gates=anchor_checks(cfg,data['donor_closed_shared'],load(fresh),limits)
    gates.extend(self_checks(data['donor_closed_shared'],data['self_replay']))
    gates.extend(source_checks(cfg,data))
    anchor=dict(complete=True,passed=all(row['passed'] for row in gates),checks=gates,
        interpretation='Closed donor and self replay are implementation/uniqueness anchors only; all roles were integrated synchronously and raw outputs remain preserved even on failure.')
    write(stage/'anchors.json',anchor)
    for role,values in data.items():
        gates.extend([dict(row,role=role) for row in checks(cfg,values,'shared',limits)])
        gates.extend(reference_checks(cfg,values,references,role,limits))
    passed=all(row['passed'] for row in gates)
    result=dict(complete=True,numerical_pass=passed,checks=gates,batches=records,
        seconds=time.perf_counter()-started,receiver_preparations=cfg['populations'],
        independent_pair_clusters=cfg['populations']//2,new_independent_preparations=0,
        anchors_sha256=sha(stage/'anchors.json'),
        scientific_sources=dict(donor=str(fresh),common=str(common)))
    if passed:
        # Donor scientific observations reuse qualified parent values. Self is
        # retained for transparency, but never counted as another preparation.
        observed=dict(data,donor_closed_shared=load(fresh),common=load(common))
        result.update(summarize(cfg,observed))
        value=result['paired_effect_decision_disagreements'];limit=limits.get('paired_effect_decision_disagreements',0)
        gate=dict(name='paired_effect_decision_disagreements',value=value,limit=limit,passed=value<=limit)
        gates.append(gate);passed=passed and gate['passed'];result['numerical_pass']=passed
    write(stage/'result.json',result)
    write(stage/'status.json',dict(complete=True,numerical_pass=passed,completed_batches=len(records),total_batches=len(cfg['batches']),seconds=time.perf_counter()-started))
    return result
