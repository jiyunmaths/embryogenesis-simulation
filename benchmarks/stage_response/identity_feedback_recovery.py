"""Frozen formation-history and neighbor-restoration/division controls."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import time
import traceback

import numpy as np

from benchmarks.stage_response.source_snapshot import snapshot_sources

REPO=Path(__file__).resolve().parents[2]
PROTOCOL='docs/identity_feedback_recovery_protocol.json'
PRECHECK='docs/identity_feedback_recovery_precheck.json'


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(8*1024*1024),b''):h.update(block)
    return h.hexdigest()


def write(path,value):
    path=Path(path);temporary=path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')
    temporary.replace(path)


def source_names(include_receipt=True):
    names=[
        'embryo/formation_history_replay.py',
        'benchmarks/stage_response/formation_history_replay.py',
        'benchmarks/stage_response/formation_history_replay_readouts.py',
        'tests/test_formation_history_replay.py',
        'tests/test_formation_history_replay_readouts.py',
        'embryo/neighbor_recovery_factorial.py',
        'benchmarks/stage_response/neighbor_recovery_factorial.py',
        'tests/test_neighbor_recovery_factorial.py',
        'tests/test_neighbor_recovery_factorial_runner.py',
        'benchmarks/stage_response/identity_feedback_recovery_audit.py',
        'tests/test_identity_feedback_recovery_audit.py',
        'benchmarks/stage_response/identity_feedback_recovery.py',
        'benchmarks/stage_response/identity_feedback_recovery_precheck.py',
        'benchmarks/stage_response/identity_feedback_recovery_plot.py',
        'tests/test_identity_feedback_recovery.py',
        PROTOCOL,'docs/identity_feedback_recovery.md',
        'embryo/communication_formation.py',
        'benchmarks/stage_response/communication_formation.py',
        'benchmarks/stage_response/communication_formation_readouts.py',
        'benchmarks/stage_response/communication_identity_audit.py',
        'benchmarks/stage_response/endogenous_identity.py',
        'embryo/fresh_identity_formation.py',
        'embryo/endogenous_identity.py',
        'embryo/identity_common_garden.py',
        'embryo/noise_formation.py',
        'embryo/progenitor_formation.py',
        'embryo/formation_feedback_control.py',
        'embryo/growing_local_transport.py',
        'embryo/tristable.py',
        'benchmarks/stage_response/source_snapshot.py']
    return names+([PRECHECK] if include_receipt else [])


def stage_config(cfg,stage):
    return dict(cfg[stage],parameters=cfg['parameters'],
        ligand_parameters=cfg['ligand_parameters'],common_signal=cfg['common_signal'],
        initial_cell=cfg['initial_cell'],references=cfg['references'],
        limits=cfg[stage+'_limits'])


def assert_frozen(root):
    root=Path(root)
    for name,pin in json.loads((root/'sources.json').read_text()).items():
        for base in (REPO,root/'source'):
            if sha(base/name)!=pin:raise ValueError('Frozen source changed: '+str(base/name))
    if sha(root/'registration.json')!=sha(root/'source'/PROTOCOL):
        raise ValueError('Registration differs from frozen source')


def run(protocol,root):
    protocol,root=Path(protocol),Path(root)
    cfg=json.loads(protocol.read_text());precheck=json.loads((REPO/PRECHECK).read_text())
    if not precheck['passed'] or precheck['protocol_sha256']!=sha(protocol):
        raise ValueError('Passing source-only receipt for this exact protocol required')
    for name,pin in precheck['scientific_source_hashes'].items():
        if sha(REPO/name)!=pin:raise ValueError('Source changed after precheck: '+name)
    root.mkdir(parents=True,exist_ok=False)
    shutil.copyfile(protocol,root/'registration.json')
    shutil.copyfile(REPO/PRECHECK,root/'precheck.json')
    frozen=snapshot_sources([REPO/name for name in source_names()],REPO,root/'source')
    write(root/'sources.json',frozen)
    import scipy,numba
    write(root/'provenance.json',dict(python=platform.python_version(),numpy=np.__version__,
        scipy=scipy.__version__,numba=numba.__version__,platform=platform.platform(),
        threads={name:os.environ.get(name) for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']},
        workers=cfg['resources']['workers'],new_chemical_preparations=0,new_developmental_histories=0,
        formation_pair_clusters=12,recovery_preparations=24))
    assert_frozen(root);started=time.perf_counter()
    def progress(stage,completed=0,total=0):
        if isinstance(stage,dict):
            completed=stage.get('completed_batches',stage.get('completed',0))
            total=stage.get('total_batches',stage.get('total',0));stage=stage.get('stage','history_replay')
        write(root/'progress.json',dict(phase=stage,completed=completed,total=total,complete=False,
            elapsed_seconds=time.perf_counter()-started))
    stages,errors={},[]
    for stage in ('history_replay','recovery'):
        try:
            assert_frozen(root);progress(stage)
            if stage=='history_replay':
                from benchmarks.stage_response.formation_history_replay import produce_stage
                produce_stage(stage_config(cfg,stage),root,progress=progress)
            else:
                from benchmarks.stage_response.neighbor_recovery_factorial import produce_stage
                produce_stage(stage_config(cfg,stage),root/stage,progress=progress)
            saved=json.loads((root/stage/'result.json').read_text())
            stages[stage]=dict(complete=bool(saved['complete']),numerical_pass=bool(saved['numerical_pass']),
                               result_sha256=sha(root/stage/'result.json'))
            assert_frozen(root)
        except Exception as error:
            problem=dict(stage=stage,error=repr(error),traceback=traceback.format_exc())
            errors.append(problem);write(root/(stage+'-failure.json'),problem)
            stages[stage]=dict(complete=False,numerical_pass=False)
    result=dict(version=cfg['version'],complete=all(v['complete'] for v in stages.values()),
        numerical_pass=all(v['numerical_pass'] for v in stages.values()),stages=stages,errors=errors,
        registration_sha256=sha(root/'registration.json'),source_count=len(frozen),
        elapsed_seconds=time.perf_counter()-started,new_chemical_preparations=0,new_developmental_histories=0)
    write(root/'result.json',result)
    write(root/'progress.json',dict(phase='producer_complete',complete=result['complete'],
        numerical_pass=result['numerical_pass'],independently_qualified=False,
        elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol',default=str(REPO/PROTOCOL));parser.add_argument('--output',required=True)
    args=parser.parse_args();print(json.dumps(run(args.protocol,args.output)))
