"""Frozen combined communication-formation and ligand-context comparison."""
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

REPO = Path(__file__).resolve().parents[2]


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(8*1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()


def write(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def source_names(include_receipt=True):
    names = [
        'embryo/communication_formation.py',
        'benchmarks/stage_response/communication_formation.py',
        'benchmarks/stage_response/communication_formation_readouts.py',
        'tests/test_communication_formation.py',
        'tests/test_communication_formation_readouts.py',
        'embryo/ligand_context_mechanism.py',
        'benchmarks/stage_response/ligand_context_mechanism.py',
        'tests/test_ligand_context_mechanism.py',
        'tests/test_ligand_context_mechanism_runner.py',
        'benchmarks/stage_response/communication_identity_audit.py',
        'tests/test_communication_identity_audit.py',
        'benchmarks/stage_response/communication_identity.py',
        'benchmarks/stage_response/communication_identity_precheck.py',
        'benchmarks/stage_response/communication_identity_diagnostics.py',
        'benchmarks/stage_response/communication_identity_plot.py',
        'tests/test_communication_identity.py',
        'docs/communication_identity_protocol.json',
        'docs/communication_identity.md',
        'embryo/fresh_identity_formation.py',
        'embryo/endogenous_identity.py',
        'embryo/identity_common_garden.py',
        'embryo/noise_formation.py',
        'embryo/progenitor_formation.py',
        'embryo/formation_feedback_control.py',
        'embryo/growing_local_transport.py',
        'embryo/tristable.py',
        'benchmarks/stage_response/source_snapshot.py',
    ]
    if include_receipt:
        names.append('docs/communication_identity_precheck.json')
    return names


def stage_config(cfg, stage):
    return dict(cfg[stage], parameters=cfg['parameters'],
                ligand_parameters=cfg['ligand_parameters'],
                common_signal=cfg['common_signal'], initial_cell=cfg['initial_cell'],
                references=cfg['references'], limits=cfg[stage+'_limits'],
                **({stage+'_limits': cfg[stage+'_limits']} if stage == 'formation' else {}))


def assert_frozen(root):
    root = Path(root)
    frozen = json.loads((root/'sources.json').read_text())
    for name, expected in frozen.items():
        for base in (REPO, root/'source'):
            if sha(base/name) != expected:
                raise ValueError('Frozen scientific source changed: '+str(base/name))
    if sha(root/'registration.json') != frozen['docs/communication_identity_protocol.json']:
        raise ValueError('Registration differs from frozen scientific source')


def run(protocol, root):
    protocol, root = Path(protocol), Path(root)
    cfg = json.loads(protocol.read_text())
    receipt = REPO/'docs/communication_identity_precheck.json'
    precheck = json.loads(receipt.read_text())
    if not precheck['passed'] or precheck['protocol_sha256'] != sha(protocol):
        raise ValueError('A passing precheck of this exact registration is required')
    for name, expected in precheck['scientific_source_hashes'].items():
        if sha(REPO/name) != expected:
            raise ValueError('Source changed after source-only precheck: '+name)
    root.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(protocol, root/'registration.json')
    shutil.copyfile(receipt, root/'precheck.json')
    frozen = snapshot_sources([REPO/name for name in source_names()], REPO, root/'source')
    write(root/'sources.json', frozen)
    import scipy
    import numba
    write(root/'provenance.json', dict(python=platform.python_version(),
        numpy=np.__version__, scipy=scipy.__version__, numba=numba.__version__,
        platform=platform.platform(), threads={name: os.environ.get(name) for name in
            ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']},
        workers=cfg['resources']['workers'], new_chemical_preparations=0,
        new_developmental_histories=0))
    assert_frozen(root)
    started = time.perf_counter()
    def progress(stage, completed=0, total=0):
        if isinstance(stage, dict):
            completed = stage.get('completed_batches', 0)
            total = stage.get('total_batches', 0)
            stage = stage['stage']
        write(root/'progress.json', dict(phase=stage, completed=completed, total=total,
            complete=False, elapsed_seconds=time.perf_counter()-started))
    progress('saved_data_diagnostics')
    from benchmarks.stage_response.communication_identity_diagnostics import describe
    describe(cfg, root/'diagnostics')
    stages, errors = {}, []
    # Both stages start from qualified immutable parents, independently of one
    # another. A numerical failure in one does not turn the other into a rescue.
    for stage in ['formation', 'causal']:
        try:
            assert_frozen(root)
            progress(stage)
            if stage == 'formation':
                from benchmarks.stage_response.communication_formation import produce_stage
                result = produce_stage(stage_config(cfg, stage), root, progress)
            else:
                from benchmarks.stage_response.ligand_context_mechanism import produce_stage
                with np.load(Path(cfg['references']['endogenous']['root'])/'initial.npz',
                             allow_pickle=False) as data:
                    initial = dict(data)
                result = produce_stage(stage_config(cfg, stage), root/stage, initial, progress)
            path = root/stage/'result.json'
            saved = json.loads(path.read_text())
            stages[stage] = dict(complete=bool(saved['complete']),
                numerical_pass=bool(saved['numerical_pass']), result_sha256=sha(path))
            assert_frozen(root)
        except Exception as error:
            problem = dict(stage=stage, error=repr(error), traceback=traceback.format_exc())
            errors.append(problem)
            write(root/(stage+'-failure.json'), problem)
            stages[stage] = dict(complete=False, numerical_pass=False)
    result = dict(version=cfg['version'], complete=all(x['complete'] for x in stages.values()),
        numerical_pass=all(x['numerical_pass'] for x in stages.values()),
        stages=stages, errors=errors, registration_sha256=sha(root/'registration.json'),
        source_count=len(frozen), elapsed_seconds=time.perf_counter()-started,
        new_chemical_preparations=0, new_developmental_histories=0)
    write(root/'result.json', result)
    write(root/'progress.json', dict(phase='producer_complete', complete=result['complete'],
        numerical_pass=result['numerical_pass'], independently_qualified=False,
        elapsed_seconds=result['elapsed_seconds']))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--protocol', default=str(REPO/'docs/communication_identity_protocol.json'))
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.protocol, args.output)))
