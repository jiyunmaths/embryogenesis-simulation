"""Resume inventory, lossless audit output, and the actual remaining starts."""
from copy import deepcopy
import importlib.util
import json
import os
from pathlib import Path
import sys

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1]/'archive/study-runs/2026-10-31-fresh-regulatory-mechanics-continuation'
spec = importlib.util.spec_from_file_location('continuation_test', HERE/'run.py')
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)


def auditor():
    spec = importlib.util.spec_from_file_location('continuation_audit_test', HERE/'review.py')
    module = importlib.util.module_from_spec(spec)
    prior = sys.modules.get('run'); sys.modules['run'] = C
    try: spec.loader.exec_module(module)
    finally:
        if prior is None: sys.modules.pop('run')
        else: sys.modules['run'] = prior
    return module


def test_only_unrun_jobs_and_exact_reference_settings_are_selected():
    parent = C.R.read(C.SOURCE/'protocol.json'); copy = deepcopy(parent)
    jobs, refs = C.inventory(parent)
    assert parent == copy and len(jobs) == 4 and len(refs) == 16
    assert {j['branch'] for j in jobs} == {'polarity', 'combined'}
    assert all(j in parent['jobs'] for j in jobs)
    assert all(j in parent['references'] for j in refs)
    assert C.gpu_worker is C.C.gpu_worker
    with pytest.raises(AssertionError):
        C.inventory(dict(parent, jobs=parent['jobs'][:-1]))
    bad = deepcopy(parent); bad['references'][-1]['rtol'] = 1e-10
    with pytest.raises(AssertionError): C.inventory(bad)


def test_real_audit_payload_serializes_without_repairing_false_gates(tmp_path):
    A = auditor(); parent = C.R.read(C.SOURCE/'protocol.json')
    a, b = [C.R.read(C.SOURCE/'material'/f'h1201_material_{clock}'/'history.json')
            for clock in ('fine', 'refined')]
    payload = A.A.clock_pair(a, b, parent['config']['limits'])
    with pytest.raises(TypeError): json.dumps(payload)
    source, target = tmp_path/'source.json', tmp_path/'output.json'
    source.write_text('protected')
    A.output_writer({source: target}, [])(source, payload)
    restored = json.loads(target.read_text())
    assert restored == A.json_value(payload) and source.read_text() == 'protected'
    assert restored['passed'] is True and restored['cell_specific_claims_qualified'] is False
    # A physical gate failure must remain failed after the same conversion.
    b = deepcopy(b); b[-1]['axis_ratio'] *= 1.1
    failed = A.A.clock_pair(a, b, parent['config']['limits'])
    assert json.loads(json.dumps(A.json_value(failed)))['passed'] is False


def test_writer_preserves_false_and_rejects_unregistered_or_existing_outputs(tmp_path):
    A = auditor(); source = tmp_path/'input'; target = tmp_path/'output'
    written = []; write = A.output_writer({source: target}, written)
    value = {'passed': np.bool_(False), 'n': np.int64(32), 'x': np.float64(1e-6), 'nested': (None, np.bool_(True))}
    write(source, value)
    assert json.loads(target.read_text()) == dict(passed=False, n=32, x=1e-6, nested=[None, True])
    assert len(written) == 1 and not source.exists()
    with pytest.raises(FileExistsError): write(source, value)
    with pytest.raises(ValueError): write(tmp_path/'unregistered', value)


@pytest.mark.parametrize('value', [float('nan'), np.float64(float('inf')), object()])
def test_invalid_json_values_are_not_silently_stringified(tmp_path, value):
    A = auditor(); source = tmp_path/'source'; target = tmp_path/'target'
    with pytest.raises((ValueError, TypeError)):
        A.output_writer({source: target}, [])(source, {'value': value})
    assert not target.exists()


@pytest.mark.skipif(os.environ.get('EMBRYO_CUDA_TESTS') != '1', reason='Explicit CUDA opt-in')
@pytest.mark.parametrize('branch', ['polarity', 'combined'])
@pytest.mark.parametrize('clock', ['fine', 'refined'])
def test_remaining_grid120_starts_match_the_accepted_baseline(branch, clock):
    import gc
    import torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import initial_signature
    from embryo.model import Config
    torch.set_num_threads(1)
    p = C.R.read(C.SOURCE/'protocol.json'); jobs, _ = C.inventory(p)
    job = next(j for j in jobs if j['branch'] == branch and j['clock'] == clock)
    sim = FreshRegulatoryGpu.fresh(Config(**job['mechanical_config']), p['config']['chemistry'],
                                  p['config']['branches'][branch])
    saved = C.R.read(C.BASE/f'h1201_control_{clock}'/'initial-signature.json')
    assert C.initial_state(initial_signature(sim)) == C.initial_state(saved)
    assert sim.feedback_spec['chi'] == .35
    assert sim.feedback_spec['cg'] == (0 if branch == 'polarity' else .25)
    assert sim.feedback_spec['ca'] == (0 if branch == 'polarity' else .35)
    del sim; gc.collect(); torch.cuda.empty_cache()
