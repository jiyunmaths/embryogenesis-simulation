import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys

import numpy as np
import pytest

from benchmarks.rim_case_journal import DurableCase, read_verified_checkpoint


def read_manifest(path):
    return json.loads(path.read_text())


def snap(journal, phase, state):
    journal.checkpoint(phase, arrays={'states': np.array([state]),
        'times': np.array([0.0]), 'cell_faces_0': np.array([[0, 1, 2]]),
        'target_volumes': np.array([1.0, 1.0])}, progress={'records': []})


def test_initialization_failure_is_recorded_and_propagated(tmp_path):
    with pytest.raises(ValueError, match='bad fixture'):
        with DurableCase(tmp_path, 'case', metadata={'pins': {'model': '123'}}) as j:
            j.mark('fixture')
            raise ValueError('bad fixture')
    result = read_manifest(tmp_path / 'case.journal.json')
    assert result['status'] == 'failed'
    assert result['phase'] == 'fixture'
    assert result['error']['type'] == 'ValueError'
    assert result['checkpoint'] is None
    assert result['metadata']['pins']['model'] == '123'


@pytest.mark.parametrize('stage,phase', [('step', 'audited'),
                                         ('frame_audit', 'accepted_unaudited')])
def test_step_and_audit_failures_preserve_last_checkpoint(tmp_path, stage, phase):
    with pytest.raises(RuntimeError, match='injected'):
        with DurableCase(tmp_path, 'case') as j:
            snap(j, 'audited', [1.0])
            if stage == 'frame_audit':
                snap(j, 'accepted_unaudited', [2.0])
            j.mark(stage)
            raise RuntimeError('injected')
    result = read_manifest(tmp_path / 'case.journal.json')
    assert result['status'] == 'failed'
    assert result['phase'] == stage
    cp = result['checkpoint']
    assert cp['phase'] == phase
    data = (tmp_path / cp['file']).read_bytes()
    assert hashlib.sha256(data).hexdigest() == cp['sha256']
    with np.load(tmp_path / cp['file'], allow_pickle=False) as z:
        assert z['states'][0, 0] == (2.0 if stage == 'frame_audit' else 1.0)
    assert (tmp_path / 'case.checkpoint-00001.npz').exists()


def test_explicit_finish_required_and_failed_gates_remain_failed(tmp_path):
    with pytest.raises(RuntimeError, match='without explicit terminal gates'):
        with DurableCase(tmp_path, 'no_finish') as j:
            snap(j, 'audited', [1])
    assert read_manifest(tmp_path / 'no_finish.journal.json')['status'] == 'failed'
    with DurableCase(tmp_path, 'fail_gate') as j:
        snap(j, 'audited', [1])
        j.finish(gates={'quality': True, 'volume': False})
    result = read_manifest(tmp_path / 'fail_gate.journal.json')
    assert result['status'] == 'failed'
    assert result['gates']['volume'] is False
    with pytest.raises(ValueError, match='audited checkpoint'):
        with DurableCase(tmp_path, 'unaudited') as j:
            snap(j, 'accepted_unaudited', [2])
            j.finish(gates={'quality': True})
    assert read_manifest(tmp_path / 'unaudited.journal.json')['status'] == 'failed'


def test_atomic_manifest_preserves_previous_commit_on_write_failure(tmp_path, monkeypatch):
    import benchmarks.rim_case_journal as module
    original = module.os.replace
    with pytest.raises(OSError, match='injected write failure'):
        with DurableCase(tmp_path, 'case') as j:
            snap(j, 'audited', [1])
            def fail_manifest(src, dst):
                if str(dst).endswith('.json'):
                    raise OSError('injected write failure')
                return original(src, dst)
            monkeypatch.setattr(module.os, 'replace', fail_manifest)
            snap(j, 'accepted_unaudited', [2])
    # Both the attempted checkpoint commit and failure-report write failed.
    # The last durable record remains marked running, never completed.
    result = read_manifest(tmp_path / 'case.journal.json')
    assert result['status'] == 'running'
    assert result['checkpoint']['phase'] == 'audited'
    assert result['checkpoint']['sequence'] == 1


@pytest.mark.parametrize('phase', ['initialization', 'audited', 'accepted_unaudited'])
def test_sigkill_never_marks_path_completed(tmp_path, phase):
    code = """import os, signal, numpy as np
from benchmarks.rim_case_journal import DurableCase
with DurableCase(os.environ['TEST_JOURNAL'], 'case') as j:
    phase = os.environ['TEST_PHASE']
    if phase != 'initialization':
        j.checkpoint(phase, arrays={'states': np.array([[2.]])}, progress={})
    os.kill(os.getpid(), signal.SIGKILL)
"""
    env = dict(os.environ, TEST_JOURNAL=str(tmp_path), TEST_PHASE=phase)
    run = subprocess.run([sys.executable, '-c', code], env=env, check=False)
    assert run.returncode == -signal.SIGKILL
    result = read_manifest(tmp_path / 'case.journal.json')
    assert result['status'] == 'running'
    if phase == 'initialization':
        assert result['checkpoint'] is None
    else:
        assert result['checkpoint']['phase'] == phase
    assert result['gates'] is None
    with pytest.raises(FileExistsError):
        with DurableCase(tmp_path, 'case'):
            pass


@pytest.mark.parametrize('target', ['snapshot', 'manifest'])
def test_sigkill_during_snapshot_or_manifest_commit_preserves_prior_pointer(tmp_path, target):
    code = """import os, signal, numpy as np
import benchmarks.rim_case_journal as module
with module.DurableCase(os.environ['TEST_JOURNAL'], 'case') as j:
    j.checkpoint('audited', arrays={'states': np.array([[1.]])}, progress={})
    original = module.os.replace
    def interrupted(src, dst):
        is_manifest = str(dst).endswith('.json')
        if is_manifest == (os.environ['TEST_TARGET'] == 'manifest'):
            os.kill(os.getpid(), signal.SIGKILL)
        return original(src, dst)
    module.os.replace = interrupted
    j.checkpoint('accepted_unaudited', arrays={'states': np.array([[2.]])}, progress={})
"""
    env = dict(os.environ, TEST_JOURNAL=str(tmp_path), TEST_TARGET=target)
    run = subprocess.run([sys.executable, '-c', code], env=env, check=False)
    assert run.returncode == -signal.SIGKILL
    meta, arrays = read_verified_checkpoint(tmp_path / 'case.journal.json')
    assert meta['status'] == 'running'
    assert meta['checkpoint']['sequence'] == 1
    assert meta['checkpoint']['phase'] == 'audited'
    assert arrays['states'][0, 0] == 1


def test_success_has_final_audited_snapshot(tmp_path):
    with DurableCase(tmp_path, 'case') as j:
        snap(j, 'audited', [3])
        j.finish(gates={'complete': True, 'energy': True})
    result = read_manifest(tmp_path / 'case.journal.json')
    assert result['status'] == 'completed'
    assert result['checkpoint']['phase'] == 'audited'
    assert result['gates'] == {'complete': True, 'energy': True}


@pytest.mark.parametrize('damage', ['missing', 'modified'])
def test_verified_reader_detects_missing_or_corrupt_snapshot(tmp_path, damage):
    with DurableCase(tmp_path, 'case') as j:
        snap(j, 'audited', [3])
        j.finish(gates={'complete': True})
    manifest = tmp_path / 'case.journal.json'
    meta, arrays = read_verified_checkpoint(manifest)
    assert arrays['states'][0, 0] == 3
    path = tmp_path / meta['checkpoint']['file']
    if damage == 'missing':
        path.unlink()
        with pytest.raises(FileNotFoundError):
            read_verified_checkpoint(manifest)
    else:
        with path.open('ab') as f:
            f.write(b'corruption')
        with pytest.raises(ValueError, match='hash mismatch'):
            read_verified_checkpoint(manifest)
