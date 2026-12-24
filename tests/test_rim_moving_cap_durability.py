"""Faults through the production decomposition runner, not a test double loop."""
import json

import pytest

import benchmarks.rim_moving_cap_decomposition as runner
from benchmarks.rim_case_journal import read_verified_checkpoint


def _manifest(tmp_path):
    return json.loads((tmp_path / 'control_n16_dt512.journal.json').read_text())


def test_real_runner_records_fixture_exception(tmp_path, monkeypatch):
    def broken(*args, **kwargs):
        raise RuntimeError('fixture injected')
    monkeypatch.setattr(runner, 'fixture', broken)
    with pytest.raises(RuntimeError, match='fixture injected'):
        runner.one('control', 16, 512, tmp_path, {'fixture': 'pinned'})
    m = _manifest(tmp_path)
    assert m['status'] == 'failed' and m['phase'] == 'fixture'
    assert m['checkpoint'] is None
    assert m['metadata']['pins'] == {'fixture': 'pinned'}


def test_real_runner_records_step_exception_and_preserves_attempts(tmp_path, monkeypatch):
    class InjectedStepError(RuntimeError):
        attempts = [{'reason': 'injected'}]
    def broken(*args, **kwargs):
        raise InjectedStepError('step injected')
    monkeypatch.setattr(runner.VertexDoublet, 'step', broken)
    with pytest.raises(InjectedStepError, match='step injected'):
        runner.one('control', 16, 512, tmp_path, {})
    meta, arrays = read_verified_checkpoint(tmp_path / 'control_n16_dt512.journal.json')
    assert meta['status'] == 'failed' and meta['phase'] == 'step'
    assert meta['checkpoint']['phase'] == 'audited'
    assert meta['progress']['attempts'] == [{'reason': 'injected'}]
    assert len(arrays['states']) == 1 and arrays['times'][0] == 0


def test_real_runner_records_audit_failure_after_accepted_step(tmp_path, monkeypatch):
    original = runner.audit
    calls = 0
    def broken(x, cells, ii):
        nonlocal calls
        calls += 1
        if calls == 2:
            raise RuntimeError('audit injected')
        return original(x, cells, ii)
    monkeypatch.setattr(runner, 'audit', broken)
    with pytest.raises(RuntimeError, match='audit injected'):
        runner.one('control', 16, 512, tmp_path, {})
    meta, arrays = read_verified_checkpoint(tmp_path / 'control_n16_dt512.journal.json')
    assert meta['status'] == 'failed' and meta['phase'] == 'frame_audit'
    assert meta['checkpoint']['phase'] == 'accepted_unaudited'
    assert len(meta['progress']['records']) == 1
    assert arrays['times'][0] > 0
