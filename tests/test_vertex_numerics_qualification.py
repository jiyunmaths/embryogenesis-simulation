"""Execution-admission safeguards; no mechanical trajectories are generated."""
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest


WORKFLOW = Path(__file__).resolve().parents[1] / 'benchmarks/vertex_numerics_qualification.py'
spec = importlib.util.spec_from_file_location('vertex_numerics_admission_tests', WORKFLOW)
workflow = importlib.util.module_from_spec(spec)
spec.loader.exec_module(workflow)


def test_admit_clean_registered_root_without_writing(tmp_path, monkeypatch):
    sentinel = {'registered': True}
    monkeypatch.setattr(workflow, 'verify', lambda root: sentinel)
    assert workflow.admit_run(tmp_path) is sentinel
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize('existing', ['cases', 'status.json', 'clock_pilot.json', 'failure.json'])
def test_reexecution_refused_without_replacing_first_attempt(tmp_path, monkeypatch, existing):
    monkeypatch.setattr(workflow, 'verify', lambda root: {'registered': True})
    evidence = tmp_path / existing
    evidence.write_bytes(b'original first-attempt evidence\n')
    with pytest.raises(FileExistsError, match='Preserve existing execution evidence'):
        workflow.admit_run(tmp_path)
    assert evidence.read_bytes() == b'original first-attempt evidence\n'
    assert list(tmp_path.iterdir()) == [evidence]


def test_live_workflow_cannot_run_against_a_frozen_root(tmp_path):
    (tmp_path / 'source').mkdir()
    frozen = tmp_path / 'source/vertex_numerics_qualification.py'
    frozen.write_bytes(WORKFLOW.read_bytes())
    manifest = {'sources_sha256': {'source/vertex_numerics_qualification.py': hashlib.sha256(frozen.read_bytes()).hexdigest()}}
    (tmp_path / 'manifest.json').write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match='pinned frozen workflow'):
        workflow.verify(tmp_path)


def test_changed_executing_frozen_workflow_rejected(tmp_path):
    source = tmp_path / 'source'
    source.mkdir()
    frozen = source / WORKFLOW.name
    frozen.write_bytes(WORKFLOW.read_bytes())
    manifest = {'sources_sha256': {'source/' + WORKFLOW.name: '0' * 64}}
    (tmp_path / 'manifest.json').write_text(json.dumps(manifest))
    isolated_spec = importlib.util.spec_from_file_location('changed_frozen_admission', frozen)
    isolated = importlib.util.module_from_spec(isolated_spec)
    isolated_spec.loader.exec_module(isolated)
    with pytest.raises(ValueError, match='pinned frozen workflow'):
        isolated.verify(tmp_path)
