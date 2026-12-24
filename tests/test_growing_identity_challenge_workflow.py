"""Reject unqualified figures, broken freezes and wrong cohort source paths."""
import hashlib
import json

import pytest


def dump(path,value):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(value))


def test_no_outcome_figures_from_incomplete_or_unqualified_evidence(tmp_path):
    from benchmarks.stage_response.growing_identity_challenge_plot import plots
    dump(tmp_path/'result.json',dict(complete=True,numerical_pass=True))
    dump(tmp_path/'independent_audit.json',dict(qualified=False))
    with pytest.raises(ValueError,match='qualified'):plots(tmp_path)
    assert not list(tmp_path.glob('*.png'))
    dump(tmp_path/'result.json',dict(complete=False,numerical_pass=False))
    dump(tmp_path/'independent_audit.json',dict(qualified=True))
    with pytest.raises(ValueError,match='qualified'):plots(tmp_path)


def test_live_and_snapshot_changes_both_break_the_freeze(monkeypatch,tmp_path):
    from benchmarks.stage_response import growing_identity_challenge as runner
    repo=tmp_path/'repo';root=tmp_path/'study';name='model.py';content=b'fixed-science\n'
    repo.mkdir();(repo/name).write_bytes(content);(root/'source').mkdir(parents=True)
    (root/'source'/name).write_bytes(content)
    dump(root/'sources.json',{name:hashlib.sha256(content).hexdigest()})
    cfg=dict(registration_paths=dict(protocol='protocol.json',precheck='receipt.json',method='method.md'))
    dump(root/'registration.json',cfg);dump(root/'source/protocol.json',cfg)
    monkeypatch.setattr(runner,'REPO',repo);runner.assert_frozen(root)
    (repo/name).write_text('changed live science')
    with pytest.raises(ValueError,match='Frozen source changed'):runner.assert_frozen(root)
    (repo/name).write_bytes(content);(root/'source'/name).write_text('changed saved science')
    with pytest.raises(ValueError,match='Frozen source changed'):runner.assert_frozen(root)


def test_independent_cohort_freezes_its_actual_inputs_not_default_paths():
    from benchmarks.stage_response.growing_identity_challenge import source_names,PROTOCOL,PRECHECK,METHOD
    paths=dict(protocol='docs/independent_protocol.json',precheck='docs/independent_receipt.json',method='docs/independent_method.md')
    selected=source_names(**paths)
    assert set(paths.values()).issubset(selected)
    assert not {PROTOCOL,PRECHECK,METHOD}.intersection(selected)
    assert len(selected)==len(set(selected))
