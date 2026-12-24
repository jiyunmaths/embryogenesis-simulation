import json

import pytest

from benchmarks.stage_response import identity_feedback_recovery as study


def test_source_and_registration_tampering_are_rejected(tmp_path,monkeypatch):
    live=tmp_path/'live';root=tmp_path/'study';live.mkdir();(root/'source/docs').mkdir(parents=True)
    (live/'docs').mkdir();protocol='docs/identity_feedback_recovery_protocol.json'
    (live/protocol).write_text('{}');(root/'source'/protocol).write_text('{}');(root/'registration.json').write_text('{}')
    (root/'sources.json').write_text(json.dumps({protocol:study.sha(live/protocol)}))
    monkeypatch.setattr(study,'REPO',live)
    study.assert_frozen(root)
    (live/protocol).write_text('{"altered":true}')
    with pytest.raises(ValueError,match='Frozen source changed'):study.assert_frozen(root)
    (live/protocol).write_text('{}');(root/'registration.json').write_text('{"altered":true}')
    with pytest.raises(ValueError,match='Registration differs'):study.assert_frozen(root)


def test_plots_refuse_unqualified_outcomes(tmp_path):
    from benchmarks.stage_response.identity_feedback_recovery_plot import plots
    (tmp_path/'result.json').write_text(json.dumps(dict(complete=True,numerical_pass=True)))
    (tmp_path/'independent_audit.json').write_text(json.dumps(dict(qualified=False)))
    with pytest.raises(ValueError,match='independently qualified'):plots(tmp_path)
    assert not list(tmp_path.glob('*.png'))
