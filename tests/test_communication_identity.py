import copy
import json
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response.communication_identity import stage_config
from benchmarks.stage_response.communication_identity_diagnostics import exposure, classify

ROOT=Path(__file__).resolve().parents[1]


def test_flat_stage_configs_preserve_parameters_and_limits():
    cfg=json.loads((ROOT/'docs/communication_identity_protocol.json').read_text())
    for stage in ('formation','causal'):
        flat=stage_config(cfg,stage)
        assert flat['parameters']==cfg['parameters']
        assert flat['limits']==cfg[stage+'_limits']
        assert flat['references']==cfg['references']
    assert stage_config(cfg,'formation')['formation_limits']==cfg['formation_limits']
    assert stage_config(cfg,'causal')['counts']==['undivided']


def test_sample_exposure_is_not_a_switch_criterion():
    result=exposure([0.,1.,2.,3.],np.array([.06,.04,.04,.06]),.05)
    assert result['below_samples']==2
    assert result['first_below_sample_time']==1.
    assert result['sampled_both_endpoints_below_duration']==1.
    assert result['sampled_any_endpoint_below_duration']==3.
    assert result['linear_trapezoid_deficit']==pytest.approx(.02)
    assert 'state_loss' not in result


def test_profile_classifier_keeps_coexpression_and_other():
    x=np.array([[.9,.05],[.05,.9],[.5,.5],[.15,.15]])
    assert np.array_equal(classify(x,[1.,1.]),[1,0,2,3])


def test_outcome_plotting_rejects_unqualified_evidence(tmp_path):
    from benchmarks.stage_response.communication_identity_plot import plots
    (tmp_path/'result.json').write_text(json.dumps(dict(complete=True,numerical_pass=True)))
    (tmp_path/'independent_audit.json').write_text(json.dumps(dict(qualified=False)))
    with pytest.raises(ValueError,match='independently qualified'):
        plots(tmp_path)
    assert not list(tmp_path.glob('*.png'))


def test_old_state_map_schema_requires_its_explicit_replay_gates():
    from benchmarks.stage_response.communication_identity_precheck import reference_qualified
    result=dict(complete=True,numerical_pass=True)
    verification=dict(passed=True,scientific_replay_exact=True,live_and_snapshot_hashes_match=True)
    assert reference_qualified('state_map',result,dict(passed=True),verification)
    verification['scientific_replay_exact']=False
    assert not reference_qualified('state_map',result,dict(passed=True),verification)
    with pytest.raises(KeyError):
        reference_qualified('fresh',result,dict(passed=True),verification)
