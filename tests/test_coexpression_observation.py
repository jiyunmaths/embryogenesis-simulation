"""Observation contracts with manufactured rows; no experimental outcomes read."""
import copy
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import spearmanr

PATH = Path(__file__).resolve().parents[1]/'benchmarks/stage_response/coexpression_observation.py'
spec = importlib.util.spec_from_file_location('coexpression_observation_fixture', PATH)
c = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c)


@pytest.fixture
def cfg():
    return c.load_protocol()


def embryo(name, labels, experiment='032514_R4', arm='Control', point='ep'):
    return [dict(Embryo_ID=name, Cell_ID=str(i), Experiment=experiment, Regime='R3',
        Treatment=arm, Xpoint=point, TE_ICM='ICM', **{'Identity.km': label,
        'CH5.ebLogCor': str(i+1.), 'CH4.ebLogCor': str(len(labels)-i+.2)}) for i, label in enumerate(labels)]


def test_composition_uses_equal_embryos_then_equal_litters_not_pooled_cells(cfg):
    rows = embryo('a', ['DP']*9+['EPI'])+embryo('b', ['EPI']*2)
    rows += embryo('d', ['EPI']*20, experiment='041114_R5')
    result = c.summarize(c.validate_rows(rows, cfg, expected_counts=False), cfg)
    first = next(r for r in result['litters'] if r['experiment'] == '032514_R4')
    assert first['fractions']['DP'] == pytest.approx(.45)
    overall = result['cohorts'][0]
    assert overall['equal_litter_mean_fractions']['DP'] == pytest.approx(.225)
    assert overall['pooled_fractions_diagnostic_only']['DP'] == pytest.approx(9/32)
    assert sum(overall['equal_litter_mean_fractions'].values()) == pytest.approx(1.)


def test_joint_four_class_response_sums_to_zero_and_preserves_dp(cfg):
    rows = embryo('c', ['EPI', 'PRE', 'DP', 'DN']*3)
    rows += embryo('t', ['EPI']*6+['PRE']*2+['DP']*3+['DN'], arm='PD03_1')
    result = c.summarize(c.validate_rows(rows, cfg, expected_counts=False), cfg)
    response = result['endpoint_treatment_responses'][0]['class_fraction_treated_minus_control']
    assert set(response) == set(c.CLASSES)
    assert response['EPI'] == pytest.approx(.25)
    assert response['DP'] == pytest.approx(0.)
    assert sum(response.values()) == pytest.approx(0.)


def test_global_rank_covariance_split_matches_independent_spearman_not_subset_average():
    x = np.column_stack((np.arange(1., 21.), np.r_[np.arange(11., 21.), np.arange(1., 11.)]))
    labels = ['EPI']*10+['PRE']*10
    result = c.covariance_decomposition(x, labels)
    assert result['rho'] == pytest.approx(spearmanr(x[:, 0], x[:, 1]).statistic)
    assert result['between_class_component'] == pytest.approx(-3*10*10/(20*20-1))
    assert result['within_class_component']+result['between_class_component'] == pytest.approx(result['rho'])
    assert c.rank_correlation(x[:10]) == pytest.approx(1.)
    assert 0 < result['within_class_component'] < 1


def test_near_tie_rank_sensitivity_is_reported_instead_of_promoted(cfg):
    x = np.column_stack(([0., 1e-8, 2e-8, 3e-8, 1., 2.], [3., 2., 1., 0., 4., 5.]))
    result = c.rank_diagnostic(x, cfg)
    assert result['raw_rho'] is not None
    assert result['maximum_tie_shift'] > .05
    assert not result['eligible']
    assert 'near_tie_rank_sensitivity' in result['reasons']


@pytest.mark.parametrize('x,reason', [
    (np.column_stack((np.arange(4.), np.arange(4.))), 'fewer_than_five_cells'),
    (np.column_stack((np.ones(8), np.arange(8.))), 'constant_or_insufficient_channel_range'),
    (np.column_stack((np.arange(8.)*1e-14, np.arange(8.))), 'constant_or_insufficient_channel_range'),
])
def test_small_constant_and_narrow_groups_remain_unavailable(x, reason, cfg):
    result = c.rank_diagnostic(x, cfg)
    assert not result['eligible'] and reason in result['reasons']


def test_missing_small_class_does_not_erase_its_population_fraction(cfg):
    rows = embryo('a', ['EPI']*7+['DP'])
    result = c.summarize(rows, cfg)
    cell = result['embryos'][0]
    assert cell['fractions']['DP'] == .125
    assert not cell['within_class_rank']['DP']['eligible']
    assert result['litters'][0]['within_class_rank']['DP']['eligible_mean_rho'] is None


def test_ineligible_embryo_is_counted_and_not_hidden_in_complete_mean(cfg):
    good = c.rank_diagnostic(np.column_stack((np.arange(8.), -np.arange(8.))), cfg)
    small = c.rank_diagnostic(np.column_stack((np.arange(3.), -np.arange(3.))), cfg)
    result = c.aggregate_ranks([good, small])
    assert result['total_embryos'] == 2 and result['eligible_embryos'] == 1
    assert result['eligible_mean_rho'] == -1
    assert result['complete_mean_rho'] is None and not result['all_eligible']


def test_exact_duplicate_sensitivity_and_conflicting_duplicate_rejection():
    rows = embryo('a', ['EPI', 'DP', 'DP'])
    assert len(c.deduplicate(rows+[copy.deepcopy(rows[0])])) == 3
    bad = copy.deepcopy(rows[0]); bad['Identity.km'] = 'PRE'
    with pytest.raises(ValueError, match='Conflicting duplicate'):
        c.deduplicate(rows+[bad])


@pytest.mark.parametrize('field,value', [('Experiment', 'unregistered'), ('Regime', 'R4'),
    ('Identity.km', 'unknown'), ('Treatment', 'Littermate'), ('Xpoint', 'later'), ('CH5.ebLogCor', 'nan')])
def test_rejects_outside_cohort_metadata_and_nonfinite_channels(cfg, field, value):
    rows = embryo('a', ['EPI']*5)
    rows[0][field] = value
    with pytest.raises(ValueError):
        c.validate_rows(rows, cfg, expected_counts=False)


def test_endpoint_and_starting_normalization_are_not_combined(cfg):
    rows = embryo('a', ['DP']*5, point='sp', arm='Littermate')
    rows += embryo('b', ['EPI']*5)
    result = c.summarize(rows, cfg)
    assert len(result['cohorts']) == 2
    assert {r['point'] for r in result['cohorts']} == {'sp', 'ep'}
    assert result['endpoint_treatment_responses'] == []


def test_declared_toy_has_no_fit_and_noiseless_inverse_curve(cfg):
    toy_cfg = copy.deepcopy(cfg); toy_cfg['toy_sensitivity']['draws'] = 8
    result = c.toy_sensitivity(toy_cfg)
    assert not result['observation_noise_identified'] and not result['amplitudes_fitted']
    assert result['latent_rho'] == pytest.approx(-1.)
    assert result['declared_toy_cases'][0]['mean_rhos']['all_cells'] == pytest.approx(-1.)
    assert result['declared_toy_cases'][-1]['mean_rhos']['all_cells'] > -.95
    assert result['analytic_random_within_block_order'][0]['expected_rho'] == pytest.approx(-75/99)


def test_future_mapping_gate_stays_blocked_and_all_classes_required(cfg):
    future = cfg['future_model_comparison']
    assert future['status'] == 'blocked_measurement_map'
    assert future['model_predictions_scored_now'] is False
    assert future['predeclared_fraction_gate']['all_four_classes_and_all_four_litters_required']
    assert 'identified' in future['rank_gate']


def test_registration_precedes_analysis_and_failure_is_preserved(tmp_path, monkeypatch, cfg):
    data = tmp_path/'calibration_fixture.json'; data.write_text('[]')
    config = copy.deepcopy(cfg); config['input']['required_sha256'] = c.digest(data)
    monkeypatch.setattr(c, 'CALIBRATION', data)
    monkeypatch.setattr(c, 'load_protocol', lambda: config)
    output = tmp_path/'run'
    def stop_at_analysis(*args, **kwargs):
        assert (output/'registration.json').is_file()
        raise ValueError('deliberate fixture stop before scoring')
    monkeypatch.setattr(c, 'validate_rows', stop_at_analysis)
    with pytest.raises(ValueError, match='fixture stop'):
        c.run(output)
    assert json.loads((output/'failure.json').read_text())['no_automatic_retry']
    assert not (output/'result.json').exists()
    with pytest.raises(FileExistsError):
        c.run(output)
