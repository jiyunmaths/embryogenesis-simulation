"""Conservative family and lineage interpretation for moving cue readouts."""
from copy import deepcopy
import numpy as np
import pytest
from embryo.moving_cue_assays import FAMILIES, THRESHOLDS, family_values, compare, clock_pair
from embryo.regulation import RegulatoryNetwork

CHEMISTRY = dict(eta=.1, alpha=10., K=.9, tau_g=.1, tau_f=.1)
LIMITS = dict(chemical_distribution_log=.01, contrast_absolute=.005, relative_axis=.01,
              relative_total_volume=.005, relative_whole_amount=.005, mean_polarity=.01,
              relative_spectrum=.01, unmatched_observations=40, cell_count_difference=1)


def row(time, *, birth=False, switched=False):
    addresses = list(FAMILIES)
    if birth:
        addresses = ['000000', '000001']+addresses[1:]
    v = np.array([.25 if a == '000000' else .75 if a == '000001' else 1. for a in addresses])
    high = np.array([int(a[:5], 2) < 16 for a in addresses])
    y = np.array([np.where(high, 9., .03), np.where(high, .01, 4.), np.full(len(v), 4.)])
    if switched:
        y[0, high] = .03; y[1, high] = 4.
    model = RegulatoryNetwork(np.eye(len(v)), **{k: CHEMISTRY[k] for k in ('alpha', 'K', 'tau_g', 'tau_f')})
    profiles = {key: model.classify(y.ravel(), tuple(map(float, key.split('/')))).tolist() for key in THRESHOLDS}
    return dict(time=float(time), ids=list(range(len(v))), addresses=addresses, volumes=v.tolist(),
                paths={'2': dict(amounts=[(y*np.array([v, v, .1*v])).tolist()], concentrations=[y.tolist()])},
                axis_ratio=1.1, polarity=np.zeros((len(v), 3)).tolist(), transport_spectrum=np.zeros(len(v)).tolist(),
                profiles=profiles)


def history(**kwargs):
    return [row(t, **kwargs) for t in 24.+np.arange(81)*.075]


def set_state(r, address, N=None, G=None):
    i = r['addresses'].index(address)
    for block, value in ((0, N), (1, G)):
        if value is not None:
            r['paths']['2']['concentrations'][0][block][i] = value
            r['paths']['2']['amounts'][0][block][i] = value*r['volumes'][i]


def test_family_means_sum_amounts_before_dividing_and_logging():
    r = row(24., birth=True)
    set_state(r, '000000', N=2., G=10.); set_state(r, '000001', N=10., G=2.)
    means = family_values(r)
    assert means.shape == (3, 32)
    np.testing.assert_allclose(means[:, 0], [8., 4., 4.], rtol=0, atol=1e-15)
    assert np.log(means[0, 0]) != pytest.approx(.25*np.log(2)+.75*np.log(10))


@pytest.mark.parametrize('damage', ['missing', 'ancestor_and_child', 'duplicate_id', 'wrong_capacity'])
def test_family_membership_and_capacity_fail_closed(damage):
    r = row(24.)
    if damage == 'missing':
        r['addresses'][0] = '000010'
    elif damage == 'ancestor_and_child':
        r['addresses'][1] = '000000'
    elif damage == 'duplicate_id':
        r['ids'][0] = r['ids'][1]
    else:
        r['paths']['2']['amounts'][0][2][0] *= 2
    with pytest.raises(ValueError):
        family_values(r)


def test_compare_all_families_with_registered_targets_and_high_cue_sign():
    sham = history(); cue = history(switched=True)
    result = compare(cue, sham, row(24.), CHEMISTRY)
    assert result['families'] == list(FAMILIES) and result['targets'] == list(FAMILIES[:16])
    assert len(result['cue_end_scores']) == 32
    expected = (np.log(300)+np.log(400))/np.sqrt(2)
    np.testing.assert_allclose(result['target_cue_end_scores'], expected)
    np.testing.assert_allclose(result['target_late_mean_scores'], expected)
    assert min(result['late_sample_times']) == pytest.approx(29.025)
    assert all(d['profile_course'] == 'switched' for d in result['descendants'])
    assert not result['steady_state_established'] and not result['biological_identity_established']


def test_mixed_generation_uses_explicit_cue_end_ancestor_and_late_motion():
    sham = [row(t, birth=t >= 28.) for t in 24.+np.arange(81)*.075]
    cue = [row(t, birth=t >= 28., switched=True) for t in 24.+np.arange(81)*.075]
    for r in cue:
        if r['time'] >= 29.:
            set_state(r, '000000', N=.03*np.exp(.1*(r['time']-29.)))
    result = compare(cue, sham, row(24.), CHEMISTRY)
    child = next(d for d in result['descendants'] if d['address'] == '000000')
    assert child['cue_end_address'] == '00000' and child['profile_course'] == 'switched'
    assert child['late_log_NG_range'] > .09 and child['response_unfinished']
    assert np.array(result['late_family_log_NG_ranges']).shape == (2, 32)
    assert result['late_family_log_NG_ranges'][0][0] > 0


def test_returned_and_intermediate_are_not_forced_into_switch_categories():
    cue = history(switched=True)
    for r in cue:
        if r['time'] >= 29.:
            set_state(r, FAMILIES[0], N=9., G=.01)
            set_state(r, FAMILIES[1], N=4., G=.5)
    result = compare(cue, history(), row(24.), CHEMISTRY)
    courses = {d['address']: d['profile_course'] for d in result['descendants']}
    assert courses[FAMILIES[0]] == 'returned'
    assert courses[FAMILIES[1]] == 'mixed_intermediate'


def test_missing_late_homologues_are_excluded_and_reported():
    cue = [row(t, birth=t >= 29.4, switched=True) for t in 24.+np.arange(81)*.075]
    sham = [row(t, birth=t >= 29.55) for t in 24.+np.arange(81)*.075]
    result = compare(cue, sham, row(24.), CHEMISTRY)
    children = [d for d in result['descendants'] if len(d['address']) == 6]
    assert len(children) == 2
    assert all(d['missing_late_homologues'] > 0 and d['profile_course'] == 'unmatched' for d in children)


@pytest.mark.parametrize('damage', ['time', 'missing_sample', 'source_ambiguous', 'wrong_eta'])
def test_compare_rejects_unaligned_or_undeclared_inputs(damage):
    cue = history(); sham = history(); source = row(24.); chemistry = dict(CHEMISTRY)
    if damage == 'time':
        cue[1]['time'] += .001
    elif damage == 'missing_sample':
        sham.pop()
    elif damage == 'source_ambiguous':
        set_state(source, FAMILIES[0], N=4., G=.5)
    else:
        chemistry['eta'] = .2
    with pytest.raises(ValueError):
        compare(cue, sham, source, chemistry)


def test_clock_identical_histories_are_fully_qualified():
    result = clock_pair(history(), history(), LIMITS)
    assert result['passed'] and result['cell_specific_claims_qualified']
    assert result['homologous_log'] == 0 and not result['unmatched']


def test_clock_birth_mismatch_can_pass_aggregate_but_never_cellwise():
    first = history(); second = deepcopy(first)
    second[40] = row(27., birth=True)
    permissive = dict(LIMITS, chemical_distribution_log=1., contrast_absolute=1.)
    result = clock_pair(first, second, permissive)
    assert result['passed'] and not result['cell_specific_claims_qualified']
    assert result['homologous_log'] == 0
    assert result['errors']['unmatched_observations'] == 1
    assert result['unmatched'][0]['first'] == ['00000']
    assert result['unmatched'][0]['second'] == ['000000', '000001']


def test_clock_profile_disagreement_is_not_hidden_by_small_continuous_error():
    first = history(); second = deepcopy(first)
    second[45]['profiles'][THRESHOLDS[0]][0] = 0
    result = clock_pair(first, second, LIMITS)
    assert result['passed'] and result['profile_disagreements'] == 1
    assert not result['cell_specific_claims_qualified']


def test_clock_continuous_disagreement_fails_when_threshold_is_exceeded():
    first = history(); second = deepcopy(first)
    for r in second:
        set_state(r, FAMILIES[0], N=8.)
    result = clock_pair(first, second, LIMITS)
    assert not result['passed'] and not result['cell_specific_claims_qualified']
    assert result['homologous_log'] == pytest.approx(np.log(9/8))
