import numpy as np
import pytest

from benchmarks.stage_response.progenitor_matched_erk import specifications
from benchmarks.stage_response.progenitor_matched_erk_score import paired_interval, response, two_way


def test_depletions_keep_same_cells_and_match_mean_including_control():
    classes = np.array(list('CNGNGCNG'))
    gains = np.linspace(.7, 1.3, len(classes))
    cases = {k: (idx, g) for k, idx, g in specifications(classes, gains)}
    for target, removed in [('N', [1, 3]), ('G', [2, 4])]:
        ids = np.delete(np.arange(len(classes)), removed)
        for arm in ('variable', 'unit', 'mean'):
            np.testing.assert_array_equal(cases[arm+'_'+target][0], ids)
        assert np.all(cases['mean_'+target][1] == gains[ids].mean())
        assert np.all(cases['mean_sham_'+target][1] == gains[ids].mean())
        np.testing.assert_array_equal(cases['variable_'+target][1], gains[ids])


def test_sham_gain_switch_does_not_count_as_replenishment():
    start = np.array(list('CCNGNG'))
    keep = np.array([0, 1, 3, 5])
    sham = np.array(list('NCNGNG'))
    no_response = response(start, keep, np.array(list('NCGG')), sham, 'N')
    assert no_response['raw_direction'] and not no_response['direction']
    response_to_removal = response(start, keep, np.array(list('NNGG')), sham, 'N')
    assert response_to_removal['direction']
    assert response_to_removal['original_closed'] == 1
    assert response_to_removal['adjusted_closed'] == pytest.approx(.8)


def test_opposite_recruitment_or_zero_initial_gap():
    start = np.array(list('CCNNNGG'))
    keep = np.array([0, 1, 4, 5, 6])
    mixed = response(start, keep, np.array(list('NGNGG')), start, 'N')
    assert mixed['new_opposite'] == 1 and not mixed['direction']
    neutral = response(np.array(list('NNNC')), np.array([2, 3]), np.array(list('NG')),
                       np.array(list('NNNC')), 'N')
    assert neutral['start_gap'] == 0 and 'original_closed' not in neutral


def test_two_way_retains_baseline_eligibility_and_clusters_by_history():
    cases = {'G': {(0, 1): {'direction': True}, (0, 2): {'direction': True}},
             'N': {(0, 1): {'direction': False}, (0, 2): {'direction': None}}}
    assert two_way(cases, 'direction') == {(0, 1): False}
    differences = {(0, 0): 1., (1, 0): -1., (0, 1): .5}
    draws = np.array([[0, 0], [1, 1], [0, 1]])
    value = paired_interval(differences, draws, np.nanmean)
    assert value['histories'] == 2 and value['estimate'] == pytest.approx(1/6)
