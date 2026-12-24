from dataclasses import replace

import numpy as np
import pytest

from benchmarks.stage_response.sister_nanog_neighbor import Pair, observation, summarize


def test_only_upper_quartile_can_be_the_nearest_source():
    trace = np.zeros((2, 9, 2))
    trace[:, 0, :] = [[4., 8.], [3., 6.]]
    trace[:, 8, 1] = [7., 3.]
    neighbors = np.zeros((8, 3))
    neighbors[:, 0] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 4., 12.]
    p = Pair('movie', 'm', ['a', 'b'], 5, False, trace, np.array([2., 2.]),
             np.array([[0., 0., 0.], [7., 0., 0.]]), np.arange(8), neighbors,
             np.arange(8.), [], 1., 8)
    result = observation(p)
    assert result['selected_sources'] == [[6], [6]]
    assert result['distance'] == [4., 3.]
    assert result['delta_change'] == 1.
    assert result['distance_log2_ratio'] < 0
    tied = replace(p, focal_xyz=np.array([[1., 0., 0.], [7., 0., 0.]]))
    assert observation(tied)['distance_log2_ratio'] == 0
    with pytest.raises(ValueError, match='No pairs'):
        summarize([observation(tied)])


def test_baseline_adjusted_comparison_is_invariant_to_daughter_order():
    rng = np.random.default_rng(71)
    rows, reversed_rows = [], []
    for i in range(18):
        exposure, n, g = rng.normal(size=3)
        change = .4*np.sign(exposure) + .3*n + .2*g
        for records, s in [(rows, 1), (reversed_rows, -1)]:
            records.append(dict(embryo='a' if i<6 else 'b', distance_log2_ratio=s*exposure,
                                delta_start=[s*n, s*g], delta_change=s*change,
                                delta_later=s*(g+change), change_raw_G=[s*change/2, -s*change/2],
                                selected_sources=[[1], [2]]))
    direct = summarize(rows)
    swapped = summarize(reversed_rows)
    assert direct['adjusted_near_minus_far'] == pytest.approx(.4)
    assert direct['baseline_and_optional_coefficients'] == pytest.approx([.3, .2])
    for key in ['wins', 'near_rise_and_win', 'adjusted_near_minus_far', 'gradient_per_halving']:
        assert swapped[key] == pytest.approx(direct[key])
