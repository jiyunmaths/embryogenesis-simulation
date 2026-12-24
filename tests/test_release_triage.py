import math

import pytest

from embryo import release_triage as rt


def test_classify_labels():
    assert rt.classify([5, 4, 3], near=1) == rt.EMPIRICAL_POSITIVE
    assert rt.classify([5, 0.5, 3], near=1) == rt.NEAR_RELEASE
    assert rt.classify([5, 2, -1], near=1) == rt.SAMPLED_SIGN_CHANGE
    assert rt.classify([5, 0.0, 3], near=1) == rt.SAMPLED_SIGN_CHANGE
    with pytest.raises(ValueError):
        rt.classify([0, 1, 2], near=1)
    with pytest.raises(ValueError):
        rt.classify([1, math.nan], near=1)
    with pytest.raises(ValueError):
        rt.classify([1, 2], near=0)


def _linear_step(slope):
    # state is (t, r); reaction decreases linearly
    def step(state, s):
        t, r = state
        return (t+s, r+slope*s), r+slope*s
    return step


def test_first_sign_change_and_bisection():
    step = _linear_step(-4.0)
    k, start, reactions = rt.first_sign_change(step, (0.0, 1.0), 0.5, 8)
    assert k == 3 and start[0] == pytest.approx(0.1875)
    lo, hi, rlo, rhi, n = rt.bisect_step(step, start, 0.5/8, 1e-12)
    assert hi - lo <= 1e-12 and rlo > 0 >= rhi
    assert start[0] + lo == pytest.approx(0.25, abs=1e-11)


def test_no_sign_change_and_hidden_dip_is_not_claimed():
    k, _, reactions = rt.first_sign_change(_linear_step(-1.0), (0.0, 1.0), 0.5, 4)
    assert k is None and min(reactions) > 0
    # A dip between samples is invisible to sampling: classify stays positive.
    assert rt.classify([1.0, 0.9, 1.0], near=0.5) == rt.EMPIRICAL_POSITIVE


def test_bisect_requires_sign_change():
    with pytest.raises(ValueError):
        rt.bisect_step(_linear_step(-1.0), (0.0, 1.0), 0.1, 1e-9)
