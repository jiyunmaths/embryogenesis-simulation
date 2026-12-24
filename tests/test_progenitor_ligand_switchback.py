import numpy as np

from benchmarks.stage_response.progenitor_ligand_switchback import refine, sample_path


def test_switch_preserves_intracellular_state_and_uses_absolute_clock():
    def prefix(t):
        return np.tile(2*t, (4, 1))

    def original_tail(t):
        return np.tile(6 + .5*(t-3), (4, 1))

    clock = np.array([0., 2., 3., 5.])
    states = sample_path(prefix, original_tail, 3., clock)
    np.testing.assert_equal(states[:, 0], [0., 4., 6., 7.])
    np.testing.assert_equal(sample_path(prefix, None, np.inf, clock)[:, 0], 2*clock)


def test_bracket_each_change_even_if_responsiveness_is_lost():
    good = lambda t: 1.4 <= t < 5.2
    brackets = refine([0., 2., 4., 8.], good)
    assert len(brackets) == 2
    for (left, right), threshold in zip(brackets, [1.4, 5.2]):
        assert left < threshold <= right and right-left <= .25
        assert good(left) != good(right)
