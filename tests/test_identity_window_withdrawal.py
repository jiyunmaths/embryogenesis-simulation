import numpy as np

from benchmarks.stage_response import identity_window_withdrawal as W


def test_source_is_continuous_at_ramp_end_and_integral_is_correct():
    assert W.source(0, 'hold') == W.SOURCE
    assert W.source(0, 'abrupt') == 0
    assert W.source(W.RAMP, 'ramp') == 0
    times = np.linspace(0, 1200, 24001)
    for arm in W.CONDITIONS:
        sampled = np.array([W.source(t, arm) for t in times])
        numerical = np.trapezoid(sampled, times)
        assert abs(numerical - W.source_integral(1200, arm)) < 1e-10


def test_thresholds_include_boundaries_and_leave_other_states_unresolved():
    assert W.boxes([1.8, 1.4, 1.7], [.2, .6, .4]).tolist() == [1, 2, 0]
    assert W.original_types([1.8, 1.7, .2], [.1, .8, 1.7]).tolist() == [1, 1, -1]


def test_perturbation_does_not_change_ligand_and_resets_only_counters():
    y = np.tile([1.6, .8, 2., .3], W.N).tolist() + [.06, 9., 8.]
    plus = W.apply_perturbation(y, 'Gup_Ndown')
    minus = W.apply_perturbation(y, 'Gdown_Nup')
    assert plus[64] == minus[64] == .06
    assert np.all(plus[-2:] == 0) and np.all(minus[-2:] == 0)
    assert plus[0] == 1.6*1.01 and minus[1] == .8*1.01
    assert plus[2] == minus[2] == 2. and plus[3] == minus[3] == .3


def test_window_is_a_trapezoidal_time_average():
    y = np.zeros((241, 1))
    y[118:121, 0] = [0, 2, 0]
    assert W.mean_window(y, 600)[0] == 1
    assert W.mean_window(y, 0)[0] == 0
