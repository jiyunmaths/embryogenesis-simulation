import numpy as np

from benchmarks.stage_response.identity_mode_ramp import solve_segments


def test_segmented_solver_tracks_solution_across_forcing_kink():
    def rhs(t, y):
        return np.array([1.0 if t < 100.0 else 2.0])

    result = solve_segments(rhs, None, np.array([0.0]), 'Radau', t_end=104.0)
    expected = result['times'] + np.maximum(result['times'] - 100.0, 0.0)
    np.testing.assert_allclose(result['state'][:, 0], expected, atol=2e-7)
    assert np.all(np.diff(result['internal_times']) > 0)
    assert result['internal_times'][-1] == 104.0
