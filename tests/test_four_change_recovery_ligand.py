import numpy as np

from benchmarks.stage_response.four_change_recovery_ligand import equivalent_constant


def test_constant_matches_each_history_input_on_left_endpoints():
    kd = 1.
    # The last concentration is stored for comparisons but never drives another update.
    drive = np.array([[0., 2.], [3., 2.], [100., 200.]])
    constant = equivalent_constant(drive, kd)
    np.testing.assert_allclose(constant, [.6, 2.])
    assert constant[0] != drive[:-1, 0].mean()
