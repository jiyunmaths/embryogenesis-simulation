import numpy as np

from benchmarks.stage_response.progenitor_matched_erk_settling import check_trajectory, window


class OneCell:
    n = 1

    def scale(self):
        return np.ones(5)

    def physical_rhs(self, row):
        return np.array([row[2], 0., 0., 0., 0.])


def test_window_checks_the_interior_and_ignores_integral_drift():
    times = np.arange(600., 805., 5.)
    path = np.zeros((len(times), 7))
    path[:, -2:] = times[:, None]
    # A change outside the trailing window does not affect the decision.
    path[1, 2] = .1
    assert window(OneCell(), times, path)['settled']
    # A nonstationary interior sample is detectable even with an identical endpoint.
    path[-5, 2] = 2e-6
    stats = window(OneCell(), times, path)
    assert not stats['settled'] and stats['rate'] == stats['span'] == 2e-6
    path[-5, 2] = 0.
    path[-8, 0] = .01
    stats = window(OneCell(), times, path)
    assert stats['rate'] == 0 and stats['constant_classes'] and not stats['settled']


def test_restart_carries_the_ligand_budget_from_the_initial_operation():
    initial = np.array([0., 0., 0., 0., .25, 0., 0.])
    start = np.array([0., 0., 0., 0., .5, 33.25, 33.])
    end = np.array([0., 0., 0., 0., .625, 36.5, 36.125])
    times = np.array([600., 605.])
    stats = check_trajectory(OneCell(), times, np.array([start, end]), initial)
    assert stats['budget'] == stats['block_budget'] == 0
    # A common offset error in production preserves block increments but violates the full budget.
    path = np.array([start, end])
    path[:, -2] += .125
    stats = check_trajectory(OneCell(), times, path, initial)
    assert stats['budget'] == .125 and stats['block_budget'] == 0
