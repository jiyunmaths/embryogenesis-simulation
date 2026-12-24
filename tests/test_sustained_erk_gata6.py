import numpy as np
import pytest

from benchmarks.stage_response.sustained_erk_gata6 import auc, forecast, trajectory_features


def test_duration_weights_edges_and_distinguishes_runs_from_separate_episodes():
    ranks = [-1., .5, .5, .5, 0., .1, -1., -1., -1., -1., -1., -1., .3]
    result = trajectory_features(ranks)
    assert result['duration'] == 22.5
    assert result['longest_run'] == 10
    assert result['early'] == -1 and result['minute60'] == .3
    assert trajectory_features([0.]*13)['duration'] == 0
    assert trajectory_features([1.]*13)['longest_run'] == 60
    with pytest.raises(ValueError):
        trajectory_features([1.]*12)


def test_fitting_is_independent_of_other_cells_in_the_heldout_fold():
    stage = np.tile([0,0,1,1], 3)
    y = np.tile([0,1,0,1], 3)
    x = np.linspace(-1.,1.,12)[:,None]
    w = np.ones(12)/4
    train = np.arange(12)<8
    initial = forecast(stage, x, y, w, train)
    x[-1] = -1000.
    y[~train] = 1-y[~train]
    changed = forecast(stage, x, y, w, train)
    np.testing.assert_allclose(changed[:-1],initial[:-1])
    assert auc(np.array([1,0,0]),np.array([.5,.5,.2])) == .75
    assert auc(np.array([1,1]),np.array([.1,.3])) is None
