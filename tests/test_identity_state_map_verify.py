"""Prevent representational duplicates from being counted as new profiles."""
import numpy as np
from benchmarks.stage_response.identity_state_map_verify import canonical, coverage


def test_identical_profile_groups_merge_independently_of_label_order():
    B = np.array([2., 2., 5., 1.])
    N = [0., 1.8, 1., .1]
    G = [1.8, .1, 4., .4]
    three = canonical([4, 8, 4], [G, N, G], .06, B, 1e-5)
    two = canonical([8, 8], [N, G], .06, B, 1e-5)
    assert three == two
    assert three['counts'] == [8, 8]


def test_finite_grid_disagreement_is_retained_not_called_absence():
    stages = dict(primary=dict(roots=[[.1, .8]]), refinement=dict(roots=[[.1, .8], [.7, .2]]))
    assert coverage(stages, 1e-5) == dict(primary_only=0, refinement_only=1)
    shifted = dict(primary=dict(roots=[[.1, .8]]), refinement=dict(roots=[[.1000001, .8000001]]))
    assert coverage(shifted, 1e-5) == dict(primary_only=0, refinement_only=0)
