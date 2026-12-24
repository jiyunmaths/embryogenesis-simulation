import numpy as np

from benchmarks.stage_response.ligand_climb_plateau import arrival
from benchmarks.stage_response.ligand_climb_plateau_score import durable_windows, relative_windows


def test_arrival_rejects_a_brief_crossing_using_each_historys_own_level():
    signal = np.ones((27,2))
    signal[1:9,0] = 2.
    signal[14:,0] = 2.
    signal[6:,1] = 3.
    np.testing.assert_array_equal(arrival(signal,np.array([2.,3.]),.90), [14,6])


def test_post_removal_requires_a_complete_window_with_the_same_cells():
    # Every preparation begins its first qualifying episode at read 1.
    series = np.full((58,3,4),3)
    tags = np.tile([0,0,1,1], (3,1))
    series[1:26,0] = tags[0]
    series[1:27,1] = tags[1]
    series[1:40,2] = tags[2]
    series[30:55,1] = tags[1]  # A second, fully post-removal episode.
    windows = durable_windows(series,tags,original=True)
    counts = relative_windows(windows,np.arange(len(series)),np.array([25,10,1]))
    np.testing.assert_array_equal(counts["first_pre"],[True,False,False])
    np.testing.assert_array_equal(counts["first_straddles"],[False,True,False])
    np.testing.assert_array_equal(counts["first_post"],[False,False,True])
    np.testing.assert_array_equal(counts["post"],[False,True,True])
