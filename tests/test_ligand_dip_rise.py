import numpy as np

from benchmarks.stage_response.ligand_dip_rise import split_indices, stimulus


def test_components_retain_each_historys_own_clock_and_reconstruct_the_source():
    source = np.array([[4., 3.], [2., 2.], [3., 3.], [5., 4.], [6., 4.]])
    trough, crossing = split_indices(source)
    np.testing.assert_array_equal(trough, [1, 1])
    np.testing.assert_array_equal(crossing, [3, 2])
    dip = stimulus(source, "dip")
    rise = stimulus(source, "rise")
    np.testing.assert_array_equal(dip, [[4,3], [2,2], [3,3], [4,3], [4,3]])
    np.testing.assert_array_equal(rise, [[4,3], [4,3], [4,3], [5,4], [6,4]])
    before = np.arange(len(source))[:, None] < crossing
    np.testing.assert_array_equal(np.where(before, dip, rise), stimulus(source, "sequence"))
    np.testing.assert_array_equal(stimulus(source, "flat"), np.tile(source[0], (len(source), 1)))
