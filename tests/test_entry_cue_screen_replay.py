import numpy as np

from benchmarks.stage_response.entry_cue_part_b_screen_replay import subdivide


def test_reference_subdivision_preserves_native_knots_and_contact_symmetry():
    t = np.array([0., .25, 1.])
    graph = np.array([[[0., s], [s, 0.]] for s in (1., 2., 1.)])
    fine = subdivide(graph, 16)
    np.testing.assert_array_equal(subdivide(t, 16)[::16], t)
    np.testing.assert_array_equal(fine[::16], graph)
    np.testing.assert_array_equal(fine[:, 0, 1], fine[:, 1, 0])
    np.testing.assert_array_equal(fine[8], (graph[0] + graph[1])/2)
