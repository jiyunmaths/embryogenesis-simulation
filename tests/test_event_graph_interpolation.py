import numpy as np
import pytest

from embryo.event_compartment_replay import EventCompartmentReplay


def test_disappearing_edge_has_exact_zero_at_measured_event_limit():
    # Actual failing interval/edge from the refined stride-four replay.
    times = np.array([2.1009374999999864, 2.251874999999984])
    graphs = np.array([[[0., .006647945758532522],
                        [.006647945758532522, 0.]], np.zeros((2, 2))])
    old, _ = EventCompartmentReplay.interpolate(times[-1], times, graphs)
    assert old.min() < 0
    new = EventCompartmentReplay.interpolate_graph(times[-1], times, graphs)
    np.testing.assert_array_equal(new, graphs[-1])
    np.testing.assert_array_equal(
        EventCompartmentReplay.interpolate_graph(times[0], times, graphs), graphs[0])
    for t in np.linspace(*times, 101):
        g = EventCompartmentReplay.interpolate_graph(t, times, graphs)
        assert np.all(g >= 0)
        np.testing.assert_array_equal(g, g.T)
        expected = np.array([np.interp(t, times, edge) for edge in graphs.reshape(2, -1).T]).reshape(2, 2)
        np.testing.assert_allclose(g, expected, rtol=0, atol=2e-18)


def test_event_limits_allow_only_floating_point_time_roundoff():
    times = np.array([1.2, 1.35])
    graphs = np.array([np.zeros((2, 2)), [[0., 1.], [1., 0.]]])
    for i, direction in [(0, -np.inf), (-1, np.inf)]:
        np.testing.assert_array_equal(EventCompartmentReplay.interpolate_graph(
            np.nextafter(times[i], direction), times, graphs), graphs[i])
    for t in [times[0]-1e-10, times[-1]+1e-10, np.nan, np.inf]:
        with pytest.raises(ValueError, match='extrapolation'):
            EventCompartmentReplay.interpolate_graph(t, times, graphs)
