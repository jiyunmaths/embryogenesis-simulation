import numpy as np
import pytest

from embryo.curved_contact_transport import integrate_midpoint, integrate_radau


def contact_geometry(t):
    # The middle interval is a resolved gap in the supplied geometry. Its
    # two cell-medium faces remain open; t=.3/.7 status is not inferred.
    capacities = np.array([1.0, 2.0, 0.5])
    direct = 1.0 if t < .3 or t > .7 else 0.0
    return capacities, np.array([[0., direct, 1.], [direct, 0., 1.], [1., 1., 0.]])


def run(solver, *, cell=1., medium=0., dt=10., geometry=contact_geometry):
    return solver(geometry, [1., 0., 0.], (0., 1.), dt, (.3, .7), n_cells=2,
                  cell_permeability=cell, medium_permeability=medium)


def test_unaligned_large_step_is_split_and_gap_has_zero_direct_transfer():
    result = run(integrate_midpoint)
    assert np.allclose(result['times'], [0., .3, .7, 1.])
    assert result['conductances'][1, 0, 1] == 0.
    assert result['transfers'][1, 0, 1] == 0.
    assert np.array_equal(result['transfers'][1], np.zeros((3, 3)))
    assert result['transfers'][0, 0, 1] > 0.
    assert result['transfers'][2, 0, 1] > 0.
    assert np.allclose(result['amounts'].sum(axis=1), 1., atol=1e-14)
    assert np.min(result['amounts']) >= 0
    assert np.allclose(np.diff(result['amounts'], axis=0), -result['transfers'].sum(axis=2), atol=1e-14)
    assert np.allclose(result['transfers'], -result['transfers'].transpose(0, 2, 1), atol=1e-14)
    reference = run(integrate_radau)
    assert np.allclose(result['amounts'], reference['amounts'], atol=2e-11)
    assert np.allclose(result['transfers'], reference['transfers'], atol=2e-11)


def test_finite_medium_transits_gap_without_direct_pair_transfer():
    result = run(integrate_midpoint, cell=0., medium=1., dt=.025)
    gap = (result['times'][:-1] >= .3) & (result['times'][1:] <= .7)
    assert result['amounts'][-1, 1] > 0.
    assert np.all(result['transfers'][gap, 0, 1] == 0.)
    assert result['transfers'][:, 0, 2].sum() > 0.
    assert result['transfers'][:, 2, 1].sum() > 0.
    assert np.allclose(result['amounts'].sum(axis=1), 1., atol=2e-14)
    zero = run(integrate_midpoint, cell=0., medium=0.)
    assert np.array_equal(zero['amounts'], np.tile([1., 0., 0.], (4, 1)))
    assert np.array_equal(zero['transfers'], np.zeros((3, 3, 3)))


def test_time_varying_geometry_refines_toward_radau():
    def geometry(t):
        capacity = np.array([1.+.1*t, 2.-.2*t, .5])
        area = np.array([[0., 1.+.5*np.sin(3*t), .8],
                         [1.+.5*np.sin(3*t), 0., .5], [.8, .5, 0.]])
        return capacity, area
    kwargs = dict(n_cells=2, cell_permeability=.7, medium_permeability=.3)
    ref = integrate_radau(geometry, [1., .2, 0.], (0., 1.), .01, (.37,), **kwargs)
    errors = []
    for dt in (.1, .05, .025):
        result = integrate_midpoint(geometry, [1., .2, 0.], (0., 1.), dt, (.37,), **kwargs)
        errors.append(np.max(np.abs(result['amounts'][-1]-ref['amounts'][-1])))
        assert np.max(abs(result['amounts'].sum(axis=1)-1.2)) < 1e-13
    assert errors[2] < errors[1] < errors[0]
    assert errors[0]/errors[1] > 2.5
    assert errors[1]/errors[2] > 2.5


def test_radau_common_observations_match_exact_and_are_continuous_at_events():
    observations = np.array([0., .12, .3, .44, .7, .83, 1.])
    result = integrate_radau(contact_geometry, [1., 0., 0.], (0., 1.), .09, (.3, .7),
                             n_cells=2, cell_permeability=1., medium_permeability=0.,
                             observation_times=observations)
    # Direct contact exchanges between volumes 1 and 2; time spent in the
    # gap does not contribute to the decaying concentration difference.
    active_time = np.minimum(observations, .3) + np.maximum(observations-.7, 0.)
    first = (1. + 2.*np.exp(-1.5*active_time))/3.
    expected = np.column_stack((first, 1.-first, np.zeros_like(first)))
    assert np.array_equal(result['observed_times'], observations)
    assert np.allclose(result['observed_amounts'], expected, atol=3e-11)
    assert np.allclose(result['observed_amounts'][[0, 2, 4, 6]], result['amounts'], atol=1e-13)
    assert np.allclose(result['observed_amounts'][2], result['observed_amounts'][4], atol=1e-13)


@pytest.mark.parametrize('observations', [(-.1,), (1.1,), (.3, .3), (.7, .3), (np.nan,)])
def test_invalid_radau_observations_are_rejected(observations):
    with pytest.raises(ValueError):
        integrate_radau(contact_geometry, [1., 0., 0.], (0., 1.), .1, (.3, .7),
                        n_cells=2, cell_permeability=1., medium_permeability=0.,
                        observation_times=observations)


@pytest.mark.parametrize('events', [(0.,), (.3, .3), (.7, .3), (1.,), (np.nan,)])
def test_bad_event_lists_rejected(events):
    with pytest.raises(ValueError):
        integrate_midpoint(contact_geometry, [1., 0., 0.], (0., 1.), .1, events,
                           n_cells=2, cell_permeability=1., medium_permeability=0.)


def test_bad_geometry_and_permeability_are_rejected():
    def invalid(t):
        return [1., 1., 1.], [[0., 1., 0.], [0., 0., 0.], [0., 0., 0.]]
    with pytest.raises(ValueError):
        run(integrate_midpoint, geometry=invalid)
    with pytest.raises(ValueError):
        run(integrate_midpoint, cell=-1.)
