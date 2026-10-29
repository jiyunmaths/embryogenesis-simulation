from dataclasses import replace

import numpy as np
import pytest

from embryo.mechanics_float64_reference import geometry, rhs
from embryo.mechanics_screen import Observables, combined, force_basis, moran, moran_rate, weights
from embryo.model import Config


def tissue():
    c = Config(grid=18, extent=1.4, interface_width=.16, graph_contact_cutoff=.01)
    axis = (np.arange(c.grid)+.5)*(2*c.extent/c.grid)-c.extent
    xyz = np.stack(np.meshgrid(axis, axis, axis, indexing='ij'))
    centers = np.array([[-.46, -.12, .0], [-.08, .34, .06], [.36, -.20, -.12], [.64, .16, .16]])
    phi = np.array([.5*(1-np.tanh((np.linalg.norm(xyz-v[:, None, None, None], axis=0)-.37)/.14))
                    for v in centers])
    activator = np.array([.05, 1.4, .11, 1.2])
    polarity = np.array([[.3, .1, 0], [0, .4, 0], [0, 0, -.4], [.2, -.3, .1]])
    target, _ = geometry(phi, 2*c.extent/c.grid, c.extent)
    return c, phi, activator, polarity, target


def test_force_decomposition_includes_tension_polarity_cross_term():
    c, phi, a, p, target = tissue()
    basis = force_basis(phi, a, p, target, c)
    for cg, ca, chi in [(0, 0, 0), (.25, .35, .35), (.9, .9, .7), (.6, .65, .35)]:
        expected = rhs(phi, a, p, target, replace(c, fate_tension=cg, fate_adhesion=ca, polarity_tension=chi))
        np.testing.assert_allclose(combined(basis, weights(cg, ca, chi)), expected, atol=3e-14, rtol=5e-13)
    assert abs(basis[4]).max() > .01


def test_geometry_derivatives_match_nonlinear_perturbation():
    c, phi, a, p, target = tissue()
    o = Observables(phi, np.log(a), c)
    f = combined(force_basis(phi, a, p, target, c), weights(.6, .65, .35))
    derivative, arrays = o.derivative(f)
    eps = 1e-6
    minus = Observables(phi-eps*f, np.log(a), c)
    plus = Observables(phi+eps*f, np.log(a), c)
    assert np.array_equal(o.support, plus.support)
    assert np.array_equal(o.support, minus.support)
    for k in derivative:
        numerical = (plus.values()[k]-minus.values()[k])/(2*eps)
        np.testing.assert_allclose(derivative[k], numerical, rtol=2e-6, atol=1e-9)
    for key in ('volumes', 'centers', 'covariance'):
        numerical = (getattr(plus, key)-getattr(minus, key))/(2*eps)
        np.testing.assert_allclose(arrays[key], numerical, rtol=2e-5, atol=1e-9)


def test_moran_uniform_edge_rescaling_cannot_create_clustering():
    g = np.array([[0., 2., 0., 0.], [2., 0., 1., 0.], [0., 1., 0., 2.], [0., 0., 2., 0.]])
    grouped, alternating = np.array([-1., -1., 1., 1.]), np.array([-1., 1., -1., 1.])
    assert moran(g, grouped) > 0
    assert moran(g, alternating) < 0
    assert abs(moran_rate(g, 2*g, grouped)) < 1e-14
    np.testing.assert_allclose(moran(g, np.stack([grouped, alternating])), [.6, -1.])
    order = np.array([3, 1, 0, 2])
    assert moran(g[np.ix_(order, order)], grouped[order]) == moran(g, grouped)


@pytest.mark.parametrize('point', [(1, 0, 0), (-.1, 0, 0), (0, 0, 1.2), (0, np.nan, 0)])
def test_original_law_coefficients_stay_in_admissible_config_range(point):
    with pytest.raises(ValueError):
        weights(*point)


def test_moran_rejects_undefined_statistics():
    with pytest.raises(ValueError):
        moran(np.zeros((2, 2)), np.arange(2.))
    with pytest.raises(ValueError):
        moran(np.ones((2, 2))-np.eye(2), np.ones(2))
