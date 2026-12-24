"""Tests of `gene_rate_scale`: a uniform factor on the intracellular N and G rates.

The factor comes from the measured NANOG protein half-life (2.3 h, Abranches et al.
2013) against the model's division clock; see
reviews/2026-12-19-claude-nanog-gata6-rates/result.md.  It must scale the gene rows
only, leaving extracellular secretion, decay, uptake and exchange on their own clock,
and it must be neutral at 1 so the frozen configuration is reproduced exactly.
"""
import numpy as np
import pytest
from scipy.optimize._numdiff import approx_derivative

from embryo import live_cavity as lc
from embryo import pocket_body as pb
from embryo.extracellular_amount import AmountRegulatoryNetwork

ref = lc.ref
F = 0.4822                                  # 1.6 h / (2.3 h / ln 2)


def net(scale=1.):
    return AmountRegulatoryNetwork([1., 1.4], [.2, .35, .25],
        [[0, 1, .3], [1, 0, .6], [.3, .6, 0]], np.array([0, 2]), [.2, .25], [.1, .125], .5, .2,
        tau_g=.3, tau_f=.4, gene_rate_scale=scale)


def routed(scale=1.):
    m = pb.RoutedNetwork([1., 1.4], [.2, .35, .25],
        [[0, 1, .3], [1, 0, .6], [.3, .6, 0]], np.array([0, 2]), [.2, .25], [.1, .125], .5, .2,
        tau_g=.3, tau_f=.4, gene_rate_scale=scale)
    m.with_route(np.eye(3)[:, :2], np.eye(3)[:2])
    return m


STATE = np.array([2., 7., .8, .1, 3., 8., 2.])


# -- neutrality -------------------------------------------------------------

def test_default_is_neutral_everywhere():
    assert lc.LiveCavityParams().gene_rate_scale == 1.
    assert lc.LiveCavityParams.lens(body_fraction=.8).gene_rate_scale == 1.
    assert net().gene_rate_scale == 1.
    assert lc.kinetics(np.array([1.]), np.array([[.2, .1]]), np.zeros((1, 1)),
                       np.array([.3])).gene_rate_scale == 1.
    # the shared parameter contract with the concentration-coordinate hierarchy is untouched
    assert set(net(F).parameters) == {"alpha", "K", "tau_g", "tau_f"}


def test_scale_one_reproduces_the_unscaled_vector_field_exactly():
    a = net().amounts(STATE)
    np.testing.assert_array_equal(net(1.).rhs(a), net().rhs(a))
    np.testing.assert_array_equal(net(1.).jacobian(a), net().jacobian(a))


# -- the invariant: gene rows scale, ligand rows do not ---------------------

@pytest.mark.parametrize("build", [net, routed])
def test_gene_rows_scale_and_ligand_rows_do_not(build):
    base, slow = build(1.), build(F)
    a = base.amounts(STATE)
    r0, r1 = base.rhs(a), slow.rhs(a)
    k = 2*base.n
    np.testing.assert_allclose(r1[:k], F*r0[:k], rtol=0, atol=1e-14)
    np.testing.assert_array_equal(r1[k:], r0[k:])


@pytest.mark.parametrize("build", [net, routed])
def test_jacobian_matches_finite_differences_when_scaled(build):
    """Catches scaling a Jacobian row's divisor along with its numerator."""
    m = build(F)
    a = m.amounts(STATE)
    np.testing.assert_allclose(m.jacobian(a), approx_derivative(m.rhs, a), rtol=3e-7, atol=3e-8)


def test_with_geometry_carries_the_scale():
    m = net(F).with_geometry(volumes=np.array([1.2, 1.6]))
    assert m.gene_rate_scale == pytest.approx(F)


@pytest.mark.parametrize("bad", [0., -1., np.nan, np.inf])
def test_rejects_non_positive_or_non_finite(bad):
    with pytest.raises(ValueError, match="gene rate scale"):
        net(bad)


# -- a real integration step, not just the algebra -------------------------

def integrate(scale, dt=.4):
    m = net(scale)
    packed = np.r_[m.amounts(STATE), np.zeros(3)]
    _, traj = ref.integrate_grn_interval(m, packed, 0., dt, None, ("BDF", 1e-10, 1e-12))
    return traj[:-3, -1]


def test_integration_step_slows_the_genes_towards_their_unscaled_start():
    """An implicit solver uses the Jacobian, so a wrong Jacobian shows up here."""
    start = net().amounts(STATE)
    fast, slow = integrate(1.), integrate(F)
    k = 2*net().n
    moved_fast = np.abs(fast[:k]-start[:k])
    moved_slow = np.abs(slow[:k]-start[:k])
    assert np.all(moved_slow < moved_fast)


def test_short_step_displacement_is_proportional_to_the_factor():
    """Only in the linear regime: over dt = 0.4 GATA6 (tau_g = 0.3) is far past it."""
    start = net().amounts(STATE)
    k = 2*net().n
    moved_fast = np.abs(integrate(1., dt=2e-3)[:k]-start[:k])
    moved_slow = np.abs(integrate(F, dt=2e-3)[:k]-start[:k])
    np.testing.assert_allclose(moved_slow/moved_fast, F, rtol=2e-2)


def test_integration_step_is_identical_at_scale_one():
    np.testing.assert_array_equal(integrate(1.), integrate(1.))
    m = net()
    packed = np.r_[m.amounts(STATE), np.zeros(3)]
    _, traj = ref.integrate_grn_interval(m, packed, 0., .4, None, ("BDF", 1e-10, 1e-12))
    np.testing.assert_array_equal(integrate(1.), traj[:-3, -1])


# -- the model option reaches the network ----------------------------------

def test_param_reaches_the_network():
    m = pb.BodyCavity(lc.LiveCavityParams.lens(body_fraction=.8, gene_rate_scale=F))
    assert m.p.gene_rate_scale == pytest.approx(F)
    m.grn_options = {"gene_rate_scale": F}
    built = lc.kinetics(np.array([1.]), np.array([[.2, .1]]), np.zeros((1, 1)),
                        np.array([.3]), **m.grn_options)
    assert built.gene_rate_scale == pytest.approx(F)
