"""Physical transport/remapping gates independent of regulatory outcomes."""
import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.linalg import expm

from embryo.growing_local_transport import (
    cfl_number, conservative_flow, geometry_receipt, manufactured_convergence,
    ring_geometry,
)


def test_geometry_resolves_centroids_and_distance_weighted_faces():
    v = np.tile([.45, .55], 16)
    geometry = ring_geometry(v)
    distances = np.diff(np.r_[geometry['centers'], geometry['centers'][0]+16])
    assert_allclose(distances, geometry['face_distances'], atol=2e-15, rtol=0)
    assert_allclose(geometry['edge_conductances'], .165, atol=0, rtol=0)
    assert geometry['length'] == 16 and geometry['area'] == 1
    assert np.count_nonzero(geometry['K'] < 0) == 64


def test_fluxes_match_matrix_and_conserve_amount_for_each_preparation():
    v = np.tile([.45, .55], 16)
    geometry = ring_geometry(v)
    F = np.random.default_rng(2842).uniform(.01, 3, (5, 32))
    flow = conservative_flow(F, v, geometry['edge_conductances'])
    assert_allclose(flow, F@geometry['laplacian'].T, atol=5e-16, rtol=5e-16)
    assert_allclose((flow*v).sum(-1), 0, atol=8e-16, rtol=0)
    assert_allclose(v[:, None]*geometry['laplacian'], -geometry['K'], atol=3e-17, rtol=0)
    assert np.array_equal(conservative_flow(np.ones((5, 32)), v, geometry['edge_conductances']), np.zeros((5, 32)))


def test_partition_conserves_each_mother_ligand_and_periodic_face_flux():
    mother_F = np.random.default_rng(2843).uniform(.01, 3, (5, 16))
    daughters = np.repeat(mother_F, 2, axis=-1)
    v = np.tile([.45, .55], 16)
    assert_allclose((daughters*v).reshape(5, 16, 2).sum(-1), mother_F, atol=5e-16, rtol=0)
    g = ring_geometry(v)['edge_conductances']
    faces = g*(np.roll(daughters, -1, axis=-1)-daughters)
    assert np.count_nonzero(faces[:, ::2]) == 0
    assert_allclose(faces[:, 1::2], .165*(np.roll(mother_F, -1, axis=-1)-mother_F), atol=0, rtol=0)


def test_explicit_positive_update_includes_decay_loss_in_cfl_bound():
    v = np.tile([.45, .55], 16)
    geometry = ring_geometry(v)
    g = geometry['edge_conductances']
    assert_allclose(cfl_number(v, g, .00125), .0010197916666666667, atol=3e-19, rtol=0)
    dt = 1 / np.max(.0825+(g+np.roll(g, 1))/v)
    F = np.eye(32)
    updated = F + dt*(conservative_flow(F, v, g)-.0825*F)
    assert updated.min() >= -2e-16
    unsafe = F + dt*1.01*(conservative_flow(F, v, g)-.0825*F)
    assert unsafe.min() < 0


def test_weighted_diffusion_dissipates_energy_and_preserves_mass():
    v = np.tile([.45, .55], 16)
    geometry = ring_geometry(v)
    F = np.random.default_rng(2844).uniform(.1, 2, 32)
    flow = conservative_flow(F, v, geometry['edge_conductances'])
    expected = -np.sum(geometry['edge_conductances']*(np.roll(F, -1)-F)**2)
    assert_allclose(np.sum(v*F*flow), expected, atol=5e-16, rtol=5e-16)
    later = expm(2*geometry['laplacian'])@F
    assert_allclose(v@later, v@F, atol=8e-15, rtol=0)
    assert np.sum(v*later**2) < np.sum(v*F**2)


def test_uniform_ring_matches_physical_diffusion_eigenvalues():
    for n in [16, 32]:
        width = 16/n
        geometry = ring_geometry(np.full(n, width))
        expected = np.sort(-4*.0825/width**2*np.sin(np.pi*np.arange(n)/n)**2)
        eigen_roundoff = 32*np.finfo(float).eps*max(1., abs(expected).max())
        assert_allclose(geometry['transport_eigenvalues'], expected, atol=eigen_roundoff, rtol=0)
        mode = np.sin(2*np.pi*geometry['centers']/16)
        lam = -4*.0825/width**2*np.sin(np.pi/n)**2
        assert_allclose(conservative_flow(mode, geometry['widths'], geometry['edge_conductances']), lam*mode, atol=6e-16, rtol=0)


def test_manufactured_uniform_and_alternating_meshes_converge_without_diffusivity_tuning():
    for row in manufactured_convergence():
        assert row['sizes'] == [16, 32, 64, 128]
        assert np.all(np.diff(row['errors']) < 0)
        assert min(row['orders'][-2:]) > 1.8
        assert max(row['mass_errors']) < 1e-12
        assert min(row['minimum_concentrations']) > 0


def test_receipt_checks_actual_weights_and_both_step_positivity():
    receipt = geometry_receipt(np.tile([.45, .55], 16), .0825, [.000625, .00125], .0825)
    assert max(receipt['cfl_numbers']) < 1
    assert receipt['K_symmetry_error'] == 0
    assert receipt['weighted_symmetry_error'] < 1e-16
    assert receipt['mass_weighted_column_sum_error'] < 1e-16


@pytest.mark.parametrize('widths,D', [([1, 1], .1), ([1, 0, 1], .1), ([1, -1, 1], .1), ([1, np.nan, 1], .1), ([1, 1, 1], -.1)])
def test_invalid_geometries_are_rejected(widths, D):
    with pytest.raises(ValueError):
        ring_geometry(widths, D)
