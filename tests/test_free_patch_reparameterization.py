"""Manufactured variational/ALE fixtures; no saved outcome data are opened."""
import copy

import numpy as np
import pytest

from embryo import free_patch_reparameterization as candidate
from embryo.vertex_complex import tetrahedral_mesh


def mesh(n=4):
    return tetrahedral_mesh(n, q=.6)


def test_triangle_boundary_traction_is_exact_area_first_variation():
    x = np.array([[0., 0., 0.], [2., 0., 0.], [.4, 1., .2]])
    f = np.array([[0, 1, 2]])
    _, gradient = candidate.area_gradient(x, f)
    edge_gradient = np.zeros_like(x)
    for edge, faces in candidate.edge_faces(f).items():
        direction, length = candidate.conormal(x, edge, faces[0])
        edge_gradient[list(edge)] -= .5*length*direction
    np.testing.assert_allclose(edge_gradient, gradient, rtol=0, atol=4e-16)


def test_full_edge_decomposition_includes_curvature_and_matches_energy_gradient():
    z = mesh(); x = z['vertices']; cells, free, shared = z['cell_faces'], z['free_faces'], z['interface_faces']
    result = candidate.mechanics(x, cells, free, shared)
    balance = candidate.rim_balance(x, free, shared)
    np.testing.assert_allclose(sum(balance['loads'].values()), result['gradient'], rtol=0, atol=2e-15)
    assert len(balance['pairs']) == 6 and balance['maximum_raw_facet_rms'] > 0
    # Strong facet-line residual and full pressure-constrained gradient are
    # different finite-mesh quantities; neither is silently replaced.
    assert np.linalg.norm(balance['loads']['interior_crease']) > 0


def test_energy_volume_and_original_physical_velocity_identities():
    z = mesh(); x = z['vertices'].copy(); x[:, 0] *= 1.06; x[:, 1] /= 1.06
    result = candidate.mechanics(x, z['cell_faces'], z['free_faces'], z['interface_faces'])
    direction = np.random.default_rng(91).normal(size=x.shape); direction /= np.linalg.norm(direction)
    epsilon = 1e-6
    energy = lambda y: candidate.mechanics(y, z['cell_faces'], z['free_faces'], z['interface_faces'])['energy']
    fd = (energy(x+epsilon*direction)-energy(x-epsilon*direction))/(2*epsilon)
    assert fd == pytest.approx(float(np.sum(result['gradient']*direction)), abs=2e-8)
    for faces, gradient in zip(z['cell_faces'], result['volume_gradients']):
        fd = (candidate.volume_gradient(x+epsilon*direction, faces)[0]-candidate.volume_gradient(x-epsilon*direction, faces)[0])/(2*epsilon)
        assert fd == pytest.approx(float(np.sum(gradient*direction)), abs=2e-9)
    np.testing.assert_allclose(result['volume_rate'], 0., rtol=0, atol=2e-14)
    assert float(np.sum(result['gradient']*result['velocity'])) == pytest.approx(-result['dissipation'], abs=2e-14)


@pytest.mark.parametrize('strength', [.25, .125, .0625])
def test_free_map_preserves_shared_geometry_and_all_volumes_with_certified_shape_bound(strength):
    z = mesh(6); x = z['vertices'].copy(); saved = x.copy()
    out, record = candidate.candidate_map(x, z['cell_faces'], z['free_faces'], .6203504908994001, strength)
    np.testing.assert_array_equal(x, saved)
    ids = np.unique(np.vstack(list(z['interface_faces'].values())))
    np.testing.assert_array_equal(out[ids], x[ids])
    volumes = np.asarray([candidate.volume_gradient(out, f)[0] for f in z['cell_faces']])
    np.testing.assert_allclose(volumes, z['target_volumes'], rtol=0, atol=2.1e-13)
    assert record['fixed_coordinates_exact'] and record['physical_steps'] == 0
    assert not record['physical_force_law_changed'] and not record['physical_tangential_velocity_deleted']
    assert record['energy_jump_is_numerical_representation_defect']
    # For corresponding points on the same face, barycentric interpolation is
    # a constructive two-sided Hausdorff bound, not just sampled nearest nodes.
    weights = np.array([[.1, .2, .7], [1/3, 1/3, 1/3], [.8, .1, .1]])
    faces = np.vstack([*z['free_faces'], *z['interface_faces'].values()])
    displacement = np.einsum('qa,fad->fqd', weights, (out-x)[faces])
    assert np.max(np.linalg.norm(displacement, axis=2)) <= record['hausdorff_upper_bound']+1e-15


def test_closest_triangle_interior_edge_and_vertex_cases():
    tri = np.array([[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]])
    for point, answer in [([.2, .3, 2.], [.2, .3, 0.]), ([.8, .8, 0.], [.5, .5, 0.]), ([-1., -1., 0.], [0., 0., 0.])]:
        np.testing.assert_allclose(candidate.closest_facet(np.asarray(point), tri), answer, rtol=0, atol=2e-16)


def test_reject_singular_or_undefined_representation_maps():
    z = mesh(2)
    with pytest.raises(ValueError, match='Free interior'):
        candidate.candidate_map(z['vertices'], z['cell_faces'], z['free_faces'], 1., .25)
    z = mesh()
    for strength in [0., -1., float('nan'), 2.]:
        with pytest.raises(ValueError): candidate.candidate_map(z['vertices'], z['cell_faces'], z['free_faces'], 1., strength)


def test_no_physical_step_or_force_model_is_required_for_the_map():
    z = mesh(); source = copy.deepcopy(z)
    out, record = candidate.candidate_map(z['vertices'], z['cell_faces'], z['free_faces'], .6203504908994001, .25)
    for owner in range(4): np.testing.assert_array_equal(z['cell_faces'][owner], source['cell_faces'][owner])
    for pair in z['interface_faces']: np.testing.assert_array_equal(z['interface_faces'][pair], source['interface_faces'][pair])
    np.testing.assert_array_equal(z['vertices'], source['vertices'])
    assert out.shape == z['vertices'].shape and record['physical_elapsed_time'] == 0
