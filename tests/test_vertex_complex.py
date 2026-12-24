"""General shared-surface arithmetic/topology fixtures; not tissue qualification."""
from collections import Counter
import gc
import tracemalloc
import numpy as np
import pytest

from embryo.vertex_complex import (SharedVertexComplex, VertexIntegrationError,
    tetrahedral_mesh, tetrahedral_reference, _reference, _triangle_quadrature)


def test_repeated_triangle_observations_do_not_retain_diagonal_allocations():
    mesh = tetrahedral_mesh(2)
    x, faces = mesh['vertices'], mesh['free_faces'][0]
    _triangle_quadrature(x, faces)
    gc.collect()
    tracemalloc.start()
    try:
        before = tracemalloc.get_traced_memory()[0]
        for _ in range(5000):
            _triangle_quadrature(x, faces)
        gc.collect()
        retained = tracemalloc.get_traced_memory()[0]-before
    finally:
        tracemalloc.stop()
    assert retained < 128_000


def distorted(model):
    displacements = np.zeros_like(model.initial_vertices)
    displacements[model.observation_ids['quadruple_points'][0]] = [.018, -.011, .013]
    interior = model.observation_ids['interface_interior'][0, 1]
    if len(interior): displacements[interior[0]] = [.007, .012, -.008]
    return model.perturb_vertices(.06, displacements)[0]


@pytest.mark.parametrize('subdivisions,vertices,physical_faces', [(2, 15, 40), (3, 35, 90), (4, 65, 160)])
def test_conforming_four_cell_initializer_has_one_closed_envelope(subdivisions, vertices, physical_faces):
    mesh = tetrahedral_mesh(subdivisions)
    model = SharedVertexComplex(mesh['vertices'], mesh['cell_faces'], mesh['interface_faces'],
        target_volumes=mesh['target_volumes'], observation_ids=mesh['observation_ids'])
    assert len(model.initial_vertices) == vertices
    assert len(model.physical_faces) == physical_faces
    assert len(model.interface_faces_by_pair) == 6
    np.testing.assert_allclose(model.volumes_and_gradients(model.initial_vertices)[0], np.ones(4), atol=1e-14)
    ownership = Counter(tuple(sorted(face)) for faces in model.cell_faces for face in faces)
    assert set(ownership.values()) == {1, 2}
    assert sum(count == 2 for count in ownership.values()) == 6*subdivisions**2
    for faces in model.cell_faces:
        edges = np.concatenate((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
        _, inverse, counts = np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True, return_counts=True)
        assert np.all(counts == 2)
        assert np.max(abs(np.bincount(inverse, weights=np.where(edges[:, 0] < edges[:, 1], 1., -1.)))) == 0
    envelope = np.vstack(model.free_faces)
    assert _reference._closed_oriented(envelope)
    assert _reference.signed_volume_gradient(model.initial_vertices, envelope)[0] == pytest.approx(4., abs=1e-14)
    origin = mesh['observation_ids']['quadruple_points'][0]
    assert all(origin in faces for faces in model.cell_faces)
    for line in mesh['observation_ids']['triple_lines'].values():
        assert len(line) == subdivisions+1 and line[0] == origin
        for identifier in line[1:]:
            assert sum(identifier in faces for faces in model.cell_faces) == 3


def test_shared_interfaces_have_opposite_orientations_and_are_counted_once():
    model = SharedVertexComplex.tetrahedral()
    x = model.initial_vertices
    area = lambda faces: np.linalg.norm(np.cross(x[faces[:, 1]]-x[faces[:, 0]],
                                                x[faces[:, 2]]-x[faces[:, 0]]), axis=1).sum()/2
    free = sum(area(faces) for faces in model.free_faces)
    shared = sum(area(faces) for faces in model.interface_faces_by_pair.values())
    assert model.energy_gradient(x)[0] == pytest.approx(model.gamma_medium*free+model.gamma_contact*shared, abs=1e-13)
    assert np.sum(model.metric_weights(x)) == pytest.approx(free+shared, abs=1e-13)
    assert sum(area(faces) for faces in model.cell_faces) == pytest.approx(free+2*shared, abs=1e-13)
    for (left, right), faces in model.interface_faces_by_pair.items():
        for face in faces:
            key = sorted(face)
            adjacent = [next(f for f in model.cell_faces[owner] if sorted(f) == key) for owner in (left, right)]
            normals = [np.cross(x[f[1]]-x[f[0]], x[f[2]]-x[f[0]]) for f in adjacent]
            np.testing.assert_allclose(normals[0], -normals[1], atol=1e-15)


def test_energy_and_all_four_volume_gradients_match_directional_differences():
    model = SharedVertexComplex.tetrahedral(); x = distorted(model)
    direction = np.random.default_rng(17).normal(size=x.shape); direction /= np.linalg.norm(direction)
    energy, gradient = model.energy_gradient(x)
    volumes, derivatives = model.volumes_and_gradients(x)
    eps = 2e-6
    finite_energy = (model.energy_gradient(x+eps*direction)[0]-model.energy_gradient(x-eps*direction)[0])/(2*eps)
    assert np.sum(gradient*direction) == pytest.approx(finite_energy, abs=2e-8)
    finite_volume = (model.volumes_and_gradients(x+eps*direction)[0]-model.volumes_and_gradients(x-eps*direction)[0])/(2*eps)
    np.testing.assert_allclose(np.einsum('kij,ij->k', derivatives, direction), finite_volume, atol=2e-9, rtol=0)


def test_four_by_four_weighted_kkt_and_volume_only_correction():
    model = SharedVertexComplex.tetrahedral(); x = distorted(model)
    volumes, gradients = model.volumes_and_gradients(x); weights = model.metric_weights(x)
    gram = np.einsum('kij,lij,i->kl', gradients, gradients, 1/weights)
    assert gram.shape == (4, 4) and np.min(np.linalg.eigvalsh(gram)) > 0
    assert np.min(weights) > 0
    v, diagnostics = model.velocity(x)
    assert diagnostics['multipliers'].shape == (4,)
    np.testing.assert_allclose(np.einsum('kij,ij->k', gradients, v), np.zeros(4), atol=1e-12)
    assert diagnostics['energy_rate'] == pytest.approx(-diagnostics['dissipation_rate'], abs=1e-13)
    np.testing.assert_allclose(volumes, model.target_volumes, atol=2e-13)
    assert np.ptp(np.linalg.norm(x[np.unique(model.interface_faces)], axis=1)) > .1


def test_rigid_motion_covariance_of_energy_forces_friction_and_four_constraints():
    model = SharedVertexComplex.tetrahedral(); x = distorted(model)
    matrix, _ = np.linalg.qr(np.random.default_rng(27).normal(size=(3, 3)))
    if np.linalg.det(matrix) < 0: matrix[:, 0] *= -1
    y = x@matrix+np.array([.4, -.2, .3])
    transformed = SharedVertexComplex(y, model.cell_faces, model.interface_faces_by_pair,
        target_volumes=model.target_volumes)
    E, g = model.energy_gradient(x); F, h = transformed.energy_gradient(y)
    assert E == pytest.approx(F, abs=1e-13)
    np.testing.assert_allclose(g@matrix, h, atol=1e-13)
    np.testing.assert_allclose(model.metric_weights(x), transformed.metric_weights(y), atol=1e-14)
    np.testing.assert_allclose(model.volumes_and_gradients(x)[0], transformed.volumes_and_gradients(y)[0], atol=1e-14)
    np.testing.assert_allclose(model.velocity(x)[0]@matrix, transformed.velocity(y)[0], atol=1e-13)


def test_short_real_motion_moves_free_surfaces_interfaces_triple_lines_and_quadpoint():
    model = SharedVertexComplex.tetrahedral(); x = distorted(model)
    result = model.integrate(.003, .001, initial_vertices=x, sample_interval=.001)
    assert result['complete'] and result['topology_changes'] == 0 and not result['cap_or_symmetry_projection']
    diag = result['diagnostics']
    assert diag['volumes'].shape[1] == 4
    assert all('volume'+str(i) in diag for i in range(4))
    assert np.max(abs(diag['volumes']/model.target_volumes-1)) <= 1e-10
    assert np.max(diag['energy_after']-diag['energy_before']) <= 1e-12
    assert np.all(diag['energy_accounting_defect'] <= diag['energy_accounting_tolerance'])
    movement = np.linalg.norm(result['final_vertices']-x, axis=1)
    groups = [np.unique(np.vstack(model.free_faces)),
        np.concatenate(list(model.observation_ids['interface_interior'].values())),
        np.concatenate([line[1:-1] for line in model.observation_ids['triple_lines'].values()]),
        model.observation_ids['quadruple_points']]
    assert all(np.max(movement[ids]) > 1e-10 for ids in groups)
    assert not model.geometry(result['final_vertices'])['self_intersection_checked']


def test_invalid_shared_topology_and_orientation_are_rejected():
    mesh = tetrahedral_mesh()
    with pytest.raises(ValueError, match='shared face'):
        SharedVertexComplex(mesh['vertices'], mesh['cell_faces'], {})
    bad = dict(mesh['interface_faces']); bad[0, 1] = bad[0, 1][:, [0, 2, 1]]
    with pytest.raises(ValueError, match='orientations'):
        SharedVertexComplex(mesh['vertices'], mesh['cell_faces'], bad)
    bad_cells = [faces.copy() for faces in mesh['cell_faces']]; bad_cells[0] = bad_cells[0][:-1]
    with pytest.raises(ValueError, match='closed'):
        SharedVertexComplex(mesh['vertices'], bad_cells, mesh['interface_faces'])


def test_pinched_vertex_boundary_is_rejected_despite_paired_oriented_edges():
    tetra = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    vertices = np.vstack((np.zeros((1, 3)), np.eye(3), -np.eye(3),
                          np.array([[3., 0., 0.], [4., 0., 0.], [3., 1., 0.], [3., 0., 1.]])))
    # Two closed tetrahedral shells touch only at vertex zero. Edge pairing and
    # graph connectivity hold, but the link at vertex zero is two circles.
    second = np.array([0, 4, 5, 6])[tetra[:, [0, 2, 1]]]
    pinched = np.vstack((tetra, second))
    assert _reference._closed_oriented(pinched)
    with pytest.raises(ValueError, match='manifold'):
        SharedVertexComplex(vertices, [pinched, tetra+7], {})


def test_integrator_partial_failure_retains_attempt_and_initial_four_cell_mesh(monkeypatch):
    model = SharedVertexComplex.tetrahedral()
    def fail(vertices, dt):
        raise _reference._VertexStepError('manufactured generic failure',
            [dict(dt=dt, accepted=False, reason='manufactured')])
    monkeypatch.setattr(model, 'step', fail)
    with pytest.raises(VertexIntegrationError) as caught:
        model.integrate(.002, .001, sample_interval=.001)
    partial = caught.value.partial_result
    assert not partial['complete']
    assert partial['attempt_diagnostics']['reason'][0] == 'manufactured'
    np.testing.assert_array_equal(partial['states'][0], model.initial_vertices)
    np.testing.assert_allclose(model.volumes_and_gradients(partial['states'][0])[0], np.ones(4), atol=1e-14)


def test_analytic_reference_matches_independent_q_point_and_zero_limit():
    reference = tetrahedral_reference(.6)
    # Values from the independently implemented sphere-cap/disk/radial-volume
    # quadratures, not the discrete mesh or any relaxed trajectory.
    assert reference['alpha'] == pytest.approx(1.232668103312583, abs=2e-11)
    assert reference['beta'] == pytest.approx(7.283732563749786, abs=2e-11)
    assert reference['unit_cell_volume'] == pytest.approx(3.167511716570812, abs=2e-11)
    assert reference['radius'] == pytest.approx(.6809166021960416, abs=2e-12)
    assert reference['total_energy'] == pytest.approx(17.623303590040965, abs=2e-10)
    zero = tetrahedral_reference(0.)
    assert zero['beta'] == pytest.approx(np.pi, abs=2e-14)
    assert zero['alpha'] == pytest.approx(np.arccos(-1/3)/2, abs=2e-12)
    assert zero['unit_cell_volume'] == pytest.approx(np.pi/3, abs=2e-14)
    with pytest.raises(ValueError, match='filled'):
        tetrahedral_reference(np.sqrt(2/3))


def test_reference_initializer_has_exact_spherical_vertices_and_convergent_facets():
    errors = []
    for n in (6, 9, 12):
        mesh = tetrahedral_mesh(n, q=.6)
        model = SharedVertexComplex(mesh['vertices'], mesh['cell_faces'], mesh['interface_faces'])
        reference = mesh['continuum_reference']; radius = mesh['mesh_sphere_radius']
        for owner, faces in enumerate(model.free_faces):
            distances = np.linalg.norm(mesh['vertices'][np.unique(faces)]-mesh['mesh_sphere_centers'][owner], axis=1)
            np.testing.assert_allclose(distances, radius, atol=2e-15, rtol=0)
        observations = model.reference_readout(mesh['vertices'])
        unit_volume = 1/radius**3
        unit_free_area = model.geometry(mesh['vertices'])['free_areas'][0]/radius**2
        unit_interface = next(iter(model.geometry(mesh['vertices'])['interface_areas'].values()))/radius**2
        errors.append([abs(unit_volume/reference['unit_cell_volume']-1),
            abs(unit_free_area/reference['beta']-1), abs(unit_interface/reference['alpha']-1),
            observations['interface_area_relative'], observations['sphere_facet_radial_rms_scaled'],
            observations['fitted_young_angle_absolute'], observations['raw_facet_rim_force_rms_scaled']])
        assert observations['sphere_rms_scaled'] < 1e-12
        assert observations['triple_angle_rms'] < 1e-12
        assert observations['envelope_axis_ratio'] == pytest.approx(1., abs=2e-14)
    errors = np.array(errors)
    assert np.all(np.diff(errors, axis=0) < 0)
    assert np.max(errors[-1, :4]) < .07


def test_reference_readouts_are_rigid_invariants_without_constraining_motion():
    model = SharedVertexComplex.tetrahedral(4, q=.6)
    x = model.initial_vertices.copy(); first = model.reference_readout(x)
    matrix, _ = np.linalg.qr(np.random.default_rng(83).normal(size=(3, 3)))
    if np.linalg.det(matrix) < 0: matrix[:, 0] *= -1
    y = x@matrix+[.31, -.72, .14]; second = model.reference_readout(y)
    for key in ('free_area_relative', 'interface_area_relative', 'total_energy_relative',
        'sphere_radius_relative', 'sphere_rms_scaled', 'sphere_facet_radial_rms_scaled',
        'fitted_young_angle_absolute', 'raw_facet_rim_force_rms_scaled', 'triple_angle_rms', 'envelope_axis_ratio'):
        assert first[key] == pytest.approx(second[key], abs=3e-9)
    for owner in range(4):
        np.testing.assert_allclose(first['spheres'][owner]['center']@matrix+[.31, -.72, .14],
            second['spheres'][owner]['center'], atol=3e-9)
    np.testing.assert_array_equal(x, model.initial_vertices)  # observations are read-only
    moved, record = model.step(x, .0002)
    after = model.reference_readout(moved)
    assert record['radius_or_shape_clipping_count'] == 0
    assert np.linalg.norm(moved-x) > 1e-8
    assert after['sphere_rms_scaled'] > 1e-9  # no sphere projection after init
    np.testing.assert_allclose(record['volumes'], np.ones(4), atol=2e-13)


def test_default_initializer_remains_zero_separation_preparation():
    zero = tetrahedral_mesh(4)
    explicit = tetrahedral_mesh(4, q=0.)
    np.testing.assert_array_equal(zero['vertices'], explicit['vertices'])
    assert zero['q'] == 0
    model = SharedVertexComplex.tetrahedral(4)
    assert model.gamma_contact/(2*model.gamma_medium) == .6
    assert model.initialization['q'] == 0  # seed differs from the material target


def test_generic_shape_readout_handles_three_unequal_cells_and_disconnected_contact_graph():
    # Closed tetrahedral cells with distinct sizes and locations have no common
    # contact rim. Generic observations do not invent one or impose equal V.
    shell = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    tetra = np.vstack((np.zeros((1, 3)), np.eye(3)))
    vertices = np.vstack([scale*tetra+[4*i, 0, 0] for i, scale in enumerate((1., 1.3, .8))])
    model = SharedVertexComplex(vertices, [shell+4*i for i in range(3)], {})
    original = vertices.copy()
    readout = model.shape_readout(vertices)
    assert len(readout['spheres']) == 3
    assert all(sphere['available'] for sphere in readout['spheres'])
    assert not readout['planes'] and not readout['fitted_rim_angles']
    assert not readout['interface_junctions'] and not len(readout['triple_angles'])
    assert len(np.unique(model.target_volumes)) == 3
    np.testing.assert_array_equal(vertices, original)
    with pytest.raises(ValueError, match='four equal-volume'):
        model.reference_readout(vertices)


def test_generic_junction_readout_retains_actual_edges_angles_and_force_residuals():
    model = SharedVertexComplex.tetrahedral(4, q=.6)
    readout = model.shape_readout(model.initial_vertices)
    assert len(readout['interface_junctions']) == 16
    assert all(junction['is_three_cell_triple_line'] for junction in readout['interface_junctions'])
    assert max(junction['interface_force_norm_scaled'] for junction in readout['interface_junctions']) < 1e-14
    for junction in readout['interface_junctions']:
        assert junction['interface_pairs'].shape == (3, 2)
        assert junction['angles'].shape == (3,)
        assert junction['length'] > 0
    for rim in readout['fitted_rim_angles'].values():
        assert len(rim['edges']) == len(rim['raw_facet_opening_angles'])
        assert rim['raw_facet_force_rms_scaled'] > 0  # honest straight-facet bias
