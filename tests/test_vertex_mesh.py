"""Static mesh mappings; no mechanical trajectories or equilibrium solves."""
from dataclasses import replace
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys

import numpy as np
import pytest

from embryo.vertex_complex import SharedVertexComplex
from embryo.vertex_mesh import (InterfaceMeshPolicy, TripleLinePolicy, VertexMeshError,
                                redistribute_interface_mesh, redistribute_triple_lines)
import embryo.vertex_mesh as mesh_module


FAILED_PANEL = Path(os.environ.get('EMBRYO_FAILED_VERTEX_PANEL',
    '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-mechanics-qualification-v1'))
FAILED_MESH_PANEL = Path(os.environ.get('EMBRYO_FAILED_VERTEX_MESH_PANEL',
    '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-mesh-qualification-v1'))


def crowded_model(n=6, curved=False):
    model = SharedVertexComplex.tetrahedral(n, q=.6)
    x = model.initial_vertices.copy()
    for ids in model.observation_ids['triple_lines'].values():
        x[ids[-2]] = .9*x[ids[-1]]+.1*x[ids[-2]]
    if curved:
        ids = model.observation_ids['triple_lines'][1]
        x[ids[-2]] += np.array([2e-5, -1e-5, 1e-5])
        x = model.retract_volumes(x)[0]
    return model, x


def topology_copies(model):
    return [value.copy() for value in [model.initial_vertices, model.target_volumes,
        *model.cell_faces, *model.free_faces, *model.interface_faces_by_pair.values()]]


@pytest.mark.parametrize('n', [6, 9, 12])
def test_nonuniform_planar_triple_line_is_a_geometric_gauge(n, monkeypatch):
    model, x = crowded_model(n)
    def forbid(*args, **kwargs):
        raise AssertionError('Mesh mapping must not call a physical trajectory, step or velocity')
    for method in ['step', 'integrate', 'velocity']:
        monkeypatch.setattr(model, method, forbid)
    old = x.copy()
    result = redistribute_triple_lines(model, x)
    r = result.record
    assert result.applied and result.triggered
    assert r['quality_after'] > .3 and r['quality_after'] > r['quality_before']
    assert r['alpha'] == .25 and r['halvings'] == 0
    assert abs(r['energy_jump']) < 2e-13
    np.testing.assert_allclose(r['volumes_after'], r['volumes_before'], atol=2e-14, rtol=0)
    np.testing.assert_allclose(r['free_areas_after'], r['free_areas_before'], atol=2e-14, rtol=0)
    np.testing.assert_allclose(r['interface_areas_after'], r['interface_areas_before'], atol=2e-14, rtol=0)
    endpoints = np.array(r['endpoint_ids'])
    interiors = np.array(r['interior_ids'])
    off_line = np.setdiff1d(np.arange(len(x)), interiors)
    np.testing.assert_array_equal(result.raw_vertices[endpoints], old[endpoints])
    np.testing.assert_array_equal(result.raw_vertices[off_line], old[off_line])
    np.testing.assert_array_equal(x, old)
    assert r['physical_elapsed_time'] == 0 and r['physical_step_calls'] == 0
    assert not r['force_law_changed'] and not r['added_elastic_energy']
    assert not r['embedding_checked']
    assert r['physical_dissipation_not_assigned']
    json.dumps(r, allow_nan=False)


def test_no_trigger_returns_independent_unchanged_arrays():
    model = SharedVertexComplex.tetrahedral(3, q=.6)
    x = model.initial_vertices.copy()
    before = topology_copies(model)
    result = redistribute_triple_lines(model, x)
    assert not result.applied and not result.triggered
    assert result.record['status'] == 'not_triggered'
    np.testing.assert_array_equal(result.vertices, x)
    np.testing.assert_array_equal(result.raw_vertices, x)
    assert not np.shares_memory(result.vertices, x)
    assert not np.shares_memory(result.raw_vertices, x)
    for a, b in zip(before, topology_copies(model)):
        np.testing.assert_array_equal(a, b)


def test_curved_mapping_retracts_only_volumes_and_records_representation_error():
    model, x = crowded_model(curved=True)
    before = topology_copies(model)
    result = redistribute_triple_lines(model, x)
    r = result.record
    assert result.applied
    assert r['maximum_projection_displacement_scaled'] > 0
    assert r['maximum_incident_face_normal_displacement_scaled'] > 0
    assert r['volume_relative'] <= model.volume_tolerance
    assert r['energy_jump'] == r['energy_after']-r['energy_before']
    assert r['energy_raw'] != r['energy_before']
    assert r['energy_after'] != r['energy_before']  # no five-constraint E+V projection
    assert r['maximum_endpoint_projection_displacement_scaled'] >= 0
    assert all(r['checks'].values())
    for a, b in zip(before, topology_copies(model)):
        np.testing.assert_array_equal(a, b)


def test_rigid_motion_covariance_without_a_fitted_shape():
    model, x = crowded_model(curved=True)
    matrix, _ = np.linalg.qr(np.random.default_rng(61).normal(size=(3, 3)))
    if np.linalg.det(matrix) < 0:
        matrix[:, 0] *= -1
    translation = np.array([.31, -.72, .14])
    transformed = SharedVertexComplex(model.initial_vertices@matrix+translation,
        model.cell_faces, model.interface_faces_by_pair, target_volumes=model.target_volumes,
        observation_ids=model.observation_ids)
    a = redistribute_triple_lines(model, x)
    b = redistribute_triple_lines(transformed, x@matrix+translation)
    np.testing.assert_allclose(a.raw_vertices@matrix+translation, b.raw_vertices, atol=3e-14, rtol=0)
    np.testing.assert_allclose(a.vertices@matrix+translation, b.vertices, atol=3e-14, rtol=0)
    for key in ['energy_jump_relative', 'maximum_free_area_relative_change',
                'maximum_interface_area_relative_change',
                'maximum_incident_face_normal_displacement_scaled',
                'maximum_projection_displacement_scaled']:
        assert a.record[key] == pytest.approx(b.record[key], abs=3e-14)


def test_same_shared_ids_and_input_model_are_unchanged():
    model, x = crowded_model(curved=True)
    before = topology_copies(model)
    input_hash = hashlib.sha256(x.tobytes()).hexdigest()
    result = redistribute_triple_lines(model, x)
    assert result.vertices.shape == x.shape
    assert hashlib.sha256(x.tobytes()).hexdigest() == input_hash
    for a, b in zip(before, topology_copies(model)):
        np.testing.assert_array_equal(a, b)
    assert not np.shares_memory(result.vertices, result.raw_vertices)


def test_failed_projection_is_logged_and_next_registered_alpha_is_used(monkeypatch):
    model, x = crowded_model()
    original = model.retract_volumes
    calls = []
    def first_failure(raw):
        calls.append(raw.copy())
        if len(calls) == 1:
            raise FloatingPointError('manufactured bounded retraction failure')
        return original(raw)
    monkeypatch.setattr(model, 'retract_volumes', first_failure)
    result = redistribute_triple_lines(model, x)
    assert result.applied and result.record['alpha'] == .125
    assert len(result.record['attempts']) == 2
    assert 'manufactured' in result.record['attempts'][0]['operational_error']
    assert result.record['attempts'][1]['accepted']


def test_energy_ceiling_failure_preserves_all_attempts_and_original_state():
    model, x = crowded_model()
    initial = x.copy()
    energy = model.energy_gradient(x)[0]
    with pytest.raises(VertexMeshError) as caught:
        redistribute_triple_lines(model, x, energy_ceiling=.5*energy)
    error = caught.value
    assert len(error.record['attempts']) == 9
    assert [r['alpha'] for r in error.record['attempts']] == [.25/2**i for i in range(9)]
    assert all(not r['checks']['energy_ceiling'] for r in error.record['attempts'])
    assert not error.record['applied'] and error.record['triggered']
    np.testing.assert_array_equal(error.vertices, initial)
    np.testing.assert_array_equal(x, initial)
    assert error.raw_vertices.shape == x.shape
    json.dumps(error.record, allow_nan=False)


def test_strict_error_budget_is_not_relaxed_after_rejection():
    model, x = crowded_model(curved=True)
    policy = replace(TripleLinePolicy(), maximum_projection_displacement_scaled=0.)
    with pytest.raises(VertexMeshError) as caught:
        redistribute_triple_lines(model, x, policy=policy)
    assert len(caught.value.record['attempts']) == 9
    assert all(not r['checks']['volume_projection_displacement'] for r in caught.value.record['attempts'])


def test_raw_face_orientation_or_quality_failure_never_calls_retraction(monkeypatch):
    model, x = crowded_model()
    original = mesh_module._arclength_targets
    def fold(vertices, lines):
        targets = original(vertices, lines)
        for target in targets:
            target[1:-1] = -1e6*target[1:-1]
        return targets
    def forbid(raw):
        raise AssertionError('An inadmissible raw map must not reach retraction')
    monkeypatch.setattr(mesh_module, '_arclength_targets', fold)
    monkeypatch.setattr(model, 'retract_volumes', forbid)
    with pytest.raises(VertexMeshError) as caught:
        redistribute_triple_lines(model, x)
    assert len(caught.value.record['attempts']) == 9
    assert all(not r['accepted'] for r in caught.value.record['attempts'])


@pytest.mark.parametrize('bad', [None, [], [[0, 0, 1]], [[-1, 0, 1]],
                                  [[0., 1., 2.]], [[0, 1, 10**6]], [[0, 1, 2]]])
def test_invalid_or_nonconforming_polylines_fail_closed(bad):
    model, x = crowded_model()
    if bad is None:
        model.observation_ids = {}
    with pytest.raises(ValueError):
        redistribute_triple_lines(model, x, triple_lines=bad)


def test_overlapping_interior_or_endpoint_is_rejected():
    model, x = crowded_model()
    line = next(iter(model.observation_ids['triple_lines'].values()))
    for bad in [[line, line], [line, line[1:]]]:
        with pytest.raises(ValueError, match='interiors'):
            redistribute_triple_lines(model, x, triple_lines=bad)


@pytest.mark.parametrize('kind', ['integer', 'complex', 'nan', 'inf', 'wrong_shape'])
def test_invalid_coordinate_dtype_values_or_shape_are_rejected(kind):
    model = SharedVertexComplex.tetrahedral(3, q=.6)
    x = model.initial_vertices.copy()
    if kind == 'integer':
        x = x.astype(int)
    elif kind == 'complex':
        x = x.astype(complex)
    elif kind == 'wrong_shape':
        x = x[:-1]
    else:
        x[0, 0] = np.nan if kind == 'nan' else np.inf
    with pytest.raises(ValueError):
        redistribute_triple_lines(model, x)


def test_float32_input_is_copied_into_model_float64_arithmetic():
    source = SharedVertexComplex.tetrahedral(3, q=.6)
    x = source.initial_vertices.astype(np.float32)
    model = SharedVertexComplex(x, source.cell_faces, source.interface_faces_by_pair,
                               observation_ids=source.observation_ids)
    result = redistribute_triple_lines(model, x)
    assert result.vertices.dtype == np.float64 and result.raw_vertices.dtype == np.float64
    np.testing.assert_array_equal(result.vertices, x.astype(np.float64))
    assert x.dtype == np.float32


@pytest.mark.parametrize('changes', [dict(alpha=0), dict(alpha=1.1), dict(alpha=np.inf),
    dict(quality_trigger=0), dict(maximum_halvings=-1), dict(maximum_halvings=1.5),
    dict(maximum_halvings=True), dict(minimum_quality_improvement=0),
    dict(maximum_energy_jump_relative=None), dict(maximum_free_area_relative_change=np.nan)])
def test_policy_cannot_silently_disable_registered_bounds(changes):
    with pytest.raises(ValueError):
        TripleLinePolicy(**changes)


def test_invalid_energy_ceiling_and_physical_initial_guards():
    model, x = crowded_model()
    for ceiling in [0, -1, True, np.inf, np.nan]:
        with pytest.raises(ValueError):
            redistribute_triple_lines(model, x, energy_ceiling=ceiling)
    with pytest.raises(ValueError, match='exceed'):
        redistribute_triple_lines(model, x, policy=replace(TripleLinePolicy(), quality_trigger=.05))
    with pytest.raises(ValueError, match='volume'):
        redistribute_triple_lines(model, x*1.001)
    line = next(iter(model.observation_ids['triple_lines'].values()))
    collapsed = x.copy()
    collapsed[line[-2]] = collapsed[line[-1]]
    with pytest.raises(ValueError, match='admissible'):
        redistribute_triple_lines(model, collapsed)


@pytest.mark.skipif(not (FAILED_PANEL/'analysis/cases').is_dir(), reason='Saved failed six-path archive unavailable')
@pytest.mark.parametrize('case', [f'n{n}_{clock}' for n in [6, 9, 12] for clock in ['base', 'refined']])
def test_six_saved_failure_endpoints_map_without_new_physical_steps(case):
    raw_path = FAILED_PANEL/'analysis/cases'/(case+'.npz')
    before_hash = hashlib.sha256(raw_path.read_bytes()).hexdigest()
    with np.load(raw_path, allow_pickle=False) as data:
        pairs = data['interface_pairs']
        interfaces = {tuple(map(int, pair)): data[f'interface_faces_{pair[0]}_{pair[1]}'] for pair in pairs}
        model = SharedVertexComplex(data['initial_vertices'], [data[f'cell_faces_{i}'] for i in range(4)],
            interfaces, target_volumes=data['target_volumes'],
            observation_ids=dict(triple_lines={i: data[f'triple_line_{i}'] for i in range(4)}))
        endpoint = data['final_vertices']
    result = redistribute_triple_lines(model, endpoint)
    assert result.applied and result.record['quality_after'] > .24
    assert result.record['volume_relative'] <= model.volume_tolerance
    assert all(result.record['checks'].values())
    assert result.vertices.shape == endpoint.shape and result.record['physical_step_calls'] == 0
    assert hashlib.sha256(raw_path.read_bytes()).hexdigest() == before_hash


@pytest.mark.parametrize('point,expected', [([.2, .3, .7], [.2, .3, 0.]),
    ([-.2, .3, .7], [0., .3, 0.]), ([1., 1., .7], [.5, .5, 0.]),
    ([-1., -1., .7], [0., 0., 0.])])
def test_closest_old_facet_projection_uses_triangle_interior_edges_and_vertices(point, expected):
    triangle = np.array([[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]])
    actual = mesh_module._closest_point_on_triangles(np.asarray(point), triangle)
    np.testing.assert_allclose(actual, expected, atol=1e-15, rtol=0)


def test_closest_old_facet_projection_selects_actual_nearest_triangle():
    triangles = np.array([[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]],
                          [[0., 0., 2.], [1., 0., 2.], [0., 1., 2.]]])
    np.testing.assert_allclose(mesh_module._closest_point_on_triangles(np.array([.2, .3, 1.7]), triangles),
                               [.2, .3, 2.], atol=1e-15, rtol=0)


def test_interface_policy_preserves_every_existing_finite_bound():
    before = TripleLinePolicy()
    after = InterfaceMeshPolicy()
    assert vars(before) == vars(after)
    assert isinstance(after, TripleLinePolicy)
    with pytest.raises(TypeError, match='InterfaceMeshPolicy'):
        model, x = crowded_model()
        redistribute_interface_mesh(model, x, policy=before)


@pytest.mark.parametrize('n', [6, 9, 12])
def test_combined_planar_map_preserves_geometry_and_raw_free_surfaces(n, monkeypatch):
    model, x = crowded_model(n)
    before = topology_copies(model)
    def forbid(*args, **kwargs):
        raise AssertionError('The combined map must remain a zero-time representation operation')
    for method in ['step', 'integrate', 'velocity']:
        monkeypatch.setattr(model, method, forbid)
    result = redistribute_interface_mesh(model, x)
    r = result.record
    assert result.applied and result.triggered and r['alpha'] == .25
    assert r['method'] == 'triple-and-interface-interior-current-facet-v2'
    assert r['quality_after'] > r['quality_before']+1e-6
    assert abs(r['energy_jump']) < 2e-13
    np.testing.assert_allclose(r['volumes_after'], r['volumes_before'], atol=2e-14, rtol=0)
    np.testing.assert_allclose(r['free_areas_after'], r['free_areas_before'], atol=2e-14, rtol=0)
    np.testing.assert_allclose(r['interface_areas_after'], r['interface_areas_before'], atol=2e-14, rtol=0)
    free_nodes = np.unique(np.concatenate(model.free_faces))
    np.testing.assert_array_equal(result.raw_vertices[free_nodes], x[free_nodes])
    np.testing.assert_array_equal(result.raw_vertices[r['endpoint_ids']], x[r['endpoint_ids']])
    assert set(r['movable_ids']) == set(r['interior_ids']) | set(r['interface_interior_ids'])
    assert not set(r['interior_ids']) & set(r['interface_interior_ids'])
    assert r['checks']['raw_nonmovable_vertices_fixed']
    for a, b in zip(before, topology_copies(model)):
        np.testing.assert_array_equal(a, b)
    json.dumps(r, allow_nan=False)


def test_interface_updates_are_simultaneous_and_preserve_patch_boundaries():
    model, x = crowded_model(curved=True)
    lines = list(model.observation_ids['triple_lines'].values())
    stage_a = x.copy()
    for ids, target in zip(lines, mesh_module._arclength_targets(x, lines)):
        stage_a[ids[1:-1]] = x[ids[1:-1]]+.25*(target[1:-1]-x[ids[1:-1]])
    neighborhoods, _ = mesh_module._interface_neighborhoods(model)
    forward = mesh_module._redistribute_interface_interiors(x, stage_a, neighborhoods, .25)
    reversed_order = [(pair, inside, boundary, list(reversed(samples)))
                      for pair, inside, boundary, samples in reversed(neighborhoods)]
    backward = mesh_module._redistribute_interface_interiors(x, stage_a, reversed_order, .25)
    np.testing.assert_array_equal(forward, backward)
    for _, _, boundary, _ in neighborhoods:
        np.testing.assert_array_equal(forward[boundary], stage_a[boundary])


def test_combined_curved_mapping_is_rigidly_covariant():
    model, x = crowded_model(curved=True)
    matrix, _ = np.linalg.qr(np.random.default_rng(162).normal(size=(3, 3)))
    if np.linalg.det(matrix) < 0:
        matrix[:, 0] *= -1
    translation = np.array([.31, -.72, .14])
    transformed = SharedVertexComplex(model.initial_vertices@matrix+translation,
        model.cell_faces, model.interface_faces_by_pair, target_volumes=model.target_volumes,
        observation_ids=model.observation_ids)
    a = redistribute_interface_mesh(model, x)
    b = redistribute_interface_mesh(transformed, x@matrix+translation)
    np.testing.assert_allclose(a.raw_vertices@matrix+translation, b.raw_vertices, atol=5e-14, rtol=0)
    np.testing.assert_allclose(a.vertices@matrix+translation, b.vertices, atol=5e-14, rtol=0)


def test_combined_map_keeps_exact_trigger_boundary_and_energy_ceiling():
    model, x = crowded_model()
    q = model.quality(x)['minimum_triangle_quality']
    boundary = InterfaceMeshPolicy(quality_trigger=q)
    assert not redistribute_interface_mesh(model, x, policy=boundary).triggered
    above = replace(boundary, quality_trigger=np.nextafter(q, np.inf))
    assert redistribute_interface_mesh(model, x, policy=above).applied
    with pytest.raises(VertexMeshError) as caught:
        redistribute_interface_mesh(model, x, energy_ceiling=.5*model.energy_gradient(x)[0])
    assert len(caught.value.record['attempts']) == 9
    assert all(not r['checks']['energy_ceiling'] for r in caught.value.record['attempts'])


@pytest.mark.skipif(not (FAILED_MESH_PANEL/'source/embryo/vertex_mesh.py').is_file(), reason='Frozen original mapper unavailable')
def test_original_triple_only_method_stays_bitwise_identical_after_extension():
    source = FAILED_MESH_PANEL/'source/embryo/vertex_mesh.py'
    if not source.is_file():
        pytest.skip('Frozen original triple-only mapper unavailable')
    spec = importlib.util.spec_from_file_location('_original_triple_mapper_fixture', source)
    old = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = old
    spec.loader.exec_module(old)
    model, x = crowded_model(curved=True)
    original = old.redistribute_triple_lines(model, x)
    current = redistribute_triple_lines(model, x)
    assert original.vertices.tobytes() == current.vertices.tobytes()
    assert original.raw_vertices.tobytes() == current.raw_vertices.tobytes()
    assert original.record == current.record


@pytest.mark.skipif(not (FAILED_MESH_PANEL/'analysis/cases').is_dir(), reason='Saved failed mesh-managed archive unavailable')
@pytest.mark.parametrize('case', [f'n{n}_{clock}' for n in [6, 9, 12] for clock in ['base', 'refined']])
def test_combined_map_repairs_six_saved_interface_row_failures(case):
    raw_path = FAILED_MESH_PANEL/'analysis/cases'/(case+'.npz')
    before_hash = hashlib.sha256(raw_path.read_bytes()).hexdigest()
    with np.load(raw_path, allow_pickle=False) as data:
        interfaces = {tuple(map(int, pair)): data[f'interface_faces_{pair[0]}_{pair[1]}']
                      for pair in data['interface_pairs']}
        model = SharedVertexComplex(data['initial_vertices'], [data[f'cell_faces_{i}'] for i in range(4)],
            interfaces, target_volumes=data['target_volumes'],
            observation_ids=dict(triple_lines={i: data[f'triple_line_{i}'] for i in range(4)}))
        endpoint = data['final_vertices']
    with pytest.raises(VertexMeshError):
        redistribute_triple_lines(model, endpoint)
    result = redistribute_interface_mesh(model, endpoint)
    assert result.applied and result.record['quality_after'] > .3
    assert all(result.record['checks'].values())
    assert result.record['volume_relative'] <= model.volume_tolerance
    assert result.record['energy_jump_relative'] <= TripleLinePolicy().maximum_energy_jump_relative
    assert hashlib.sha256(raw_path.read_bytes()).hexdigest() == before_hash
