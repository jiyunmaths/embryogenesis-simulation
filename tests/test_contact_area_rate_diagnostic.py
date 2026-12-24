"""Static first variations and kinematic partitions; no physical trajectories."""
from pathlib import Path
import ast
import importlib.util
import json
import sys

import numpy as np
import pytest

from embryo.vertex_complex import SharedVertexComplex

PATH = Path(__file__).resolve().parents[1]/'benchmarks/contact_area_rate_diagnostic.py'
SPEC = importlib.util.spec_from_file_location('contact_area_rate_tested', PATH)
D = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = D
SPEC.loader.exec_module(D)


@pytest.fixture(scope='module')
def preparation():
    model = SharedVertexComplex.tetrahedral(3, q=.6)
    x = model.initial_vertices.copy()
    # Static distortion makes the covariance test exercise curved patch normals.
    x += np.random.default_rng(41).normal(size=x.shape)*.002
    top = dict(free=model.free_faces, interfaces=model.interface_faces_by_pair)
    return x, top, model.observation_ids['quadruple_points']


def test_area_first_variation_matches_independent_directional_difference():
    x = np.array([[.1, .3, -.2], [1.2, -.1, .4], [.3, 1.1, .2], [-.2, .8, 1.2]])
    faces = np.array([[0, 1, 2], [0, 2, 3]])
    velocity = np.random.default_rng(11).normal(size=x.shape)
    area, gradient = D.area_gradient(x, faces)
    exact = np.sum(gradient*velocity)
    errors = []
    for h in (1e-3, 5e-4, 2.5e-4):
        plus = D.area_gradient(x+h*velocity, faces)[0]
        minus = D.area_gradient(x-h*velocity, faces)[0]
        errors.append(abs((plus-minus)/(2*h)-exact))
    assert errors[-1] < errors[0]/10
    assert errors[-1] < 2e-6
    np.testing.assert_allclose(gradient.sum(axis=0), 0., atol=1e-15)
    assert area > 0


def test_zero_area_triangle_fails_closed():
    with pytest.raises(ValueError, match='Invalid triangle'):
        D.area_gradient(np.array([[0.,0.,0.],[1.,0.,0.],[2.,0.,0.]]), np.array([[0,1,2]]))


def test_split_is_complete_and_mass_orthogonal(preparation):
    x, top, _ = preparation
    velocity = np.random.default_rng(12).normal(size=x.shape)
    pieces, info = D.velocity_components(x, velocity, top)
    assert set(pieces) == set(D.COMPONENTS)
    assert set(info['groups']) == {'free_patch','interface_patch','contact_rim','internal_triple','multicurve_junction'}
    masses = np.linspace(.1, 1., len(x))
    np.testing.assert_allclose(sum(pieces.values()), velocity, rtol=0, atol=5e-16)
    full = np.sum(masses[:,None]*velocity**2)
    divided = sum(np.sum(masses[:,None]*part**2) for part in pieces.values())
    np.testing.assert_allclose(divided, full, rtol=5e-16, atol=1e-13)


def test_split_rotates_and_translates_covariantly(preparation):
    x, top, _ = preparation
    rng = np.random.default_rng(3)
    velocity = rng.normal(size=x.shape)
    rotation, _ = np.linalg.qr(rng.normal(size=(3,3)))
    translation = np.array([2., -3., .7])
    original, _ = D.velocity_components(x, velocity, top)
    changed, _ = D.velocity_components(x@rotation+translation, velocity@rotation, top)
    for name in D.COMPONENTS:
        np.testing.assert_allclose(changed[name], original[name]@rotation, rtol=2e-13, atol=2e-14)
    for faces in top['interfaces'].values():
        _, first = D.area_gradient(x, faces)
        _, second = D.area_gradient(x@rotation+translation, faces)
        np.testing.assert_allclose(np.sum(first*velocity), np.sum(second*(velocity@rotation)), rtol=2e-13, atol=2e-14)


def test_every_junction_keeps_full_velocity(preparation):
    x, top, quadruple = preparation
    info = D.strata(top, len(x))
    junctions = info['groups']['multicurve_junction']
    assert len(junctions) == 5  # Four exterior junctions and one central quadruple point.
    assert set(map(int, quadruple)).issubset(junctions)
    velocity = np.zeros_like(x)
    velocity[junctions] = np.random.default_rng(1).normal(size=(len(junctions),3))
    pieces, _ = D.velocity_components(x, velocity, top)
    np.testing.assert_array_equal(pieces['multicurve_junction_full'], velocity)
    for name in set(D.COMPONENTS)-{'multicurve_junction_full'}:
        np.testing.assert_array_equal(pieces[name], np.zeros_like(x))
    rates = [np.sum(D.area_gradient(x, faces)[1]*velocity) for faces in top['interfaces'].values()]
    assert np.max(np.abs(rates)) > 1e-2


def test_interface_rate_contributions_close(preparation):
    x, top, _ = preparation
    velocity = np.random.default_rng(77).normal(size=x.shape)
    pieces, _ = D.velocity_components(x, velocity, top)
    for faces in top['interfaces'].values():
        _, gradient = D.area_gradient(x, faces)
        total = np.sum(gradient*velocity)
        contributions = [np.sum(gradient*part) for part in pieces.values()]
        np.testing.assert_allclose(sum(contributions), total, atol=1e-15, rtol=1e-14)


def test_map_adjustment_removes_only_the_recorded_zero_time_jump():
    times = np.arange(0., 4.25, .25)
    rate = np.array([.2, -.1])
    area = np.array([2.,3.])+times[:,None]*rate
    jump = np.array([.04,-.03])
    area[times>=2.] += jump
    corrected = D.adjusted_areas(times, area, [dict(time_after=2., interface_area_jump=jump)])
    np.testing.assert_allclose(corrected, np.array([2.,3.])+times[:,None]*rate, rtol=0, atol=1e-15)
    for time in (1.75, 2., 4.):
        i = int(np.flatnonzero(times==time)[0])
        for width in (.25,.5):
            np.testing.assert_allclose(D.finite_difference_rate(times, corrected, i, width), rate, rtol=0, atol=3e-15)
    # This regression catches treating the map jump as continuous physical flux.
    assert np.max(abs(D.finite_difference_rate(times, area, 8, .25)-rate)) > .05


def test_backward_saved_stencil_is_second_order():
    times = np.arange(0.,2.25,.25)
    values = np.stack([times**2,3*times**2],axis=1)
    np.testing.assert_allclose(D.finite_difference_rate(times,values,len(times)-1,.5),[4.,12.],atol=0,rtol=0)


def test_area_laplacian_is_conservative_for_unequal_volumes():
    pairs = [(0,1),(0,2),(1,2)]
    volumes = np.array([1.,2.,3.])
    operator = D.conductance_laplacian([.3,.5,.7], pairs, volumes)
    np.testing.assert_allclose(operator.sum(axis=1),0.,atol=1e-16)
    np.testing.assert_allclose(volumes@operator,0.,atol=1e-16)
    assert np.max(np.linalg.eigvals(operator).real) < 1e-15


def test_invalid_patch_edge_ownership_is_rejected():
    top = dict(free=[np.array([[0,1,2]])],interfaces={})
    with pytest.raises(ValueError,match='Unexpected physical edge incidence'):
        D.strata(top,3)


def test_diagnostic_has_no_physical_evolution_entrypoint():
    tree = ast.parse(PATH.read_text())
    prohibited = {'step','integrate','integrate_streamed','retract_volumes','root','least_squares'}
    calls = {node.func.attr for node in ast.walk(tree) if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute)}
    assert not calls.intersection(prohibited)


def test_registered_scope_preserves_original_failures():
    protocol = json.loads((PATH.parents[1]/'docs/contact_area_rate_protocol.json').read_text())
    assert protocol['force_snapshot_times']==[170.,175.,180.]
    assert [case['id'] for case in protocol['cases']]==['n6_refined','n9_refined','n12_refined']
    assert protocol['bounded_work']['force_velocity_reconstructions']==9
    assert protocol['bounded_work']['new_trajectories']==protocol['bounded_work']['new_physical_steps']==0
