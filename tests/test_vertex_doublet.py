"""Derivative and short algorithm fixtures, not a doublet relaxation panel."""
import math

import numpy as np
import pytest

from embryo.contact_dynamics import CapDoublet
from embryo.vertex_doublet import (VertexDoublet, VertexIntegrationError, signed_volume_gradient,
                                   triangle_areas_gradients)


def fixture(**kwargs):
    cap = CapDoublet()
    mesh = cap.closed_meshes(cap.equilibrium()["a"], polar_rings=3, azimuth_segments=8)
    return VertexDoublet.from_cap_mesh(mesh, **kwargs)


def test_single_triangle_area_gradient_and_tetra_volume():
    vertices = np.asarray([[0., 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
    areas, gradient = triangle_areas_gradients(vertices, np.asarray([[0, 1, 2]]))
    assert areas[0] == 0.5
    assert np.array_equal(gradient, [[-.5, -.5, 0], [.5, 0, 0], [0, .5, 0], [0, 0, 0]])
    faces = np.asarray([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    volume, derivative = signed_volume_gradient(vertices, faces)
    assert volume == pytest.approx(1/6)
    assert derivative[1, 0] == pytest.approx(1/6)


def test_exact_area_and_volume_gradients_by_random_direction():
    model = fixture()
    vertices, _ = model.perturb_vertices(epsilon=.08, interface_bump=.04)
    rng = np.random.default_rng(17)
    for _ in range(5):
        direction = rng.normal(size=vertices.shape)
        direction /= np.linalg.norm(direction)
        eps = 2e-6
        _, gradient = model.energy_gradient(vertices)
        finite = (model.energy_gradient(vertices+eps*direction)[0]
                  -model.energy_gradient(vertices-eps*direction)[0])/(2*eps)
        assert finite == pytest.approx(float(np.sum(gradient*direction)), rel=3e-8, abs=3e-8)
        _, derivatives = model.volumes_and_gradients(vertices)
        finite_volume = (model.volumes_and_gradients(vertices+eps*direction)[0]
                         -model.volumes_and_gradients(vertices-eps*direction)[0])/(2*eps)
        assert np.allclose(finite_volume, np.einsum('kij,ij->k', derivatives, direction), atol=2e-9, rtol=2e-8)


def test_rigid_translation_rotation_invariance_and_gradient_balance():
    model = fixture()
    vertices = model.initial_vertices
    energy, gradient = model.energy_gradient(vertices)
    rotation = np.asarray([[0., -1, 0], [1, 0, 0], [0, 0, 1]])
    moved = vertices@rotation.T+np.asarray([.3, -.8, .4])
    next_energy, next_gradient = model.energy_gradient(moved)
    assert next_energy == pytest.approx(energy, abs=1e-12)
    assert np.allclose(next_gradient, gradient@rotation.T, atol=1e-12)
    assert np.linalg.norm(gradient.sum(axis=0)) < 1e-12
    assert np.linalg.norm(np.cross(vertices, gradient).sum(axis=0)) < 1e-12
    assert np.allclose(model.volumes_and_gradients(moved)[0], model.target_volumes, atol=1e-12)


def test_interface_actual_shared_ids_and_counted_once_in_metric_and_energy():
    model = fixture()
    vertices = model.initial_vertices
    interface_ids = set(model.interface_faces.ravel())
    shared_ids = set(model.cell_faces[0].ravel()) & set(model.cell_faces[1].ravel())
    assert interface_ids == shared_ids
    areas = [triangle_areas_gradients(vertices, faces)[0].sum() for faces in model.free_faces]
    patch = triangle_areas_gradients(vertices, model.interface_faces)[0].sum()
    energy, _ = model.energy_gradient(vertices)
    assert energy == pytest.approx(model.gamma_medium*sum(areas)+model.gamma_contact*patch)
    assert model.metric_weights(vertices).sum() == pytest.approx(sum(areas)+patch)
    assert np.allclose(model.volumes_and_gradients(vertices)[0], [4*math.pi/3]*2, atol=1e-13)


def test_weighted_constraint_projection_and_energy_identity():
    model = fixture()
    vertices, _ = model.perturb_vertices()
    velocity, report = model.velocity(vertices)
    _, gradients = model.volumes_and_gradients(vertices)
    assert np.max(abs(np.einsum('kij,ij->k', gradients, velocity))) < 1e-13
    _, force = model.energy_gradient(vertices)
    masses = model.metric_weights(vertices)
    dissipation = np.sum(masses[:, None]*velocity*velocity)/model.mobility
    assert np.sum(force*velocity) == pytest.approx(-dissipation, abs=1e-12)
    assert report["dissipation_rate"] == pytest.approx(dissipation)
    assert report["kkt_residual"] < 1e-14
    assert np.max(np.linalg.norm(velocity, axis=1)) > 0


def test_volume_only_retraction_and_real_shared_vertex_perturbation():
    model = fixture()
    vertices, report = model.perturb_vertices(epsilon=.08, interface_bump=.04)
    assert report["newton_iterations"] > 0
    assert np.max(abs(model.volumes_and_gradients(vertices)[0]/model.target_volumes-1)) <= model.volume_tolerance
    center = report["shared_interior_vertex"]
    assert vertices[center, 2] > .02
    assert center in model.cell_faces[0]
    assert center in model.cell_faces[1]
    assert model.geometry(vertices)["contactline_anisotropy"] > .1
    assert model.geometry(vertices)["interface_planarity"] > 0


def test_one_step_preserves_volumes_and_decreases_energy_without_cap_projection():
    model = fixture()
    vertices, _ = model.perturb_vertices()
    candidate, report = model.step(vertices, .001)
    assert 0 < report["accepted_dt"] <= .001
    assert report["energy_after"] < report["energy_before"]
    assert report["maximum_volume_relative_error"] <= model.volume_tolerance
    assert report["minimum_triangle_quality"] >= model.minimum_triangle_quality
    assert report["radius_or_shape_clipping_count"] == 0
    assert len(report["attempts"]) == report["backtracks"]+1
    assert report["attempts"][-1]["accepted"]
    assert model.geometry(candidate)["interface_planarity"] > 0
    assert model.geometry(candidate)["contactline_anisotropy"] > .1


def test_short_flow_reports_actual_steps_observations_and_all_attempts():
    model = fixture()
    vertices, _ = model.perturb_vertices()
    result = model.integrate(.02, .01, initial_vertices=vertices, sample_interval=.01, store_internal=True)
    assert np.array_equal(result["states"], result["internal_states"][result["sample_indices"]])
    assert np.array_equal(result["times"], result["internal_times"][result["sample_indices"]])
    assert np.allclose(np.diff(result["internal_times"]), result["diagnostics"]["accepted_dt"], atol=1e-17)
    assert np.sum(result["attempt_diagnostics"]["accepted"]) == len(result["diagnostics"]["accepted_dt"])
    assert np.all(result["diagnostics"]["maximum_volume_relative_error"] <= model.volume_tolerance)
    assert np.all(result["diagnostics"]["energy_change"] <= 1e-12)
    assert result["topology_changes"] == 0
    assert not result["cap_or_symmetry_projection"]
    assert not result["self_intersection_checked"]


def test_failed_integration_preserves_last_valid_mesh_clock_and_audit_trail():
    model = fixture()
    vertices, _ = model.perturb_vertices()
    with pytest.raises(VertexIntegrationError, match="maximum step budget") as caught:
        model.integrate(.02, .01, initial_vertices=vertices, sample_interval=.02,
                        store_internal=True, maximum_steps=1)
    partial = caught.value.partial_result
    assert not partial["complete"]
    assert partial["final_time"] == .01
    assert len(partial["times"]) == 1
    assert len(partial["diagnostics"]["accepted_dt"]) == 1
    assert np.array_equal(partial["final_vertices"], partial["internal_states"][-1])
    assert np.array_equal(partial["times"], partial["internal_times"][partial["sample_indices"]])
    assert np.sum(partial["attempt_diagnostics"]["accepted"]) == 1
    assert np.max(abs(model.volumes_and_gradients(partial["final_vertices"])[0]/model.target_volumes-1)) <= model.volume_tolerance


def test_readout_contact_line_opening_and_metric_have_no_symmetry_constraints():
    model = fixture()
    geometry = model.geometry(model.initial_vertices)
    assert np.all(geometry["young_opening_angles"] > 0)
    assert geometry["mean_opening_angle"] < math.pi
    assert geometry["contactline_anisotropy"] < 1e-14
    assert geometry["interface_planarity"] == 0
    assert len(model.initial_vertices)*3 > 100


def test_invalid_topology_and_quality_fail_explicitly():
    model = fixture()
    with pytest.raises(ValueError, match="closed"):
        VertexDoublet(model.initial_vertices, [model.cell_faces[0][:-1], model.cell_faces[1]], model.interface_faces)
    broken = model.initial_vertices.copy()
    broken[model.physical_faces[0, 0]] = broken[model.physical_faces[0, 1]]
    assert not model.quality(broken)["passed"]
    with pytest.raises(FloatingPointError, match="quality"):
        model.step(broken, .01)
    with pytest.raises(ValueError, match="volume constraints"):
        model.step(model.initial_vertices*1.01, .01)


@pytest.mark.parametrize("kwargs", [dict(volume_tolerance=0), dict(mobility=0),
                                      dict(gamma_medium=-1), dict(maximum_backtracks=-1),
                                      dict(minimum_triangle_quality=2), dict(armijo=1)])
def test_invalid_solver_inputs(kwargs):
    with pytest.raises(ValueError):
        fixture(**kwargs)
