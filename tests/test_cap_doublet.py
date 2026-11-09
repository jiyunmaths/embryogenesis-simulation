"""Independent invariants for the analytic cap-family mechanics reference."""

import math
from collections import Counter

import numpy as np
import pytest
from scipy.optimize import brentq

from embryo.contact_dynamics import CapDoublet


@pytest.mark.parametrize("a", [0.0, 0.01, 0.2, 0.8, 2.0, 10.0])
def test_volume_constraint_and_positive_height(a):
    model = CapDoublet(volume=3.7)
    h = model.height(a)
    assert h > 0
    assert math.pi*h*(h*h+3*a*a)/6 == pytest.approx(3.7, rel=2e-14)
    independent = brentq(lambda value: value**3+3*a*a*value-6*3.7/math.pi,
                        0, (6*3.7/math.pi)**(1/3)+1)
    assert h == pytest.approx(independent, rel=1e-10, abs=1e-12)


@pytest.mark.parametrize("a", [0.05, 0.3, 0.8, 1.5])
def test_energy_derivative_includes_implicit_volume_change(a):
    model = CapDoublet(volume=2.1, gamma_medium=1.4, gamma_contact=0.7)
    eps = 1e-5
    numeric = (model.energy(a+eps)-model.energy(a-eps))/(2*eps)
    assert model.energy_derivative(a) == pytest.approx(numeric, rel=2e-8, abs=2e-8)


@pytest.mark.parametrize("alpha", [0.05, 0.3, 0.6, 0.95])
def test_equilibrium_force_balance_independent_of_tension_formula(alpha):
    model = CapDoublet(gamma_medium=1.3, gamma_contact=2*1.3*alpha)
    root = brentq(model.energy_derivative, 1e-6, 10)
    g = model.geometry(root)
    assert model.equilibrium()["a"] == pytest.approx(root, rel=1e-10)
    assert math.cos(g["external_angle"]/2) == pytest.approx(alpha, abs=1e-12)
    assert model.energy_derivative(root*0.99) < 0
    assert model.energy_derivative(root*1.01) > 0


def test_one_continuous_unclipped_flow_and_dissipation_refinement():
    model = CapDoublet()
    coarse = model.integrate(0.15, 0.02, duration=2, sample_interval=0.1)
    fine = model.integrate(0.15, 0.01, duration=2, sample_interval=0.1)
    for result in (coarse, fine):
        assert np.array_equal(result["states"], result["internal_states"][result["sample_indices"]])
        assert np.array_equal(result["times"], result["internal_times"][result["sample_indices"]])
        assert np.all(result["internal_states"][:, 0] > 0)
        assert np.max(np.diff(result["internal_energies"])) <= 0
        assert np.all(np.diff(result["internal_states"][:, 1:3], axis=0) >= 0)
        assert result["diagnostics"]["radius_clipping_count"] == 0
        assert result["diagnostics"]["step_retries"] == 0
    assert fine["diagnostics"]["max_abs_energy_balance_residual"] < coarse["diagnostics"]["max_abs_energy_balance_residual"]/8
    assert fine["states"][-1, 0] > 0.15


def _signed_mesh_volume(vertices, faces):
    triangles = vertices[faces]
    return np.einsum("ij,ij->i", triangles[:, 0],
                     np.cross(triangles[:, 1], triangles[:, 2])).sum()/6


def test_mesh_closed_outward_shared_rim_and_overhang():
    model = CapDoublet()
    a = 0.45
    result = model.closed_meshes(a, polar_rings=64, azimuth_segments=128)
    volumes = []
    for cell in result["cells"]:
        vertices, faces = cell["vertices"], cell["faces"]
        edges = Counter(tuple(sorted((face[k], face[(k+1) % 3])))
                        for face in faces for k in range(3))
        assert set(edges.values()) == {2}
        directed = Counter((face[k], face[(k+1) % 3])
                           for face in faces for k in range(3))
        assert all(directed[(right, left)] == count for (left, right), count in directed.items())
        volume = _signed_mesh_volume(vertices, faces)
        assert volume > 0
        assert volume == pytest.approx(model.volume, rel=0.002)
        volumes.append(volume)
    assert volumes[0] == volumes[1]
    upper, lower = result["cells"]
    rim = result["rim_indices"]
    assert np.array_equal(upper["vertices"][rim], lower["vertices"][rim])
    assert np.array_equal(result["shared_patch"]["vertices"][1:], upper["vertices"][rim])
    assert np.array_equal(result["shared_patch"]["upper_faces"][:, ::-1],
                          result["shared_patch"]["lower_faces"])
    assert np.max(np.linalg.norm(upper["vertices"][:, :2], axis=1)) > a
    patch = result["shared_patch"]
    normals = np.cross(patch["vertices"][patch["upper_faces"]][:, 1],
                       patch["vertices"][patch["upper_faces"]][:, 2])
    assert np.all(normals[:, 2] < 0)


def test_zero_is_explicit_tangent_limit_not_nucleation():
    model = CapDoublet()
    assert model.geometry(0)["contact_area"] == 0
    assert model.geometry(0)["external_angle"] == 0
    assert model.geometry(0)["computed_volume"] == pytest.approx(model.volume)
    with pytest.raises(ValueError):
        model.integrate(0, 0.01)
    with pytest.raises(ValueError, match="nucleation"):
        model.rhs([0, 0, 0])
    with pytest.raises(ValueError):
        model.closed_meshes(0)


@pytest.mark.parametrize("kwargs", [dict(volume=0), dict(gamma_medium=0),
                                      dict(gamma_contact=0), dict(gamma_contact=2),
                                      dict(gamma_contact=3), dict(mobility=-1)])
def test_invalid_parameters(kwargs):
    with pytest.raises(ValueError):
        CapDoublet(**kwargs)


def test_no_silent_clipping_or_report_restart():
    model = CapDoublet()
    with pytest.raises(ValueError, match="integer multiple"):
        model.integrate(0.1, 0.03, duration=1, sample_interval=0.25)
    with pytest.raises(ValueError, match="nucleation"):
        model.rhs([-0.1, 0, 0])
    with pytest.raises(ValueError, match="finite"):
        model.rhs([0.1, float("nan"), 0])
