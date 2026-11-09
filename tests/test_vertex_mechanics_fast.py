"""Same-equation qualification of compiled vertex arithmetic."""
import importlib.util
from pathlib import Path
import sys

import numpy as np
import pytest

ROOT = Path(__file__).parents[1]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT/path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


BASE = load("_fast_test_base", "embryo/vertex_doublet.py")
FAST = load("_fast_test_candidate", "embryo/vertex_mechanics_fast.py")
CAP = load("_fast_test_cap", "embryo/contact_dynamics.py")


def pair(polar, azimuth):
    cap = CAP.CapDoublet()
    mesh = cap.closed_meshes(cap.equilibrium()["a"], polar_rings=polar, azimuth_segments=azimuth)
    first = BASE.VertexDoublet.from_cap_mesh(mesh)
    other = FAST.VertexDoublet(first.initial_vertices, first.cell_faces, first.interface_faces,
        target_volumes=first.target_volumes)
    return first, other


@pytest.mark.parametrize("level", [(3, 8), (6, 24), (9, 36), (12, 48)])
def test_triangle_quantities_and_constrained_forces_match_numpy(level):
    first, other = pair(*level)
    distorted, _ = first.perturb_vertices()
    rotation = np.array([[0., -1., 0.], [0., 0., 1.], [-1., 0., 0.]])
    for vertices in [first.initial_vertices, distorted, distorted@rotation+[.4, -.3, .8]]:
        a, ga = first.energy_gradient(vertices)
        b, gb = other.energy_gradient(vertices)
        np.testing.assert_allclose(a, b, atol=3e-12, rtol=3e-14)
        np.testing.assert_allclose(ga, gb, atol=3e-14, rtol=3e-12)
        for a, b in zip(first.volumes_and_gradients(vertices), other.volumes_and_gradients(vertices)):
            np.testing.assert_allclose(a, b, atol=3e-14, rtol=3e-13)
        np.testing.assert_allclose(first.metric_weights(vertices), other.metric_weights(vertices), atol=3e-15, rtol=3e-14)
        va, da = first.velocity(vertices)
        vb, db = other.velocity(vertices)
        np.testing.assert_allclose(va, vb, atol=3e-13, rtol=1e-10)
        for key in ["dissipation_rate", "energy_rate", "volumes", "multipliers"]:
            np.testing.assert_allclose(da[key], db[key], atol=3e-12, rtol=3e-11)
        qa, qb = first.quality(vertices), other.quality(vertices)
        assert qa["passed"] == qb["passed"]
        for key in ["minimum_triangle_quality", "minimum_area_scaled", "minimum_edge_scaled"]:
            assert qa[key] == pytest.approx(qb[key], abs=3e-15, rel=3e-14)


def test_short_trajectory_and_volume_retraction_match_without_clipping():
    first, other = pair(6, 24)
    initial, _ = first.perturb_vertices()
    a, b = initial.copy(), initial.copy()
    for _ in range(40):
        a, da = first.step(a, .005)
        b, db = other.step(b, .005)
        assert da["accepted_dt"] == db["accepted_dt"]
        assert da["backtracks"] == db["backtracks"]
        assert da["radius_or_shape_clipping_count"] == db["radius_or_shape_clipping_count"] == 0
        np.testing.assert_allclose(a, b, atol=3e-12, rtol=0)
        np.testing.assert_allclose(other.volumes_and_gradients(b)[0], first.target_volumes, atol=1e-11, rtol=0)


def test_compiled_derivatives_in_independent_random_directions():
    _, model = pair(6, 24)
    vertices, _ = model.perturb_vertices()
    rng = np.random.default_rng(129)
    _, g = model.energy_gradient(vertices)
    _, G = model.volumes_and_gradients(vertices)
    for _ in range(3):
        direction = rng.normal(size=vertices.shape)
        direction /= np.linalg.norm(direction)
        eps = 2e-6
        dE = (model.energy_gradient(vertices+eps*direction)[0]-model.energy_gradient(vertices-eps*direction)[0])/(2*eps)
        dV = (model.volumes_and_gradients(vertices+eps*direction)[0]-model.volumes_and_gradients(vertices-eps*direction)[0])/(2*eps)
        assert dE == pytest.approx(np.sum(g*direction), abs=4e-8, rel=4e-7)
        np.testing.assert_allclose(dV, np.einsum('kij,ij->k', G, direction), atol=3e-9, rtol=3e-7)


def test_readouts_are_not_cached_for_mutated_coordinate_arrays():
    _, model = pair(3, 8)
    x = model.initial_vertices.copy()
    original = model.energy_gradient(x)[0]
    x[0, 0] += .01
    assert model.energy_gradient(x)[0] != original


def test_invalid_and_degenerate_inputs_are_rejected():
    _, model = pair(3, 8)
    x = model.initial_vertices.copy()
    with pytest.raises(ValueError):
        model.energy_gradient(np.full_like(x, np.nan))
    with pytest.raises(FloatingPointError):
        model.energy_gradient(np.zeros_like(x))
    assert not model.quality(np.zeros_like(x))["passed"]


def test_archived_wrapper_loads_its_own_pinned_reference_sibling(tmp_path):
    import shutil
    for name in ["vertex_mechanics_fast.py", "vertex_doublet.py"]:
        shutil.copy2(ROOT/"embryo"/name, tmp_path/name)
    archived = load("_archived_fast_fixture", tmp_path/"vertex_mechanics_fast.py")
    assert Path(archived._reference.__file__).resolve() == (tmp_path/"vertex_doublet.py").resolve()
    assert archived._reference is not FAST._reference
    assert archived._REFERENCE_SHA256 == FAST._REFERENCE_SHA256
