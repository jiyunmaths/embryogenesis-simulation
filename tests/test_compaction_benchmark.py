import copy
import json

import numpy as np
import pytest
from scipy.special import expit

from embryo.compaction_benchmark import (advance, angle_from_normals, contour_radius,
    doublet_geometry, energy_parts, make_case, observe, run_case, stationarity)
from embryo.mechanics_float64_reference import rhs
from embryo.model import Config, occupancy


def specification(**kwargs):
    return dict(kind="doublet", radius=.3, grid=32, extent=1.12,
                dt=.001875, end=.00375, interval=.001875) | kwargs


@pytest.mark.parametrize("radius", [.2, .4])
def test_diffuse_contour_radius_is_not_equivalent_radius(radius):
    level = contour_radius(radius, .085)
    assert 0 < level < radius


@pytest.mark.parametrize("kind,count", [("doublet", 2), ("cube8", 8)])
def test_initial_target_is_discrete_occupancy_equivalent_volume(kind, count):
    sim = make_case(specification(kind=kind))
    effective = sim.phi.astype(float) + sim.phase_carry
    volume = occupancy(effective).sum(axis=(1, 2, 3)) * sim.dx ** 3
    assert len(sim.ids) == count
    assert np.allclose(volume, 4 * np.pi * .3 ** 3 / 3, rtol=2e-10)
    assert sim.compaction_setup["initial_isocontour_gap"] > 0
    assert sim.compaction_setup["initial_center_separation"] == .6
    assert not sim.config.feedback and not sim.config.polarity_enabled
    assert not sim.config.signaling and not sim.divisions
    assert np.isinf(sim.due).all()


def test_advance_is_existing_reference_arithmetic_with_carry():
    sim = make_case(specification())
    oracle = copy.deepcopy(sim)
    chemical = sim.activator.copy()
    target = sim.target.copy()
    oracle.mechanical_step()
    advance(sim)
    assert np.array_equal(sim.phi, oracle.phi)
    assert np.array_equal(sim.phase_carry, oracle.phase_carry)
    assert np.array_equal(sim.activator, chemical)
    assert np.array_equal(sim.target, target)
    assert sim.time == sim.config.dt and sim.step_number == 1
    assert not sim.divisions


def test_discrete_energy_directional_derivative_matches_independent_rhs():
    c = Config(grid=12, extent=1.2, dt=.0001, interface_width=.13,
               fate_tension=0., fate_adhesion=0., polarity_tension=0.)
    rng = np.random.default_rng(106)
    p = rng.uniform(.1, .9, size=(3, 12, 12, 12))
    target = occupancy(p).sum(axis=(1, 2, 3)) * (2 * c.extent / c.grid) ** 3 * 1.01
    direction = rng.normal(size=p.shape)
    direction /= np.linalg.norm(direction)
    delta = 1e-5
    finite = (energy_parts(p + delta * direction, target, c)["total"] -
              energy_parts(p - delta * direction, target, c)["total"]) / (2 * delta)
    force = rhs(p, np.ones(3), np.zeros((3, 3)), target, c)
    expected = -np.sum(force * direction) * (2 * c.extent / c.grid) ** 3
    assert finite == pytest.approx(expected, rel=2e-6, abs=1e-9)


@pytest.mark.parametrize("angle", [0., 30., 90., 150., 180.])
def test_actual_surface_normal_angle_convention(angle):
    half = np.deg2rad((180 - angle) / 2)
    a = [np.sin(half), np.cos(half)]
    b = [-np.sin(half), np.cos(half)]
    assert angle_from_normals(a, b) == pytest.approx(angle, abs=1e-6)


def test_normal_angle_rejects_zero_gradient():
    with pytest.raises(ValueError):
        angle_from_normals([0, 0], [1, 0])


def sphere_pair(separation):
    n, extent, radius, width = 80, 1.2, .5, .04
    dx = 2 * extent / n
    axis = (np.arange(n) + .5) * dx - extent
    xyz = np.stack(np.meshgrid(axis, axis, axis, indexing="ij"))
    fields = []
    for center in (-separation / 2, separation / 2):
        distance = np.sqrt((xyz[0] - center) ** 2 + xyz[1] ** 2 + xyz[2] ** 2)
        fields.append(expit(np.sqrt(2) * (radius - distance) / width))
    return np.array(fields), dx, extent


def test_measured_isosurface_tangents_agree_with_spherical_cap_geometry():
    p, dx, extent = sphere_pair(.7)
    measured = doublet_geometry(p, dx, extent)
    expected = 2 * np.degrees(np.arccos(.7 / (2 * .5)))
    assert measured["resolved"]
    assert measured["angle_degrees"] == pytest.approx(expected, abs=3.)
    assert measured["rim_radius"] == pytest.approx(np.sqrt(.5 ** 2 - .35 ** 2), abs=dx)
    assert "proxy" in measured["interpretation"]


def test_separated_cells_have_no_invented_contact_angle():
    p, dx, extent = sphere_pair(1.15)
    measured = doublet_geometry(p, dx, extent)
    assert not measured["resolved"]
    assert measured["angle_degrees"] is None
    assert measured["projected_overlap_area"] == 0
    assert "No resolved" in measured["reason"]


def test_observe_reports_energy_and_diffuse_shape_not_fate():
    sim = make_case(specification())
    row = observe(sim)
    assert np.allclose(row["volumes"], sim.target, rtol=2e-10)
    assert row["boundary_occupancy"] < .01
    assert row["components"] == [1, 1]
    assert len(row["shell_overlap"]) == 2
    assert row["energy"]["total"] == pytest.approx(sum(
        value for key, value in row["energy"].items() if key != "total"))
    assert not row["doublet_geometry"]["resolved"]
    assert "identity" not in row


def test_short_worker_records_fields_progress_and_unfinished_stationarity(tmp_path):
    folder = tmp_path / "case"
    result = run_case(specification(), folder)
    assert result["complete"] and result["passed"]
    assert result["observations"] == 3
    assert not result["stationarity"]["assessed"]
    assert not result["stationarity"]["equilibrium_established"]
    assert result["checks"]["connectivity"]
    assert set(result["saved_sha256"]) == {"history.json", "setup.json", "endpoint.npz"}
    assert result["endpoint_sha256"] == result["saved_sha256"]["endpoint.npz"]
    with np.load(folder / "endpoint.npz", allow_pickle=False) as z:
        assert z["phi"].dtype == np.float32
        assert z["phase_carry"].dtype == np.float64
        assert z["phi"].shape == z["phase_carry"].shape
        assert json.loads(str(z["metadata"]))["time"] == .00375
    assert json.loads((folder / "progress.json").read_text())["state"] == "complete"
    with pytest.raises(FileExistsError):
        run_case(specification(), folder)


def test_quality_failure_is_saved_and_does_not_create_accepted_endpoint(tmp_path):
    folder = tmp_path / "bad"
    with pytest.raises(FloatingPointError):
        run_case(specification(checks={"radius": 100.}), folder)
    assert (folder / "failure.json").exists()
    assert not (folder / "result.json").exists()


def test_disconnected_initial_core_is_rejected_and_saved(tmp_path, monkeypatch):
    sim = make_case(specification())
    sim.phi[0, 2:4, 2:4, 2:4] = .9
    sim.phase_carry[0, 2:4, 2:4, 2:4] = 0.
    assert observe(sim)["components"][0] == 2
    monkeypatch.setattr("embryo.compaction_benchmark.make_case", lambda spec: sim)
    folder = tmp_path / "disconnected"
    with pytest.raises(FloatingPointError, match="singly connected"):
        run_case(specification(), folder)
    assert (folder / "failure.json").exists()


def test_stationarity_diagnostic_is_independent_of_numerical_acceptance():
    base = dict(volumes=[1., 1.], peak_phi=[.9, .9],
                nearest_center_distance=[.5, .5], energy={"total": 2.})
    history = [dict(base, time=t) for t in [0., .075, .15, .225, .3]]
    assert stationarity(history)["stationary"]
    assert stationarity(history)["late_observables_stable"]
    assert not stationarity(history)["equilibrium_established"]
    history[-1] = dict(history[-1], peak_phi=[.8, .9])
    assert not stationarity(history)["stationary"]
