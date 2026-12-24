import copy
import json

import numpy as np
import pytest
from scipy.special import expit

from embryo.compaction_benchmark import make_case
from embryo.mechanical_calibration_metrics import force_diagnostics, observe, stationarity
from embryo.mechanics_float64_reference import rhs


def specimen(count=2):
    sim = make_case(dict(kind="doublet", radius=.3, grid=24, extent=1.12,
                         dt=.001875))
    if count == 1:
        for name in ("phi", "phase_carry", "target", "ids", "parents", "activator",
                     "inhibitor", "fate", "polarity", "due"):
            setattr(sim, name, getattr(sim, name)[:1].copy())
        sim.chemical_correction = sim.chemical_correction[:, :1].copy()
    return sim


def test_isolated_geometry_serializes_no_infinite_nearest_distance():
    row = observe(specimen(1))
    json.dumps(row, allow_nan=False)
    assert row["nearest_center_distance"] == [None]
    assert row["nearest_distance_over_equivalent_diameter"] == [None]
    assert row["doublet_geometry"]["angle_degrees"] is None
    assert row["contact_geometry"]["occupancy_overlap_volume"] is None
    assert row["components"] == [1]
    assert row["raw_phi_max"] == row["peak_phi"][0]


def test_effective_and_visible_forces_are_independently_evaluated():
    sim = specimen()
    visible = sim.phi.astype(float)
    effective = visible + sim.phase_carry
    row = observe(sim)
    for key, p in (("force_effective", effective), ("force_visible", visible)):
        independent = rhs(p, np.ones(2), np.zeros((2, 3)), sim.target, sim.config)
        assert row[key]["max_abs"] == pytest.approx(abs(independent).max(), rel=1e-13)
        assert row[key]["rms"] == pytest.approx(np.sqrt(np.mean(independent ** 2)), rel=1e-13)
        assert row[key]["discrete_directional_dissipation"] == pytest.approx(
            np.sum(independent ** 2) * sim.dx ** 3, rel=1e-13)
        assert row[key]["interface_rms"] is not None
        assert "not the exact" in row[key]["interpretation"]
    assert row["force_effective_visible_discrepancy"]["max_abs"] > 0


def test_force_comparison_to_native_step_keeps_mixed_arithmetic_discrepancy():
    sim = specimen()
    initial = sim.phi.astype(float) + sim.phase_carry
    visible_reference = rhs(sim.phi.astype(float), np.ones(2), np.zeros((2, 3)),
                            sim.target, sim.config)
    effective_reference = rhs(initial, np.ones(2), np.zeros((2, 3)), sim.target,
                              sim.config)
    native = copy.deepcopy(sim)
    native.mechanical_step()
    actual = (native.phi.astype(float) + native.phase_carry - initial) / sim.config.dt
    # Native arithmetic starts on the visible float32 field; double evaluation
    # agrees to its rounding level, rather than being falsely claimed exact.
    visible_error = float(abs(actual - visible_reference).max())
    assert 0 < visible_error < 2e-6
    assert not np.array_equal(actual, visible_reference)
    assert abs(actual - effective_reference).max() < 2e-6
    assert force_diagnostics(initial, sim.phi.astype(float), sim.target,
                             sim.config)["force_effective_visible_discrepancy"]["max_abs"] > 0


@pytest.mark.parametrize("gap", [.15, 0., -.1])
def test_actual_axial_gap_matches_independent_sphere_geometry(gap):
    # Odd grid includes y=z=0 exactly.  Piecewise-linear x interpolation still
    # has a finite discretization error; compare against the known radius.
    from embryo.mechanical_calibration_setup import axial_contour_geometry
    n, extent, radius, width = 101, 1.2, .4, .035
    dx = 2 * extent / n
    x = (np.arange(n) + .5) * dx - extent
    xyz = np.meshgrid(x, x, x, indexing="ij")
    separation = 2 * radius + gap
    fields = np.array([expit(np.sqrt(2) * (radius - np.sqrt(
        (xyz[0] - c) ** 2 + xyz[1] ** 2 + xyz[2] ** 2)) / width)
        for c in (-separation / 2, separation / 2)])
    result = axial_contour_geometry(fields, dx, extent)
    assert result["resolved"]
    assert result["gap"] == pytest.approx(gap, abs=.002)
    assert len(result["crossings"]) == 2


def test_multiple_axial_cores_remain_unresolved():
    from embryo.mechanical_calibration_setup import axial_contour_geometry
    n, extent = 31, 1.2
    dx = 2 * extent / n
    p = np.zeros((2, n, n, n))
    p[0, 3:7, :, :] = .9
    p[0, 10:14, :, :] = .9
    p[1, 20:26, :, :] = .9
    result = axial_contour_geometry(p, dx, extent)
    assert not result["resolved"]
    assert result["gap"] is None
    assert result["reason"]
    json.dumps(result, allow_nan=False)


def late_history(force=0., moving=False, count=1):
    rows = []
    for index, time in enumerate([0., .075, .15, .225, .3]):
        rows.append(dict(time=time, volumes=[1.] * count,
            peak_phi=[.9 - (index * .02 if moving else 0)] * count,
            nearest_center_distance=[None] if count == 1 else [.5, .5],
            energy=dict(total=2.), components=[1] * count,
            force_effective=dict(max_abs=force, interface_voxels=10),
            force_visible=dict(max_abs=force, interface_voxels=10)))
    return rows


def test_small_drift_is_not_sufficient_when_force_is_not_small():
    result = stationarity(late_history(force=.02))
    assert result["late_observables_stable"]
    assert not result["force_small"]
    assert not result["candidate_equilibrium"]
    assert not result["equilibrium_established"]


def test_candidate_needs_small_force_small_drift_connected_core_and_mask():
    rows = late_history(force=1e-5, count=2)
    result = stationarity(rows)
    assert result["candidate_equilibrium"]
    assert not result["equilibrium_established"]
    rows[-1]["components"] = [2, 1]
    assert not stationarity(rows)["candidate_equilibrium"]
    rows[-1]["components"] = [1, 1]
    rows[-1]["force_effective"]["interface_voxels"] = 0
    assert not stationarity(rows)["candidate_equilibrium"]
    assert not stationarity(late_history(force=1e-5, moving=True))["candidate_equilibrium"]


def test_incomplete_stationarity_window_does_not_pass():
    result = stationarity(late_history()[:2])
    assert not result["assessed"]
    assert not result["candidate_equilibrium"]


def test_nonfinite_fields_and_polarity_are_not_silently_reinterpreted():
    sim = specimen()
    sim.config.polarity_tension = .1
    with pytest.raises(ValueError, match="zero polarity"):
        observe(sim)
    sim.config.polarity_tension = 0.
    sim.phi[0, 0, 0, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        observe(sim)
