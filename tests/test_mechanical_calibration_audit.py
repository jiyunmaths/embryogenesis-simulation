"""Saved-audit tests use tiny synthetic records; no mechanics runs are needed."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


MODULE = (Path(__file__).resolve().parents[1]/
          "archive/study-runs/2026-11-07-mechanical-calibration/assess.py")
spec = importlib.util.spec_from_file_location("mechanical_calibration_saved_audit", MODULE)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def write(path, value):
    path.write_text(json.dumps(value, allow_nan=False))


def endpoint(field=0., volume=.01):
    return dict(field=np.full((1, 2, 2, 2), field), target=np.array([.01]),
        volumes=np.array([volume]), centers=np.zeros((1, 3)))


def make_study(root):
    """Manually compute a one-voxel occupancy record and its two clock paths."""
    grid, extent = 6, .6
    dx = 2*extent/grid
    peak = .75 + 2e-8
    volume = peak*peak*(3-2*peak)*dx**3
    radius = float(np.cbrt(3*volume/(4*np.pi)))
    coordinate = float((2+.5)*dx-extent)
    row = dict(time=1., volumes=[volume], target=[volume],
        centers=[[coordinate]*3], peak_phi=[peak], boundary_occupancy=0.,
        max_volume_error=0., min_radius_voxels=radius/dx,
        components=[1], core_voxels=[1], clipped_fraction=0.,
        axial_contour_geometry=dict(resolved=True, gap=None),
        doublet_geometry=dict(resolved=False, angle_degrees=None))
    limits = dict(volume=.05, boundary=1e-8, clipping=0., radius=0.,
        initial_volume=1e-9, initial_gap=1e-9, field=.01,
        relative_volume=.005, relative_center=.01)
    jobs = []
    for clock, dt in (("coarse", .1), ("fine", .05)):
        key = "single_isolated_"+clock
        case_spec = dict(kind="single", preparation="isolated", radius=radius,
            grid=grid, extent=extent, dt=dt, end=1., interval=1.)
        jobs.append(dict(key=key, clock=clock, spec=case_spec,
            **{key:case_spec[key] for key in ("kind", "preparation", "radius", "grid")}))
        directory = root/"cases"/key
        directory.mkdir(parents=True)
        initial_checks = dict(volume=True, connected_core=True, finite_volumes=True)
        write(directory/"setup.json", dict(spec=case_spec, setup={}, initial_checks=initial_checks))
        write(directory/"history.json", [dict(row, time=0.), row])
        visible = np.zeros((1, grid, grid, grid), np.float32)
        carry = np.zeros_like(visible, dtype=float)
        visible[0, 2, 2, 2] = .75
        carry[0, 2, 2, 2] = 2e-8
        np.savez(directory/"endpoint.npz", phi=visible, phase_carry=carry, target=[volume])
        np.savez(directory/"initial.npz", phi=visible, phase_carry=carry, target=[volume])
        result = dict(complete=True, passed=True, initial_checks=initial_checks,
            checks=dict(initial=True, finite=True, volume=True, boundary=True,
                        radius=True, clipping=True, connectivity=True),
            endpoint=row, stationarity=dict(candidate_equilibrium=False),
            saved_sha256={name:audit.digest(directory/name)
                          for name in ("setup.json", "history.json", "initial.npz", "endpoint.npz")})
        write(directory/"result.json", result)
    pinned = root/"pinned.txt"
    pinned.write_text("immutable source")
    write(root/"protocol.json", dict(config=dict(limits=limits, extent=extent, end=1., interval=1.),
        jobs=jobs, pinned_sha256={str(pinned):audit.digest(pinned)}))
    return jobs


def rehash_result(directory):
    result = json.loads((directory/"result.json").read_text())
    result["saved_sha256"] = {name:audit.digest(directory/name)
                             for name in result["saved_sha256"]}
    write(directory/"result.json", result)


def test_complete_saved_panel_passes_without_equilibrium_or_contact(tmp_path):
    make_study(tmp_path)
    result = audit.review(tmp_path)
    assert result["complete"] and result["passed"], result["errors"]
    assert result["completed_paths"] == 2
    assert len(result["clock_pairs"]) == 1
    assert result["clock_pairs"][0]["passed"]
    assert result["candidate_equilibria"] == result["resolvedcontacts"] == []
    json.dumps(result, allow_nan=False)


def test_registered_specification_path_schema(tmp_path):
    jobs = make_study(tmp_path)
    path = tmp_path/"protocol.json"
    protocol = json.loads(path.read_text())
    (tmp_path/"specs").mkdir()
    for job in jobs:
        specification = job["spec"]
        relative_path = "specs/"+job["key"]+".json"
        write(tmp_path/relative_path, specification)
        job["spec"] = relative_path
        job["dt"] = specification["dt"]
        protocol["pinned_sha256"][relative_path] = audit.digest(tmp_path/relative_path)
    protocol["jobs"] = jobs
    write(path, protocol)
    result = audit.review(tmp_path)
    assert result["complete"] and result["passed"], result["errors"]


def test_truncated_observation_clock_cannot_pass(tmp_path):
    jobs = make_study(tmp_path)
    directory = tmp_path/"cases"/jobs[0]["key"]
    path = directory/"history.json"
    rows = json.loads(path.read_text())
    write(path, rows[1:])
    rehash_result(directory)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("observation times" in item or "observation clock" in item for item in result["errors"])


def test_missing_result_is_pending_and_never_accepted(tmp_path):
    jobs = make_study(tmp_path)
    (tmp_path/"cases"/jobs[1]["key"]/"result.json").unlink()
    result = audit.review(tmp_path)
    assert not result["complete"] and not result["passed"]
    assert result["pending"] == [jobs[1]["key"]]
    assert not result["clock_pairs"][0]["complete"]
    assert len(result["cases"]) == 2


def test_registered_input_tamper_is_detected(tmp_path):
    make_study(tmp_path)
    (tmp_path/"pinned.txt").write_text("changed")
    result = audit.review(tmp_path)
    assert result["complete"] and not result["passed"]
    assert any("registered pins: hash mismatch" in item for item in result["errors"])


def test_saved_observation_tamper_is_detected_by_hash(tmp_path):
    jobs = make_study(tmp_path)
    path = tmp_path/"cases"/jobs[0]["key"]/"history.json"
    path.write_text(path.read_text()+" ")
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("hash mismatch: history.json" in item for item in result["errors"])


def test_phase_carry_is_reconstructed_even_if_saved_hash_is_updated(tmp_path):
    jobs = make_study(tmp_path)
    directory = tmp_path/"cases"/jobs[0]["key"]
    path = directory/"endpoint.npz"
    with np.load(path) as saved:
        payload = {key:saved[key].copy() for key in saved.files}
    payload["phase_carry"][0, 2, 2, 2] += .001
    np.savez(path, **payload)
    rehash_result(directory)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("volumes disagrees" in item for item in result["errors"])
    assert any("peak_phi disagrees" in item for item in result["errors"])


def test_small_volume_comparison_uses_relative_error():
    first, second = endpoint(volume=.01), endpoint(volume=.0101)
    result = audit.compare_clocks(first, second, .1, {})
    assert result["relative_endpoint_volume"] > .009
    assert not result["checks"]["endpoint_volume"]
    assert not result["passed"]


def test_field_comparison_catches_effective_carry_difference():
    first, second = endpoint(), endpoint(field=.02)
    result = audit.compare_clocks(first, second, .1, {})
    assert result["endpoint_field_max"] == .02
    assert not result["passed"]


def test_center_error_is_normalized_by_physical_radius():
    first, second = endpoint(), endpoint()
    second["centers"][0, 0] = .002
    result = audit.compare_clocks(first, second, .1, {})
    assert result["center_displacement_over_radius"] == .02
    assert not result["checks"]["center_position"]


def test_initial_constraint_failure_is_retained(tmp_path):
    jobs = make_study(tmp_path)
    directory = tmp_path/"cases"/jobs[0]["key"]
    path = directory/"result.json"
    result = json.loads(path.read_text())
    result["initial_checks"]["volume"] = False
    write(path, result)
    review = audit.review(tmp_path)
    assert review["complete"] and not review["passed"]
    assert len(review["cases"]) == 2
    assert any("initial constraint checks failed" in error for error in review["errors"])


def test_initial_volume_is_independently_checked(tmp_path):
    jobs = make_study(tmp_path)
    directory = tmp_path/"cases"/jobs[0]["key"]
    path = directory/"history.json"
    rows = json.loads(path.read_text())
    rows[0]["volumes"][0] *= 1.0001
    write(path, rows)
    rehash_result(directory)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("initial saved endpoint volumes disagrees" in error for error in result["errors"])


def test_initial_field_tamper_is_not_hidden_by_updated_hash(tmp_path):
    jobs = make_study(tmp_path)
    directory = tmp_path/"cases"/jobs[0]["key"]
    path = directory/"initial.npz"
    with np.load(path) as saved:
        payload = {key:saved[key].copy() for key in saved.files}
    payload["phase_carry"][0, 2, 2, 2] += .001
    np.savez(path, **payload)
    rehash_result(directory)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("initial saved endpoint peak_phi disagrees" in error for error in result["errors"])
    assert any("initial volume/gap constraints failed" in error for error in result["errors"])


def test_worker_numerical_failure_is_not_dropped(tmp_path):
    jobs = make_study(tmp_path)
    path = tmp_path/"cases"/jobs[0]["key"]/"result.json"
    result = json.loads(path.read_text())
    result["checks"]["volume"] = False
    result["passed"] = False
    write(path, result)
    result = audit.review(tmp_path)
    assert result["complete"] and not result["passed"]
    assert not result["cases"][jobs[0]["key"]]["passed"]


def test_tangent_gap_requires_actual_measured_constraint():
    row = dict(volumes=[4*np.pi*.2**3/3]*2, target=[4*np.pi*.2**3/3]*2,
               axial_contour_geometry=dict(resolved=True, gap=.001))
    result = audit._initial_checks([row], dict(radius=.2, preparation="tangent"), {}, {})
    assert not result["passed"] and not result["checks"]["initial_gap"]


def test_independent_axial_gap_uses_transverse_interpolation():
    phase = np.zeros((2, 8, 8, 8))
    # At y=z=0 four transverse corners interpolate to 0.75, with a lower
    # adjacent x sample at 0.25. Cell-centered x coordinates are -3.5..3.5.
    phase[0, 1:4, 3:5, 3:5] = .75
    phase[0, 4, 3:5, 3:5] = .25
    phase[1] = phase[0, ::-1]
    geometry = audit.axial_geometry(phase, 1., 4.)
    assert geometry["resolved"]
    assert geometry["gap"] == 0.
    # Alter one transverse corner only; the contour calculation must read
    # its interpolation contribution rather than choose a single grid line.
    phase[0, 3, 3, 3] = .25
    changed = audit.axial_geometry(phase, 1., 4.)
    assert changed["gap"] > 0.


def test_fake_saved_gap_is_rejected_against_independent_field():
    row = dict(volumes=[1., 1.], target=[1., 1.], centers=[[0., 0., 0.]]*2,
        peak_phi=[.8, .8], boundary_occupancy=0., max_volume_error=0.,
        min_radius_voxels=5., components=[1, 1], core_voxels=[4, 4],
        axial_contour_geometry=dict(resolved=True, gap=0.))
    reconstruction = dict(row, axial_contour_geometry=dict(resolved=True, gap=.02))
    assert any("axial gap disagrees" in error for error in audit._compare_saved(row, reconstruction))


def test_spatial_comparison_is_descriptive_without_field_interpolation():
    first, second = endpoint(), endpoint()
    first.update(peak_phi=[.8], boundary_occupancy=0.)
    second.update(peak_phi=[.81], boundary_occupancy=0.)
    second["field"] = np.zeros((1, 3, 3, 3))
    result = audit.spatial_observables(first, second)
    assert "field" not in result
    assert "passed" not in result


def test_nonfinite_array_comparison_rejected():
    with pytest.raises(ValueError, match="finite"):
        audit.relative_difference([np.nan], [0.])
    with pytest.raises(ValueError, match="finite"):
        audit.compare_clocks(endpoint(), endpoint(field=np.nan), .1, {})
