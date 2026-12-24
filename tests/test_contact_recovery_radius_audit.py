"""Regression coverage for representation-consistent passive radius auditing."""
import copy
import fcntl
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO / "archive/study-reviews/2026-11-07-contact-recovery-audit-recovery/review.py"
spec = importlib.util.spec_from_file_location("contact_radius_recovery_tests", SOURCE)
recovery = importlib.util.module_from_spec(spec)
spec.loader.exec_module(recovery)
original = recovery.load_original()
LIMITS = dict(volume=.05, boundary=1e-8, clipping=0., radius=4.)


def fixture():
    # Actual failing minimum and observation from the fine tangent baseline.
    result = dict(min_radius=14.205576876443933,
                  maxima=dict(volume=.02, boundary=1e-19, clipping=0.))
    history = [dict(min_radius_voxels=14.206, max_volume_error=.019,
                    boundary_occupancy=0., clipped_fraction=0.),
               dict(min_radius_voxels=14.20557687128994, max_volume_error=.02,
                    boundary_occupancy=1e-19, clipped_fraction=0.)]
    return result, history


def test_actual_radius_discrepancy_fails_original_and_passes_same_representation():
    result, history = fixture()
    saved = copy.deepcopy((result, history))
    with pytest.raises(ValueError, match="minimum radius contradicts"):
        original._check_extrema(result, history, LIMITS)
    report = recovery.check_consistent_extrema(original._check_extrema, result, history,
        LIMITS, [14.20557687872679])
    assert report["passed"] and report["consistency_allowance"] == 1e-12
    assert report["original_cross_representation_difference"] > 5e-9
    assert (result, history) == saved


def test_native_radius_preserves_float32_occupancy_arithmetic():
    from embryo.model import occupancy
    phi = np.random.default_rng(14).uniform(.05, .95, (2, 20, 20, 20)).astype(np.float32)
    dx = .014
    expected = float(np.min((3 * (occupancy(phi).sum(axis=(1, 2, 3), dtype=np.float64)
                                 * dx**3) / (4*np.pi))**(1/3) / dx))
    assert recovery.native_radius(phi, dx) == expected
    promoted = float(np.min((3 * (occupancy(phi.astype(float)).sum(axis=(1, 2, 3))
                                 * dx**3) / (4*np.pi))**(1/3) / dx))
    assert abs(promoted - expected) > 1e-12


@pytest.mark.parametrize("damage", ["dtype", "nan", "zero", "spacing"])
def test_native_radius_rejects_unsupported_or_unsafe_inputs(damage):
    phi = np.full((1, 4, 4, 4), .5, dtype=np.float32)
    dx = .014
    if damage == "dtype": phi = phi.astype(float)
    if damage == "nan": phi[0, 0, 0, 0] = np.nan
    if damage == "zero": phi.fill(0)
    if damage == "spacing": dx = 0
    with pytest.raises(ValueError): recovery.native_radius(phi, dx)


def test_reconstructed_native_radius_still_rejects_a_false_minimum():
    result, history = fixture()
    with pytest.raises(ValueError, match="minimum radius contradicts"):
        recovery.check_consistent_extrema(original._check_extrema, result, history,
                                         LIMITS, [result["min_radius"] - 1e-8])


def test_effective_initial_seed_remains_part_of_accumulator_bound():
    result, history = fixture()
    history[0]["min_radius_voxels"] = result["min_radius"] - 1e-6
    with pytest.raises(ValueError, match="minimum radius contradicts"):
        recovery.check_consistent_extrema(original._check_extrema, result, history,
                                         LIMITS, [15.])


@pytest.mark.parametrize("damage", ["volume", "boundary", "clipping", "radius"])
def test_physical_limits_are_not_relaxed(damage):
    result, history = fixture()
    if damage == "radius": result["min_radius"] = 3.999
    else: result["maxima"][damage] = dict(volume=.05, boundary=1e-8, clipping=1e-15)[damage]
    with pytest.raises(ValueError, match="extrema failed"):
        recovery.check_consistent_extrema(original._check_extrema, result, history, LIMITS, [14.3])


@pytest.mark.parametrize("name,column", [("volume", "max_volume_error"),
                                         ("boundary", "boundary_occupancy"),
                                         ("clipping", "clipped_fraction")])
def test_all_other_observation_consistency_checks_remain(name, column):
    result, history = fixture()
    history[0][column] = result["maxima"][name] + 1e-8
    with pytest.raises(ValueError, match="extrema contradict"):
        recovery.check_consistent_extrema(original._check_extrema, result, history, LIMITS, [14.3])


@pytest.mark.parametrize("values", [[], [3.999], [float("nan")]])
def test_missing_or_unsafe_native_checkpoint_rejected(values):
    result, history = fixture()
    with pytest.raises(ValueError, match="native checkpoint"):
        recovery.check_consistent_extrema(original._check_extrema, result, history, LIMITS, values)


def test_coordinator_lock_rejects_active_study(tmp_path):
    path = tmp_path / "coordinator.lock"
    path.touch()
    with path.open("r") as stream:
        fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with pytest.raises(ValueError, match="still running"):
            with recovery.coordinator_idle(tmp_path): pass
    with recovery.coordinator_idle(tmp_path): pass


def test_native_checkpoint_reconstruction_requires_hash_and_observation_time(tmp_path):
    root = tmp_path
    directory = root / "cases" / "example"
    directory.mkdir(parents=True)
    (root / "spec.json").write_text(json.dumps(dict(grid=160, start=15., end=21.)))
    path = directory / "endpoint.npz"
    phi = np.full((2, 20, 20, 20), .5, dtype=np.float32)
    config = dict(extent=1.12, grid=160)
    np.savez(path, phi=phi, metadata=json.dumps(dict(observation=dict(time=21.), config=config)))
    job = dict(spec="spec.json", phase="recovery")
    result = dict(field_samples={"21.000": "endpoint.npz"},
                  saved_sha256={"endpoint.npz": recovery.digest(path)})
    assert recovery.checkpoint_radii(directory, job, {}, result, original) == [recovery.native_radius(phi, 2 * 1.12 / 160)]
    result["saved_sha256"]["endpoint.npz"] = "changed"
    with pytest.raises(ValueError, match="changed"):
        recovery.checkpoint_radii(directory, job, {}, result, original)
    np.savez(path, phi=phi, metadata=json.dumps(dict(observation=dict(time=20.), config=config)))
    result["saved_sha256"]["endpoint.npz"] = recovery.digest(path)
    with pytest.raises(ValueError, match="clock differs"):
        recovery.checkpoint_radii(directory, job, {}, result, original)
    config["extent"] = 2.24
    np.savez(path, phi=phi, metadata=json.dumps(dict(observation=dict(time=21.), config=config)))
    result["saved_sha256"]["endpoint.npz"] = recovery.digest(path)
    with pytest.raises(ValueError, match="grid or extent"):
        recovery.checkpoint_radii(directory, job, {}, result, original)


def test_preflight_rejects_a_different_failure(tmp_path):
    (tmp_path / "protocol.json").write_text("{}")
    (tmp_path / "status.json").write_text(json.dumps(dict(state="complete", passed=False,
        failed=[], completed=list(range(14)))))
    (tmp_path / "review.json").write_text(json.dumps(dict(errors=["field mismatch"], pending=[])))
    with pytest.raises(ValueError, match="radius-only"):
        recovery.preflight(tmp_path)


def test_new_report_cannot_overwrite_original(tmp_path):
    original_report = tmp_path / "review.json"
    original_report.write_text("original")
    with pytest.raises(ValueError, match="new output"):
        recovery.run_review(tmp_path, original_report)
    assert original_report.read_text() == "original"
