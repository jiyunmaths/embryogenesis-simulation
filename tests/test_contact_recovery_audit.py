"""Small saved-array tests for the separate numerical and physical audit gates."""
import copy
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO / "archive/study-runs/2026-11-07-contact-recovery/assess.py"
_spec = importlib.util.spec_from_file_location("contact_recovery_audit_tests", SOURCE)
audit = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(audit)


def config():
    return json.loads((REPO / "docs/contact_recovery_config.json").read_text())


def row(time=21., count=2, force=1e-5, separation=.4, energy=1.9):
    return dict(time=time, volumes=[.0335] * count, target=[.0335] * count,
        centers=[[-.2, 0., 0.], [.2, 0., 0.]][:count], peak_phi=[.988] * count,
        min_phi=[0.] * count, max_volume_error=.001, boundary_occupancy=0.,
        min_radius_voxels=14., clipped_fraction=0., interface_voxels=3.,
        components=[1] * count, nearest_center_distance=[separation] * count if count == 2 else [None],
        high_core_components=[1] * count, high_core_volume=[.007] * count,
        high_core_overlap_volume=0. if count == 2 else None,
        axial_contour_geometry=dict(resolved=True, gap=.03 if count == 2 else None),
        physical_rhs_effective=dict(max_abs=force, interface_voxels=10),
        physical_rhs_visible=dict(max_abs=force, interface_voxels=10), energy=dict(total=energy))


def rows(end=21., **kwargs):
    return [row(round(end - .6 + i * .15, 12), **kwargs) for i in range(5)]


def save_fields(path, carry=0., count=2):
    values = np.zeros((count, 5, 5, 5), dtype=np.float32)
    values[:, 1:4, 1:4, 1:4] = .5
    correction = np.zeros(values.shape, dtype=float)
    correction[:, 2, 2, 2] = carry
    np.savez_compressed(path, phi=values, phase_carry=correction, target=np.full(count, .0335))


def test_complete_window_cannot_silently_drop_force_spike():
    history = rows()
    assert len(audit.window_rows(history, 21., .15, .6)) == 5
    del history[2]
    with pytest.raises(ValueError, match="Exactly one"):
        audit.window_rows(history, 21., .15, .6)


def test_stationarity_requires_both_representations_and_entire_window():
    c = config()
    history = rows()
    assert audit.stationarity(history, c["limits"], c["recovery_limits"])["candidate_equilibrium"]
    history[1]["physical_rhs_visible"]["max_abs"] = .000101
    result = audit.stationarity(history, c["limits"], c["recovery_limits"])
    assert not result["candidate_equilibrium"] and not result["force_small"]
    assert result["late_observables_stable"]


def test_low_motion_does_not_replace_force_screen():
    c = config()
    result = audit.stationarity(rows(force=.001), c["limits"], c["recovery_limits"])
    assert result["late_observables_stable"] and not result["candidate_equilibrium"]


def test_negative_force_norm_is_not_a_candidate_equilibrium():
    c = config()
    assert not audit.stationarity(rows(force=-1e-5), c["limits"], c["recovery_limits"])["candidate_equilibrium"]


@pytest.mark.parametrize("damage", ["lost", "split", "overlap"])
def test_high_purity_damage_is_physical_failure_not_numerical_rejection(damage):
    c = config()
    history = rows()
    if damage == "lost":
        history[0]["high_core_volume"][0] = 0.
    elif damage == "split":
        history[0]["high_core_components"][0] = 2
    else:
        history[0]["high_core_overlap_volume"] = 1e-10
    assert not audit.core_integrity(history, c["recovery_limits"])["passed"]
    assert audit.numerical_rows(history, c["limits"], 2) == []
    assert not audit.stationarity(history, c["limits"], c["recovery_limits"])["candidate_equilibrium"]


def test_late_energy_drift_rejects_candidate_without_rejecting_numerics():
    c = config()
    history = rows()
    history[0]["energy"]["total"] *= 1.02
    assert audit.numerical_rows(history, c["limits"], 2) == []
    assert not audit.stationarity(history, c["limits"], c["recovery_limits"])["candidate_equilibrium"]


@pytest.mark.parametrize("name,value", [("max_volume_error", .05), ("boundary_occupancy", 1e-8),
                                        ("clipped_fraction", 1e-10), ("min_radius_voxels", 3.9),
                                        ("interface_voxels", 2.)])
def test_numerical_thresholds_remain_strict(name, value):
    value_row = row()
    value_row[name] = value
    assert audit.numerical_rows([value_row], config()["limits"], 2)


def test_saved_volume_error_cannot_hide_wrong_cell_amounts():
    value_row = row()
    value_row["volumes"][0] *= .9
    assert audit.numerical_rows([value_row], config()["limits"], 2)


def test_effective_field_comparison_includes_carry(tmp_path):
    a, b = tmp_path / "a.npz", tmp_path / "b.npz"
    save_fields(a)
    save_fields(b, carry=.012)
    assert audit.field_difference(a, b) == pytest.approx(.012)
    assert audit.field_difference(a, a) == 0.


def test_common_state_needs_gap_and_uses_isolated_pair_normalization():
    c = config()
    first, second, isolated = row(), row(energy=1.902), row(count=1, energy=1.)
    result = audit.compare_rows(first, second, isolated, .001, .2, c["recovery_limits"])
    assert result["values"]["energy_over_isolated_pair"] == pytest.approx(.001)
    second["axial_contour_geometry"]["gap"] = None
    assert not audit.compare_rows(first, second, isolated, .001, .2, c["recovery_limits"])["passed"]


def test_clock_gate_detects_effective_field_disagreement(tmp_path):
    a, b = tmp_path / "a.npz", tmp_path / "b.npz"
    save_fields(a)
    save_fields(b, carry=.02)
    result = audit.clock_comparison(a, b, row(), row(), .2, config()["limits"])
    assert not result["passed"] and not result["checks"]["field"]
    assert result["checks"]["volume"] and result["checks"]["center"]


def test_clock_gate_accepts_its_registered_at_most_boundary(tmp_path):
    a, b = tmp_path / "a.npz", tmp_path / "b.npz"
    save_fields(a)
    save_fields(b, carry=.012)
    limits = config()["limits"]
    limits["field"] = audit.field_difference(a, b)
    result = audit.clock_comparison(a, b, row(), row(), .2, limits)
    assert result["passed"] and result["checks"]["field"]


def test_hash_mutation_and_artifact_escape_are_rejected(tmp_path):
    path = tmp_path / "history.json"
    path.write_text("[]")
    pins = {path.name: audit.digest(path)}
    assert audit._verify_map(pins, tmp_path) == 1
    path.write_text("[1]")
    with pytest.raises(ValueError, match="changed"):
        audit._verify_map(pins, tmp_path)
    with pytest.raises(ValueError, match="leaves"):
        audit._verify_map({"../outside": "x"}, tmp_path)


def test_exact_translation_checks_carry_and_targets(tmp_path):
    prepared, initial = tmp_path / "prepared.npz", tmp_path / "initial.npz"
    save_fields(prepared, carry=1e-10)
    save_fields(initial, carry=1e-10)
    audit._verify_translation(prepared, initial, 0)
    save_fields(initial, carry=0.)
    with pytest.raises(ValueError, match="phase_carry"):
        audit._verify_translation(prepared, initial, 0)


def test_energy_advantage_must_exceed_matched_clock_discrepancy():
    c = config()
    histories, jobs = {}, {}
    for clock, excess in (("coarse", -.01), ("fine", -.009)):
        pair, single = "pair_" + clock, "baseline_single_isolated_g160_" + clock
        jobs[pair] = dict(kind="doublet", phase="recovery", preparation="tangent", direction=1, clock=clock)
        jobs[single] = dict(kind="single")
        histories[pair] = rows(energy=2 * (1 + excess))
        histories[single] = rows(count=1, energy=1.)
    result = audit._energy_comparisons(histories, jobs, c)[0]
    assert result["resolved_negative"]
    histories["pair_fine"] = rows(energy=2 * (1 - .003))
    result = audit._energy_comparisons(histories, jobs, c)[0]
    assert result["largest_excess"] < 0 and not result["resolved_negative"]


def test_per_step_extrema_cannot_contradict_sampled_fields():
    limits = config()["limits"]
    history = rows()
    result = dict(maxima=dict(volume=.0001, boundary=0., clipping=0.), min_radius=14.)
    with pytest.raises(ValueError, match="contradict"):
        audit._check_extrema(result, history, limits)


def test_missing_protocol_cannot_be_complete_or_passed(tmp_path):
    result = audit.review(tmp_path)
    assert result["complete"] is False and result["passed"] is False


def registered_jobs():
    jobs = []
    for kind, prep in (("single", "isolated"), ("doublet", "tangent"), ("doublet", "overlap")):
        for clock in ("coarse", "fine"):
            jobs.append(dict(key=f"baseline_{kind}_{prep}_g160_{clock}", phase="baseline",
                kind=kind, preparation=prep, clock=clock, direction=0))
    for prep in ("tangent", "overlap"):
        for clock in ("coarse", "fine"):
            for label, direction in (("compress", -1), ("separate", 1)):
                jobs.append(dict(key=f"recovery_doublet_{prep}_{label}_g160_{clock}", phase="recovery",
                    kind="doublet", preparation=prep, clock=clock, direction=direction,
                    parent=f"baseline_doublet_{prep}_g160_{clock}"))
    return jobs


def test_review_separates_numerical_acceptance_from_failed_recovery(tmp_path, monkeypatch):
    """The summary layer uses small saved fields; reconstruction is tested separately."""
    c, jobs = config(), registered_jobs()
    (tmp_path / "protocol.json").write_text(json.dumps(dict(config=c, jobs=jobs, expected_paths=14)))
    for job in jobs:
        directory = tmp_path / "cases" / job["key"]
        directory.mkdir(parents=True)
        (directory / "result.json").write_text("{}")
        save_fields(directory / "endpoint.npz", count=1 if job["kind"] == "single" else 2)
        save_fields(directory / "checkpoint_t15.npz", count=1 if job["kind"] == "single" else 2)
    monkeypatch.setattr(audit, "_verify_provenance", lambda protocol, root: dict(passed=True))
    def fixture_case(root, job, protocol, state):
        count = 1 if job["kind"] == "single" else 2
        start = 3. if job["phase"] == "baseline" else 15.
        history = [row(round(start + .15 * i, 12), count=count, energy=1. if count == 1 else 1.9)
                   for i in range(round((21-start)/.15)+1)]
        if job["phase"] == "recovery":
            # The perturbation remains displaced: numerically valid, recovery fails.
            for value in history:
                value["nearest_center_distance"] = [.428, .428]
        screens = {"21.000": audit.stationarity(rows(count=count), c["limits"], c["recovery_limits"])}
        if job["phase"] == "baseline":
            screens["15.000"] = copy.deepcopy(screens["21.000"])
        record = dict(complete=True, passed=True, worker_passed=True, stationarity=screens,
                      core_integrity=dict(passed=True))
        samples = {f"{time:.3f}": "endpoint.npz" for time in audit.sample_times(job, c)}
        return record, history, samples, root / "cases" / job["key"]
    monkeypatch.setattr(audit, "_audit_case", fixture_case)
    result = audit.review(tmp_path)
    assert result["complete"] and result["passed"]
    assert len(result["clock_pairs"]) == 10
    assert not result["physics"]["all_perturbations_recovered"]
    assert not result["physics"]["finite_stationary_bound_pair_candidate"]
    assert result["physics"]["recovery_clock_categories_agree"]
    assert not result["spatial_convergence_established"]


def test_review_missing_case_or_failed_worker_does_not_pass(tmp_path, monkeypatch):
    jobs = registered_jobs()
    (tmp_path / "protocol.json").write_text(json.dumps(dict(config=config(), jobs=jobs, expected_paths=14)))
    monkeypatch.setattr(audit, "_verify_provenance", lambda protocol, root: dict(passed=True))
    failed = tmp_path / "cases" / jobs[0]["key"]
    failed.mkdir(parents=True)
    (failed / "failure.json").write_text("{}")
    result = audit.review(tmp_path)
    assert not result["complete"] and not result["passed"]
    assert len(result["pending"]) == 14
    assert result["cases"][jobs[0]["key"]]["worker_failure"]


def test_review_provenance_failure_is_explicit(tmp_path, monkeypatch):
    (tmp_path / "protocol.json").write_text(json.dumps(dict(config=config(), jobs=registered_jobs(), expected_paths=14)))
    def invalid(protocol, root):
        raise ValueError("Pinned artifact changed")
    monkeypatch.setattr(audit, "_verify_provenance", invalid)
    result = audit.review(tmp_path)
    assert not result["complete"] and not result["passed"]
    assert "Pinned artifact changed" in result["errors"][0]
