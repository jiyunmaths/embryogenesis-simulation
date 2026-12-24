"""Saved-data audit tests using synthetic static records, never science runs."""
from copy import deepcopy
from dataclasses import asdict
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from embryo.contact_calibration_setup import make_case
from embryo.contact_calibration_metrics import observe


MODULE = Path(__file__).resolve().parents[1] / "archive/study-runs/2026-11-07-contact-calibration/assess.py"
SPEC = importlib.util.spec_from_file_location("contact_saved_audit_test", MODULE)
audit = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(audit)


def write(path, value):
    path.write_text(json.dumps(value, allow_nan=False))


def rehash(directory):
    result = json.loads((directory / "result.json").read_text())
    result["saved_sha256"] = {name: audit.digest(directory / name) for name in audit.SAVED_FILES}
    write(directory / "result.json", result)


def metadata(sim, spec, time):
    return dict(spec=spec, config=asdict(sim.config), setup=sim.compaction_setup,
                physical_dt=sim.physical_dt, mobility=sim.interface_mobility, time=time)


def make_study(root, *, branches=1, grids=(24,), singles=True):
    registry = [dict(key="legacy", adhesion=4., repulsion=3.), dict(key="stronger", adhesion=32., repulsion=3.)][:branches]
    config = dict(end=3., interval=.075, overlap_fraction=.25, branches=registry,
        limits=dict(volume=.05, boundary=1e-8, clipping=0., radius=0., initial_volume=1e-9,
            initial_gap=1e-9, field=.01, relative_volume=.005, relative_center=.01, peak=.01,
            interface_voxels=0., late_window=.3, late_relative=.01, force_candidate=1e-4))
    conditions = [("single", "isolated", dict(key="isolated", adhesion=4., repulsion=3.))] if singles else []
    conditions += [("doublet", prep, branch) for branch in registry for prep in ("tangent", "overlap")]
    jobs = []
    for kind, prep, branch in conditions:
        for grid in grids:
            for clock, dt in (("coarse", .001875), ("fine", .0009375)):
                key = f"{kind}_{prep}_{branch['key']}_g{grid}_{clock}"
                spec = dict(kind=kind, preparation=prep, branch=branch["key"], radius=.1,
                    grid=grid, extent=.56, interface_width=.0425, surface_tension=2., mobility=2.,
                    reference_width=.085, reference_surface_tension=1., volume_stiffness=12.,
                    adhesion=branch["adhesion"], repulsion=branch["repulsion"], dt=dt,
                    end=3., interval=.075)
                if prep == "overlap":
                    spec["overlap_fraction"] = .25
                job = dict(key=key, kind=kind, preparation=prep, branch=branch["key"],
                    radius=.1, width=.0425, grid=grid, extent=.56, dt=dt, clock=clock,
                    adhesion=branch["adhesion"], repulsion=branch["repulsion"], spec=spec)
                jobs.append(job)
                directory = root / "cases" / key
                directory.mkdir(parents=True)
                sim = make_case(spec)
                row = observe(sim)
                history = [dict(deepcopy(row), time=float(t), bulk_scaled_time=float(4 * t)) for t in np.arange(41) * .075]
                for filename, time in (("initial.npz", 0.), ("endpoint.npz", 3.)):
                    np.savez_compressed(directory / filename, phi=sim.phi, phase_carry=sim.phase_carry,
                        target=sim.target, metadata=np.array(json.dumps(metadata(sim, spec, time))))
                initial = dict(volume=True, connected=True, pair_coefficients=True, physical_clock=True)
                write(directory / "setup.json", dict(spec=spec, setup=sim.compaction_setup, initial_checks=initial))
                write(directory / "history.json", history)
                write(directory / "result.json", dict(complete=True, passed=True,
                    checks=dict(initial=True, finite=True, volume=True, boundary=True, radius=True, clipping=True, connectivity=True),
                    initial_checks=initial, endpoint=history[-1], stationarity=dict(candidate_equilibrium=False), saved_sha256={}))
                rehash(directory)
    pin = root / "pin.txt"
    pin.write_text("immutable input")
    write(root / "protocol.json", dict(config=config, jobs=jobs,
        pinned_sha256={str(pin): audit.digest(pin)}, expected_paths=len(jobs)))
    return jobs


def test_saved_panel_passes_without_equilibrium_or_resolved_contact_requirement(tmp_path):
    make_study(tmp_path)
    result = audit.review(tmp_path)
    assert result["complete"] and result["passed"], result["errors"]
    assert len(result["clock_pairs"]) == 3
    assert not result["candidate_equilibria"]
    assert len(result["binding_comparisons"]) == 4
    assert all(row["complete"] for row in result["binding_comparisons"])
    assert not any(row["pair_candidate_equilibrium"] for row in result["binding_comparisons"])
    assert len(result["preparation_comparisons"]) == 2
    json.dumps(result, allow_nan=False)


def test_different_coefficient_branches_and_grids_are_not_pooled(tmp_path):
    make_study(tmp_path, branches=2, grids=(24, 32))
    result = audit.review(tmp_path)
    assert result["passed"], result["errors"]
    assert len(result["clock_pairs"]) == 10
    assert len(result["spatial"]) == 5
    pairs = [row for row in result["clock_pairs"] if row["kind"] == "doublet"]
    assert {row["adhesion"] for row in pairs} == {4., 32.}
    assert all(len(row["members"]) == 2 for row in pairs)


@pytest.mark.parametrize("owner,field,value", [("config", "adhesion", 8.), ("setup", "repulsion", 0.),
    ("spec", "adhesion", 0.), ("config", "dt", .001875), ("top", "physical_dt", .00375)])
def test_wrong_coefficients_or_clock_metadata_fail_even_with_new_hash(tmp_path, owner, field, value):
    jobs = make_study(tmp_path)
    job = next(job for job in jobs if job["kind"] == "doublet" and job["clock"] == "coarse")
    directory = tmp_path / "cases" / job["key"]
    with np.load(directory / "endpoint.npz", allow_pickle=False) as saved:
        arrays = {key: saved[key].copy() for key in saved.files}
    meta = json.loads(str(arrays["metadata"]))
    (meta if owner == "top" else meta[owner])[field] = value
    arrays["metadata"] = np.array(json.dumps(meta))
    np.savez_compressed(directory / "endpoint.npz", **arrays)
    rehash(directory)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any(field in error or field.replace("_", " ") in error for error in result["errors"])


def test_tampered_saved_endpoint_hash_is_not_accepted(tmp_path):
    jobs = make_study(tmp_path)
    directory = tmp_path / "cases" / jobs[0]["key"]
    with (directory / "endpoint.npz").open("ab") as stream:
        stream.write(b"changed")
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("hash mismatch: endpoint.npz" in error for error in result["errors"])


def test_carry_tamper_is_independently_reconstructed_after_rehash(tmp_path):
    jobs = make_study(tmp_path)
    directory = tmp_path / "cases" / jobs[0]["key"]
    with np.load(directory / "endpoint.npz", allow_pickle=False) as saved:
        arrays = {key: saved[key].copy() for key in saved.files}
    arrays["phase_carry"][:, 11:13, 11:13, 11:13] += .001
    np.savez_compressed(directory / "endpoint.npz", **arrays)
    rehash(directory)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("disagrees with effective fields" in error for error in result["errors"])


def test_branch_registration_cannot_relabel_coefficients(tmp_path):
    make_study(tmp_path, branches=2)
    path = tmp_path / "protocol.json"
    protocol = json.loads(path.read_text())
    for job in protocol["jobs"]:
        if job["branch"] == "legacy" and job["clock"] == "fine":
            job["adhesion"] = 32.
    write(path, protocol)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("specification differs from job adhesion" in error for error in result["errors"])


def test_binding_control_absence_is_pending_description_not_numerical_failure(tmp_path):
    make_study(tmp_path, singles=False)
    result = audit.review(tmp_path)
    assert result["passed"], result["errors"]
    assert all(not row["complete"] for row in result["binding_comparisons"])


def test_candidate_screen_requires_full_window_and_handles_two_connected_cores(tmp_path):
    jobs = make_study(tmp_path)
    job = next(job for job in jobs if job["kind"] == "doublet")
    history = json.loads((tmp_path / "cases" / job["key"] / "history.json").read_text())
    for row in history:
        for field in ("physical_rhs_effective", "physical_rhs_visible"):
            row[field]["max_abs"] = 1e-5
    limits = dict(late_window=.3, late_relative=.01, force_candidate=1e-4)
    candidate = audit._stationarity(history, limits)
    assert candidate["candidate_equilibrium"] and candidate["connected_cores"]
    assert not candidate["equilibrium_established"]
    assert candidate["window"] == pytest.approx([2.7, 3.])
    assert not audit._stationarity(history[-4:], limits)["assessed"]
    history[-1]["nearest_center_distance"] = [value * 1.1 for value in history[-1]["nearest_center_distance"]]
    assert not audit._stationarity(history, limits)["candidate_equilibrium"]


def test_physical_force_metadata_and_observation_clock_fail_without_gate_changes(tmp_path):
    jobs = make_study(tmp_path)
    directory = tmp_path / "cases" / jobs[0]["key"]
    history = json.loads((directory / "history.json").read_text())
    history[1]["time"] += .001
    history[-1]["physical_rhs_effective"]["max_abs"] /= 2
    write(directory / "history.json", history)
    rehash(directory)
    result = audit.review(tmp_path)
    assert not result["passed"]
    assert any("observation clock" in error for error in result["errors"])
    assert any("not mobility-scaled" in error for error in result["errors"])
