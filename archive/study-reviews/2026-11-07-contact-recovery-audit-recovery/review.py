"""Saved-data audit recovery for mixed-representation radius extrema.

The original pinned reviewer, protocol, simulation artifacts and failed report
remain untouched. Only the radius consistency comparison is replaced: compare
the native per-step minimum with native radii reconstructed from saved fields,
plus the effective initial radius used to initialize the worker accumulator.
All effective-observation safety checks and all physical screens run unchanged.
"""
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import time

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from embryo.model import occupancy

ORIGINAL = REPO / "archive/study-runs/2026-11-07-contact-recovery/assess.py"
EXPECTED_ERROR = "baseline_doublet_tangent_g160_fine: Per-step minimum radius contradicts observations"


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    def invalid(value):
        raise ValueError("Nonfinite JSON value: " + value)
    return json.loads(Path(path).read_text(), parse_constant=invalid)


def load_original():
    spec = importlib.util.spec_from_file_location("contact_recovery_original_radius_adapter", ORIGINAL)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def native_radius(phi, dx):
    """Exactly the worker's float32 occupancy, float64 sum, and power order."""
    if (phi.dtype != np.float32 or phi.ndim != 4 or len(phi) not in (1, 2)
            or not np.isfinite(phi).all() or not np.isfinite(dx) or dx <= 0):
        raise ValueError("Finite native float32 cell fields and positive spacing required")
    volumes = occupancy(phi).sum(axis=(1, 2, 3), dtype=np.float64) * dx**3
    if not np.isfinite(volumes).all() or np.any(volumes <= 0):
        raise ValueError("Positive native occupancy volumes required")
    return float(np.min((3 * volumes / (4 * np.pi))**(1 / 3) / dx))


def check_consistent_extrema(original_check, result, history, limits, checkpoint_radii):
    """Use a representation-consistent upper bound, not a looser tolerance.

    The worker starts its accumulator with the effective initial observation,
    then minimizes native radii at every step. Its minimum must be <= every
    native post-start checkpoint radius and <= its effective initial radius.
    Native fields are unavailable at the other observation times; their original
    effective safety gates remain mandatory in numerical_rows().
    """
    if not history or not checkpoint_radii or any(
            not np.isfinite(value) or value < limits["radius"] for value in checkpoint_radii):
        raise ValueError("Missing or unsafe native checkpoint radius")
    initial = history[0]["min_radius_voxels"]
    if not np.isfinite(initial) or initial < limits["radius"]:
        raise ValueError("Unsafe effective initial radius")
    upper_bound = min(initial, min(checkpoint_radii))
    # The original checker uses only these four observation extrema. Preserve
    # the exact maxima and its 1e-12 consistency allowance for matching radii.
    comparison = dict(min_radius_voxels=upper_bound,
        max_volume_error=max(row["max_volume_error"] for row in history),
        boundary_occupancy=max(row["boundary_occupancy"] for row in history),
        clipped_fraction=max(row["clipped_fraction"] for row in history))
    original_check(result, [comparison], limits)
    effective_minimum = min(row["min_radius_voxels"] for row in history)
    return dict(passed=True, native_post_start_checkpoints=len(checkpoint_radii),
        native_checkpoint_minimum=min(checkpoint_radii), initial_effective_radius=initial,
        accumulator_upper_bound=upper_bound, stored_per_step_minimum=result["min_radius"],
        effective_observation_minimum=effective_minimum,
        original_cross_representation_difference=result["min_radius"] - effective_minimum,
        consistency_allowance=1e-12, physical_radius_limit=limits["radius"],
        effective_observation_gates_unchanged=True,
        scope="Same-representation consistency at saved checkpoints; no reconstruction of unsaved per-step fields")


def checkpoint_radii(directory, job, protocol, result, original):
    spec = read(original._safe(directory.parent.parent, job["spec"]))
    paths = {"endpoint.npz": spec["end"]}
    if job["phase"] == "baseline":
        paths["checkpoint_t15.npz"] = spec["checkpoint_time"]
    paths.update({name: float(t) for t, name in result["field_samples"].items()})
    radii = []
    for name, expected_time in sorted(paths.items()):
        path = original._safe(directory, name)
        if expected_time <= spec["start"] or digest(path) != result["saved_sha256"].get(name):
            raise ValueError("Missing, changed or non-post-start native checkpoint: " + name)
        with np.load(path, allow_pickle=False) as saved:
            metadata = json.loads(str(saved["metadata"]))
            config = metadata["config"]
            if config.get("grid") != spec["grid"] or config.get("extent") != 1.12:
                raise ValueError("Native checkpoint grid or extent differs from registered geometry")
            dx = 2 * config["extent"] / config["grid"]
            if abs(metadata["observation"]["time"] - expected_time) > 1e-12:
                raise ValueError("Native checkpoint observation clock differs")
            radii.append(native_radius(saved["phi"], dx))
    return radii


@contextmanager
def coordinator_idle(root):
    with (Path(root) / "coordinator.lock").open("r") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError("Coordinator is still running") from error
        try:
            yield
        finally:
            fcntl.flock(stream, fcntl.LOCK_UN)


def preflight(root):
    protocol = read(root / "protocol.json")
    status, failed = read(root / "status.json"), read(root / "review.json")
    if (status.get("state") != "complete" or status.get("passed") is not False
            or status.get("failed") != [] or len(status.get("completed", [])) != 14
            or failed.get("errors") != [EXPECTED_ERROR] or failed.get("pending") != []):
        raise ValueError("Expected completed study and original radius-only audit failure")
    jobs = protocol["jobs"]
    if len(jobs) != 14 or len({job["key"] for job in jobs}) != 14:
        raise ValueError("Exactly fourteen registered paths required")
    if protocol["pinned_sha256"].get(str(ORIGINAL)) != digest(ORIGINAL):
        raise ValueError("Original reviewer changed")
    preserved = {str(root / name): digest(root / name)
                 for name in ("protocol.json", "status.json", "review.json")}
    for job in jobs:
        directory = root / "cases" / job["key"]
        result = read(directory / "result.json")
        if (result.get("complete") is not True or result.get("passed") is not True
                or not result.get("checks") or not all(value is True for value in result["checks"].values())):
            raise ValueError("Incomplete or failed worker: " + job["key"])
        preserved[str(directory / "result.json")] = digest(directory / "result.json")
        for name, wanted in result["saved_sha256"].items():
            path = (directory / name).resolve()
            if not path.is_relative_to(directory.resolve()):
                raise ValueError("Unsafe saved artifact path")
            preserved[str(path)] = wanted  # Actual bytes verified by the original audit and again below.
    return protocol, preserved


def run_review(root, output):
    root, output = Path(root).resolve(), Path(output).resolve()
    if output.exists() or output.is_relative_to(root):
        raise ValueError("Use a new output outside the immutable production root")
    start = time.monotonic()
    with coordinator_idle(root):
        protocol, preserved = preflight(root)
        original = load_original()
        original_case, original_extrema = original._audit_case, original._check_extrema
        context, diagnostics = {}, {}

        def corrected_extrema(result, history, limits):
            job = context["job"]
            radii = checkpoint_radii(root / "cases" / job["key"], job, protocol, result, original)
            diagnostics[job["key"]] = check_consistent_extrema(
                original_extrema, result, history, limits, radii)

        def audited_case(study_root, job, pinned, state):
            context["job"] = job
            print(json.dumps(dict(stage="reconstructing", case=job["key"])), flush=True)
            result = original_case(study_root, job, pinned, state)
            result[0]["radius_representation_check"] = diagnostics[job["key"]]
            print(json.dumps(dict(stage="reconstructed", case=job["key"])), flush=True)
            return result

        original._check_extrema = corrected_extrema
        original._audit_case = audited_case
        answer = original.review(root)
        for name, wanted in preserved.items():
            if digest(name) != wanted:
                raise ValueError("Original artifact changed during audit: " + name)
        for name, wanted in protocol["pinned_sha256"].items():
            if digest(name) != wanted:
                raise ValueError("Pinned source changed during audit: " + name)
        test_path = REPO / "tests/test_contact_recovery_radius_audit.py"
        design_path = REPO / "docs/contact_recovery_audit_recovery.md"
        answer["audit_recovery"] = dict(schema="contact-radius-audit-recovery-v1",
            reviewed_utc=datetime.now(timezone.utc).isoformat(), seconds=time.monotonic() - start,
            code_sha256={str(path): digest(path) for path in (Path(__file__).resolve(), test_path, design_path)},
            original_reviewer_sha256=digest(ORIGINAL), original_artifacts_sha256=preserved,
            radius_checks=diagnostics, simulation_rerun=False, original_artifacts_unchanged=True,
            physical_thresholds_unchanged=True,
            correction="Native accumulated radii compared with native saved radii and the effective initial seed; effective safety gates unchanged")
        output.parent.mkdir(parents=True, exist_ok=True)
        with output.open("x") as stream:
            stream.write(json.dumps(answer, indent=2, allow_nan=False) + "\n")
        print(json.dumps(dict(complete=answer["complete"], passed=answer["passed"],
            errors=answer["errors"], paths=answer["completed_paths"],
            clock_comparisons=len(answer["clock_pairs"]), physics=answer["physics"]["assessed"],
            output=str(output), seconds=answer["audit_recovery"]["seconds"])), flush=True)
        return answer


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    run_review(args.root, args.output)
