"""Publish an accepted, completed saved-data audit without replacing its failure."""
from datetime import datetime, timezone
import importlib.util
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("contact_radius_publish_adapter", HERE / "review.py")
adapter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(adapter)


def publish(root):
    root = Path(root).resolve()
    report_path, tests_path = HERE / "review.json", HERE / "tests.json"
    report, tests = adapter.read(report_path), adapter.read(tests_path)
    if (report.get("complete") is not True or report.get("passed") is not True
            or report.get("completed_paths") != 14 or len(report.get("clock_pairs", [])) != 10
            or report.get("physics", {}).get("assessed") is not True
            or tests.get("passed") is not True or tests.get("exit_code") != 0):
        raise ValueError("Complete accepted numerical audit, physical assessment and passing tests required")
    recovery = report["audit_recovery"]
    if tests["code_sha256"] != recovery["code_sha256"]:
        raise ValueError("Tested code and executed audit code differ")
    for name, wanted in recovery["code_sha256"].items():
        if adapter.digest(name) != wanted:
            raise ValueError("Recovery implementation changed after audit: " + name)
    names = ("review-radius-recovery.json", "status-before-radius-recovery.json",
             "audit-radius-recovery.json", "status-radius-recovery.tmp")
    if any((root / name).exists() for name in names):
        raise FileExistsError("A radius-audit publication artifact already exists")
    with adapter.coordinator_idle(root):
        protocol, _ = adapter.preflight(root)
        for name, wanted in recovery["original_artifacts_sha256"].items():
            if adapter.digest(name) != wanted:
                raise ValueError("Original artifact changed since recovery audit: " + name)
        for name, wanted in protocol["pinned_sha256"].items():
            if adapter.digest(name) != wanted:
                raise ValueError("Original pinned input changed: " + name)
        original_status = (root / "status.json").read_bytes()
        original_review_hash = adapter.digest(root / "review.json")
        with (root / names[0]).open("xb") as stream:
            stream.write(report_path.read_bytes())
        with (root / names[1]).open("xb") as stream:
            stream.write(original_status)
        physics_names = ("finite_stationary_bound_pair_candidate", "all_perturbations_recovered",
                         "source_candidate_equilibria", "final_candidate_equilibria",
                         "resolved_negative_excess_energy", "all_time_high_core_integrity")
        provenance = dict(schema="contact-radius-audit-publication-v1",
            published_utc=datetime.now(timezone.utc).isoformat(),
            recovered_review=names[0], recovered_review_sha256=adapter.digest(root / names[0]),
            original_review="review.json", original_review_sha256=original_review_hash,
            original_status=names[1], original_status_sha256=adapter.digest(root / names[1]),
            tests_sha256=adapter.digest(tests_path), publisher_sha256=adapter.digest(__file__),
            simulations_rerun=False, numerical_passed=True,
            physical_outcomes={name: report["physics"][name] for name in physics_names})
        with (root / names[2]).open("x") as stream:
            stream.write(json.dumps(provenance, indent=2, allow_nan=False) + "\n")
        status = json.loads(original_status)
        status.update(passed=True, numerical_passed=True, review=names[0],
            original_review_passed=False, audit_recovery=names[2],
            audit_recovered_utc=provenance["published_utc"],
            physical_outcomes=provenance["physical_outcomes"])
        with (root / names[3]).open("x") as stream:
            stream.write(json.dumps(status, indent=2, allow_nan=False) + "\n")
        (root / names[3]).replace(root / "status.json")
        if adapter.digest(root / "review.json") != original_review_hash:
            raise ValueError("Original failed report changed")
        if (root / names[1]).read_bytes() != original_status:
            raise ValueError("Original status preservation differs")
        print(json.dumps(provenance, indent=2))


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    publish(parser.parse_args().root)
