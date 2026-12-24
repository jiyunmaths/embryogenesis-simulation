"""Publishing audit recovery preserves failures and separates physical status."""
import importlib.util
import json
from pathlib import Path

import pytest


REPO = Path(__file__).resolve().parents[1]
SOURCE = REPO / "archive/study-reviews/2026-11-07-contact-recovery-audit-recovery/publish.py"
spec = importlib.util.spec_from_file_location("contact_recovery_publication_tests", SOURCE)
publication = importlib.util.module_from_spec(spec)
spec.loader.exec_module(publication)


def prepare(tmp_path, monkeypatch):
    root, output = tmp_path / "production", tmp_path / "recovery"
    root.mkdir(); output.mkdir()
    monkeypatch.setattr(publication, "HERE", output)
    (root / "coordinator.lock").touch()
    original = publication.adapter.ORIGINAL
    pins = {str(original): publication.adapter.digest(original)}
    jobs = [dict(key=f"path_{i}") for i in range(14)]
    (root / "protocol.json").write_text(json.dumps(dict(jobs=jobs, pinned_sha256=pins)))
    status = dict(state="complete", passed=False, failed=[], completed=[j["key"] for j in jobs],
                  total=14, seconds=14673.6, updated_utc="original completion")
    (root / "status.json").write_text(json.dumps(status))
    (root / "review.json").write_text(json.dumps(dict(errors=[publication.adapter.EXPECTED_ERROR], pending=[])))
    for j in jobs:
        d = root / "cases" / j["key"]
        d.mkdir(parents=True)
        (d / "result.json").write_text(json.dumps(dict(complete=True, passed=True,
            checks=dict(finite=True), saved_sha256={})))
    preserved = {str(p): publication.adapter.digest(p) for p in root.glob("*.json")}
    code = {str(SOURCE): publication.adapter.digest(SOURCE)}
    physics = dict(assessed=True, finite_stationary_bound_pair_candidate=False,
        all_perturbations_recovered=False, source_candidate_equilibria=False,
        final_candidate_equilibria=False, resolved_negative_excess_energy=True,
        all_time_high_core_integrity=True)
    report = dict(complete=True, passed=True, completed_paths=14, clock_pairs=[{}]*10,
        physics=physics, audit_recovery=dict(code_sha256=code, original_artifacts_sha256=preserved))
    (output / "review.json").write_text(json.dumps(report))
    (output / "tests.json").write_text(json.dumps(dict(passed=True, exit_code=0, code_sha256=code)))
    return root, output


def test_publication_preserves_original_failure_and_false_physical_outcomes(tmp_path, monkeypatch):
    root, output = prepare(tmp_path, monkeypatch)
    before = {str(p): p.read_bytes() for p in root.rglob("*.json")}
    publication.publish(root)
    status = json.loads((root / "status.json").read_text())
    assert status["passed"] and status["numerical_passed"]
    assert status["original_review_passed"] is False
    assert status["physical_outcomes"]["all_perturbations_recovered"] is False
    assert status["seconds"] == 14673.6 and status["updated_utc"] == "original completion"
    assert (root / "status-before-radius-recovery.json").read_bytes() == before[str(root / "status.json")]
    for name, content in before.items():
        if name != str(root / "status.json"):
            assert Path(name).read_bytes() == content
    assert (root / "review-radius-recovery.json").read_bytes() == (output / "review.json").read_bytes()
    with pytest.raises(FileExistsError): publication.publish(root)


def test_publication_rejects_unaccepted_recovery(tmp_path, monkeypatch):
    root, output = prepare(tmp_path, monkeypatch)
    report = json.loads((output / "review.json").read_text()); report["passed"] = False
    (output / "review.json").write_text(json.dumps(report))
    with pytest.raises(ValueError, match="accepted numerical audit"):
        publication.publish(root)
    assert not (root / "review-radius-recovery.json").exists()


def test_publication_rejects_changed_original_artifact(tmp_path, monkeypatch):
    root, _ = prepare(tmp_path, monkeypatch)
    # Semantically identical content still violates byte preservation.
    with (root / "review.json").open("a") as stream: stream.write("\n")
    with pytest.raises(ValueError, match="Original artifact changed"):
        publication.publish(root)
    assert not (root / "review-radius-recovery.json").exists()


def test_publication_requires_tested_code_to_match_executed_code(tmp_path, monkeypatch):
    root, output = prepare(tmp_path, monkeypatch)
    tests = json.loads((output / "tests.json").read_text()); tests["code_sha256"] = {}
    (output / "tests.json").write_text(json.dumps(tests))
    with pytest.raises(ValueError, match="Tested code"):
        publication.publish(root)
    assert not (root / "status-before-radius-recovery.json").exists()
