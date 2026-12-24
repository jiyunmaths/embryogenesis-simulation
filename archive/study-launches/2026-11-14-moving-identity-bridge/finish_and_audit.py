"""Run the held independent reader once this registered producer finishes.

No new trajectories, parameters, source edits, fitting or automatic retries.
An incomplete/failed producer remains failed. Only local analysis files are
written; this helper never edits the project documents or communicates outside
the machine.
"""
from pathlib import Path
import hashlib
import json
import os
import subprocess
import sys
import time

REPO = Path(__file__).resolve().parents[3]
ROOT = Path("/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/moving-contact-identity-v1")


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write(path, value):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def verify_inputs():
    sources = json.loads((ROOT / "sources.json").read_text())
    for name, pin in sources.items():
        assert digest(REPO/name) == pin, ("live source changed", name)
        assert digest(ROOT/"source"/name) == pin, ("snapshot changed", name)
    cfg = json.loads((ROOT/"registration.json").read_text())
    for name, pin in {**cfg["parent"]["hashes"], **cfg["parent"]["source_hashes"]}.items():
        assert digest(Path(cfg["parent"]["root"])/name) == pin, name
    mechanics = cfg["qualified_coupling"]
    assert digest(Path(mechanics["root"])/"analysis/joint_assessment.json") == mechanics["joint_assessment_sha256"]
    for name, pin in mechanics["literal_reader_hashes"].items():
        assert digest(Path(mechanics["root"])/name) == pin, name
    runtime = cfg["runtime_dependency"]
    assert digest(Path(runtime["directory"])/runtime["module"]) == runtime["sha256"]
    return {"sources": len(sources), "source_index_sha256": digest(ROOT/"sources.json")}


def main():
    analysis = ROOT / "analysis"
    analysis.mkdir(exist_ok=True)
    status = analysis / "automatic_review.json"
    started = time.time()
    # Four waves of the held two-hour/path bound, plus one hour of auditing.
    deadline = started + 9*3600
    write(status, dict(version="moving-identity-finish-v1", phase="waiting_for_producer",
        helper_sha256=digest(__file__), started_unix=started, deadline_unix=deadline,
        new_integrations=0, new_root_searches=0))
    while not (ROOT/"result.json").exists():
        if time.time() >= deadline:
            raise TimeoutError("Fixed nine-hour watcher bound exhausted; no producer result")
        time.sleep(30)
    result = json.loads((ROOT/"result.json").read_text())
    if not result.get("complete"):
        write(status, dict(version="moving-identity-finish-v1", phase="producer_failed",
            passed=False, producer_result=result, result_sha256=digest(ROOT/"result.json"),
            new_integrations=0, new_root_searches=0))
        return 1
    assert result["cases"] == 32
    evidence = verify_inputs()
    write(status, dict(version="moving-identity-finish-v1", phase="independent_audit_running",
        producer_numerical_pass=result["numerical_pass"], evidence=evidence,
        new_integrations=0, new_root_searches=0))
    environment = dict(os.environ)
    environment.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
    with (analysis/"independent_audit.log").open("x") as log:
        reader = subprocess.run([sys.executable, "-m", "benchmarks.stage_response.moving_identity_bridge_audit",
            "--root", str(ROOT)], cwd=REPO, env=environment, stdout=log, stderr=subprocess.STDOUT,
            timeout=max(1., deadline-time.time()), check=False)
    evidence_after = verify_inputs()
    assert evidence == evidence_after
    report_path = ROOT / "independent_audit.json"
    report = json.loads(report_path.read_text()) if report_path.exists() else {}
    if report:
        assert report["result_sha256"] == digest(ROOT/"result.json")
        assert report["case_index_sha256"] == digest(ROOT/"case_index.json")
    passed = bool(result["numerical_pass"] and report.get("passed") and reader.returncode == 0)
    write(status, dict(version="moving-identity-finish-v1", phase="complete", passed=passed,
        producer_complete=True, producer_numerical_pass=result["numerical_pass"],
        reader_exit_code=reader.returncode, independent_pass=report.get("passed", False),
        independent_checks=report.get("check_count"), independent_failures=report.get("failures", []),
        observations=report.get("observations_reconstructed", []),
        paired_assessment=report.get("paired_assessment_reconstructed", result["paired_assessment"]),
        source_evidence=evidence, result_sha256=digest(ROOT/"result.json"),
        independent_audit_sha256=digest(report_path) if report else None,
        seconds=time.time()-started, helper_sha256=digest(__file__),
        new_integrations=0, new_root_searches=0,
        scope="One engineered confined four-cell construction; no physical division or new zygote."))
    return 0 if passed else 1


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        target = ROOT/"analysis/automatic_review_failure.json"
        if target.parent.exists():
            write(target, dict(passed=False, phase="review_error", error=repr(error),
                helper_sha256=digest(__file__), new_integrations=0))
        raise
