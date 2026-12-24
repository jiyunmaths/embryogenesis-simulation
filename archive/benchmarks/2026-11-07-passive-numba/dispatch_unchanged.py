"""Audited handoff of the registered contact panel without changing pinned code.

This is not a restart/resume or a numerical-backend adapter. The original
service must already be inactive, with no original coordinator or worker left.
Any existing partial/failed case is refused. Completed cases are verified and
never rewritten. The original protocol, specifications, source and acceptance
gates are immutable. The default changes only independent CPU concurrency.
An explicit alternative worker requires a separate pinned qualification whose
declared key/thread scope covers the requested execution; the amendment then
reports a backend change, never an unchanged numerical implementation.
"""
from __future__ import annotations

import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import time
import traceback


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
ORIGINAL = REPO / "archive/study-runs/2026-11-07-contact-calibration/run.py"
ORIGINAL_AUDIT = ORIGINAL.with_name("assess.py")
SAVED = ("setup.json", "history.json", "initial.npz", "endpoint.npz")
THREAD_ENV = dict(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                  MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1", CUDA_VISIBLE_DEVICES="")


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(path):
    def invalid(value):
        raise ValueError("Nonfinite JSON constant: " + value)
    return json.loads(Path(path).read_text(), parse_constant=invalid)


def exclusive_json(path, value):
    with Path(path).open("x") as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False) + "\n")


def atomic_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".dispatch-tmp")
    with temporary.open("x") as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def unchanged_worker_argv(root, key):
    return [sys.executable, str(ORIGINAL), "worker", "--root", str(root), "--key", key]


def worker_configuration(root, protocol, pending, worker_script, threads, qualification):
    if type(threads) is not int or threads not in (1, 2, 4):
        raise ValueError("Use one, two or four explicitly qualified kernel threads")
    if worker_script is None:
        if threads != 1 or qualification is not None:
            raise ValueError("The unchanged original worker requires threads=1 and no backend qualification")
        return dict(custom=False, script=str(ORIGINAL), threads=1, environment=THREAD_ENV.copy())
    script, report_path = Path(worker_script), Path(qualification) if qualification else None
    if not script.is_absolute() or report_path is None or not report_path.is_absolute():
        raise ValueError("An absolute worker script and absolute qualification path are required")
    script, report_path = script.resolve(), report_path.resolve()
    report = read(report_path)
    if (report.get("schema") != "passive-numba-qualification-v1" or report.get("passed") is not True or
            report.get("protocol_sha256") != sha(root / "protocol.json")):
        raise ValueError("A passing qualification for this exact scientific protocol is required")
    scope = report.get("scope", {})
    allowed = scope.get("keys", [])
    if (not isinstance(allowed, list) or len(allowed) != len(set(allowed)) or
            not set(allowed).issubset({job["key"] for job in protocol["jobs"]}) or
            not {job["key"] for job in pending}.issubset(allowed) or
            threads not in scope.get("threads", [])):
        raise ValueError("Worker qualification does not cover all requested keys/threads")
    pins = report.get("pinned_sha256", {})
    if (not isinstance(pins, dict) or str(script) not in pins or
            str(script.parent / "passive_numba.py") not in pins or
            any(not Path(path).is_absolute() or sha(path) != digest for path, digest in pins.items())):
        raise ValueError("Qualified worker/kernel/input pins are missing or changed")
    return dict(custom=True, backend="passive-numba", script=str(script), threads=threads,
                qualification=str(report_path), qualification_sha256=sha(report_path),
                scope=scope, pinned_sha256=pins,
                environment=dict(THREAD_ENV, NUMBA_NUM_THREADS=str(threads)))


def verify_worker_configuration(configuration):
    if configuration["custom"]:
        if (sha(configuration["qualification"]) != configuration["qualification_sha256"] or
                any(sha(path) != digest for path, digest in configuration["pinned_sha256"].items())):
            raise ValueError("Backend qualification or pinned worker inputs changed")


def worker_argv(root, key, configuration):
    if not configuration["custom"]:
        return unchanged_worker_argv(root, key)
    return [sys.executable, configuration["script"], "--root", str(root), "--key", key,
            "--threads", str(configuration["threads"]), "--qualification", configuration["qualification"]]


def old_service_inactive(unit):
    if not re.fullmatch(r"[A-Za-z0-9_.@:-]+\.service", unit):
        raise ValueError("An explicit original .service unit is required")
    result = subprocess.run(["systemctl", "--user", "show", unit,
        "--property=LoadState,ActiveState,SubState,MainPID"],
        check=True, capture_output=True, text=True)
    properties = dict(line.split("=", 1) for line in result.stdout.splitlines() if "=" in line)
    if (properties.get("LoadState") != "loaded" or
            properties.get("ActiveState") not in ("inactive", "failed") or
            properties.get("MainPID") != "0"):
        raise RuntimeError("Original service is not fully stopped: " + str(properties))
    return dict(unit=unit, properties=properties, checked_utc=now())


def original_processes(root):
    """Reject an original coordinator, worker, engineering probe or audit.

    Match the exact source path and root argument, not broad process names.
    /proc visibility is required; an unreadable process owned by this UID makes
    the check fail rather than silently declaring the machine idle.
    """
    found = []
    for directory in Path("/proc").iterdir():
        if not directory.name.isdigit() or int(directory.name) == os.getpid():
            continue
        try:
            if directory.stat().st_uid != os.getuid():
                continue
            raw = (directory / "cmdline").read_bytes()
        except FileNotFoundError:
            continue
        except PermissionError as error:
            raise RuntimeError("Cannot establish process quiescence: " + str(directory)) from error
        argv = [part.decode(errors="replace") for part in raw.split(b"\0") if part]
        if str(ORIGINAL) in argv and str(root) in argv:
            found.append(dict(pid=int(directory.name), argv=argv))
    return found


def _all_true(value):
    return isinstance(value, dict) and bool(value) and all(item is True for item in value.values())


def completed_case(root, job, spec):
    """Return immutable evidence only for a complete, passing original worker.

    This lightweight admission check does not replace the unchanged final
    independent saved-field audit. In particular, equilibrium is never a gate.
    """
    import numpy as np
    folder = root / "cases" / job["key"]
    if not folder.exists():
        return None
    if folder.is_symlink() or not folder.is_dir():
        raise ValueError("Case must be a real directory: " + str(folder))
    if (folder / "backend_failure.json").exists():
        raise ValueError("A backend failure must never be skipped: " + job["key"])
    for name in (*SAVED, "result.json", "progress.json"):
        if not (folder / name).is_file() or (folder / name).is_symlink():
            raise ValueError("Partial case is not resumable: " + str(folder / name))
    if (folder / "failure.json").exists():
        raise ValueError("A failed case must be preserved and handled separately: " + job["key"])
    result, progress, setup = [read(folder / name) for name in
                               ("result.json", "progress.json", "setup.json")]
    backend_path = folder / "backend.json"
    if backend_path.exists():
        if backend_path.is_symlink() or not backend_path.is_file():
            raise ValueError("Invalid backend provenance file: " + job["key"])
        backend = read(backend_path)
        if (backend.get("schema") != "passive-numba-case-backend-v1" or
                backend.get("key") != job["key"] or backend.get("state") != "complete" or
                backend.get("passed") is not True or backend.get("unchanged_worker_gates") is not True or
                backend.get("result_sha256") != sha(folder / "result.json")):
            raise ValueError("Backend did not pass complete post-checks: " + job["key"])
    if (result.get("schema") != "thin-contact-calibration-case-v1" or
            result.get("complete") is not True or result.get("passed") is not True or
            not _all_true(result.get("checks")) or not _all_true(result.get("initial_checks")) or
            not _all_true(setup.get("initial_checks")) or setup.get("spec") != spec or
            progress.get("state") != "complete" or progress.get("passed") is not True):
        raise ValueError("Completed original-worker checks failed: " + job["key"])
    expected = result.get("saved_sha256", {})
    if set(expected) != set(SAVED) or any(sha(folder / name) != expected[name] for name in SAVED):
        raise ValueError("Completed case hashes differ: " + job["key"])
    history = read(folder / "history.json")
    count = round(spec["end"] / spec["interval"]) + 1
    if (len(history) != count or result.get("observations") != count or
            result.get("endpoint") != history[-1] or
            not math.isclose(float(progress.get("time", -1)), spec["end"], rel_tol=0, abs_tol=1e-10) or
            any(not math.isclose(float(row.get("time", -1)), i * spec["interval"],
                                 rel_tol=0, abs_tol=1e-10) for i, row in enumerate(history))):
        raise ValueError("Incomplete or inconsistent saved observation window: " + job["key"])
    for name, expected_time in (("initial.npz", 0.), ("endpoint.npz", spec["end"])):
        with np.load(folder / name, allow_pickle=False) as saved:
            metadata = json.loads(saved["metadata"].item())
        if (metadata.get("spec") != spec or
                not math.isclose(float(metadata.get("time", -1)), expected_time, rel_tol=0, abs_tol=1e-10) or
                metadata.get("physical_dt") != spec["dt"] or metadata.get("mobility") != spec["mobility"]):
            raise ValueError("Saved physical metadata differs: " + str(folder / name))
    return dict(key=job["key"], saved_sha256=expected,
                result_sha256=sha(folder / "result.json"),
                progress_sha256=sha(folder / "progress.json"),
                backend_sha256=sha(backend_path) if backend_path.exists() else None)


def preflight(root, original, workers, validation):
    if type(workers) is not int or not 1 <= workers <= 4:
        raise ValueError("Use one to four independent workers")
    protocol = read(root / "protocol.json")
    if protocol.get("schema") != "thin-contact-calibration-v1":
        raise ValueError("This handoff applies only to the registered thin contact panel")
    if Path(protocol["config"]["root"]).resolve() != root:
        raise ValueError("Root differs from the registered scientific study")
    for path in (ORIGINAL, ORIGINAL_AUDIT):
        if protocol["pinned_sha256"].get(str(path)) != sha(path):
            raise ValueError("Original worker/audit is absent from pins or changed: " + str(path))
    original.verify(protocol)
    previous = original.previous_code(protocol["config"])
    qualification = read(validation)
    required = (Path(__file__).resolve(), HERE / "test_dispatch.py")
    if qualification.get("passed") is not True or any(
            qualification.get("files", {}).get(str(path)) != sha(path) for path in required):
        raise ValueError("Current dispatcher/test hashes need a passing validation record")
    jobs = protocol["jobs"]
    if (not jobs or original.jobs(protocol["config"]) != jobs or
            protocol.get("expected_paths") != len(jobs) or
            len({job["key"] for job in jobs}) != len(jobs)):
        raise ValueError("Registered job list differs from the unchanged original generator")
    if read(root / "engineering/result.json").get("passed") is not True:
        raise ValueError("Original engineering probes have not passed")
    complete, pending = [], []
    for job in jobs:
        if not re.fullmatch(r"[A-Za-z0-9_-]+", job["key"]):
            raise ValueError("Unsafe case key")
        spec_path = root / job["spec"]
        if not spec_path.resolve().is_relative_to(root / "specs"):
            raise ValueError("Specification is outside the original specs directory")
        spec = read(spec_path)
        if spec != original.specification(protocol["config"], job):
            raise ValueError("Specification differs from the original generator")
        evidence = completed_case(root, job, spec)
        (complete if evidence is not None else pending).append(evidence if evidence is not None else job)
    return protocol, previous, complete, pending


def execute_remaining(jobs, workers, execute, checkpoint):
    """Bound concurrency and stop admitting jobs after any worker failure."""
    queue = iter(jobs)
    completed, failures, active = [], [], {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        def launch():
            for _ in range(workers - len(active)):
                job = next(queue, None)
                if job is None:
                    break
                active[pool.submit(execute, job)] = job
        launch()
        while active:
            done, _ = wait(active, return_when=FIRST_COMPLETED)
            for future in done:
                job = active.pop(future)
                try:
                    code = future.result()
                except Exception:
                    code = -1
                (completed if code == 0 else failures).append(dict(key=job["key"], returncode=code))
            checkpoint(completed, failures, [job["key"] for job in active.values()])
            if not failures:
                launch()
    return completed, failures


def dispatch(root, old_unit, workers, validation, *, publish_final=False,
             worker_script=None, threads=1, qualification=None,
             original=None, reviewer=None, service_probe=None, process_probe=None,
             executor=None):
    root, validation = Path(root).resolve(), Path(validation).resolve()
    # A second dispatcher never resumes or overwrites a previous attempt.
    for name in ("execution-amendment.json", "execution-status.json", "review-execution.json",
                 "execution-failure.json", "execution-provenance", "execution-logs"):
        if (root / name).exists():
            raise FileExistsError("Existing execution handoff must be preserved: " + str(root / name))
    lock_path = root / "coordinator.lock"
    if not lock_path.is_file() or lock_path.is_symlink():
        raise ValueError("The original coordinator lock must already exist")
    with lock_path.open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if original is None:
            sys.path.insert(0, str(ORIGINAL.parent))
            original = load_module("unchanged_contact_original_run", ORIGINAL)
        protocol, previous, completed, pending = preflight(root, original, workers, validation)
        backend = worker_configuration(root, protocol, pending, worker_script, threads, qualification)
        state = (service_probe or old_service_inactive)(old_unit)
        alive = (process_probe or original_processes)(root)
        if alive:
            raise RuntimeError("Original processes remain active: " + str(alive))
        if not pending:
            raise ValueError("No paths remain; use the original independent audit instead")
        archive = root / "execution-provenance"
        archive.mkdir()
        preserved = {}
        for name in ("status.json", "failure.json", "review.json"):
            source = root / name
            if source.exists():
                data = source.read_bytes()
                with (archive / name).open("xb") as stream:
                    stream.write(data)
                preserved[name] = dict(sha256=sha(source), copy=str(archive / name))
        logs = root / "execution-logs"
        logs.mkdir()
        manifest = dict(schema="unchanged-contact-worker-execution-amendment-v1", created_utc=now(),
            scientific_protocol=str(root / "protocol.json"), protocol_sha256=sha(root / "protocol.json"),
            original_worker=str(ORIGINAL), original_worker_sha256=sha(ORIGINAL),
            original_audit=str(ORIGINAL_AUDIT), original_audit_sha256=sha(ORIGINAL_AUDIT),
            dispatcher=str(Path(__file__).resolve()), dispatcher_sha256=sha(__file__),
            dispatcher_validation=str(validation), validation_sha256=sha(validation),
            original_service=state, original_processes=[], previous_job=previous,
            preserved_original_files=preserved, completed_before_handoff=completed,
            pending_keys=[job["key"] for job in pending], max_workers=workers,
            worker_argv={job["key"]: worker_argv(root, job["key"], backend) for job in pending},
            environment=backend["environment"], backend=backend,
            requested_compute_threads=workers*threads, cgroup=Path("/proc/self/cgroup").read_text(),
            scientific_parameters_changed=False, numerical_backend_changed=backend["custom"],
            partial_case_resume_allowed=False, publish_final_status=publish_final,
            resources="CPU/memory allocation is external; concurrency changes only across independent paths")
        exclusive_json(root / "execution-amendment.json", manifest)
        started = time.monotonic()
        def progress(done, failed, active):
            atomic_json(root / "execution-status.json", dict(state="running", updated_utc=now(),
                completed_before_handoff=[row["key"] for row in completed], newly_completed=done,
                failed=failed, active=active, expected_paths=len(protocol["jobs"]),
                seconds=time.monotonic()-started, amendment_sha256=sha(root / "execution-amendment.json")))
        def execute(job):
            # The default is the exact original CLI. A custom backend is an
            # explicit, separately qualified worker, never a silent injection.
            verify_worker_configuration(backend)
            if (root / "cases" / job["key"]).exists():
                raise FileExistsError("Case appeared after preflight: " + job["key"])
            with (logs / (job["key"] + ".log")).open("xb") as stream:
                return subprocess.run(worker_argv(root, job["key"], backend),
                    env=dict(os.environ, **backend["environment"]), stdout=stream,
                    stderr=subprocess.STDOUT, check=False).returncode
        try:
            progress([], [], [])
            done, failed = execute_remaining(pending, workers, executor or execute, progress)
            original.verify(protocol)
            original.previous_code(protocol["config"])
            verify_worker_configuration(backend)
            if sha(root / "protocol.json") != manifest["protocol_sha256"]:
                raise ValueError("Scientific protocol changed during execution")
            for evidence in completed:
                folder = root / "cases" / evidence["key"]
                if (sha(folder / "result.json") != evidence["result_sha256"] or
                        sha(folder / "progress.json") != evidence["progress_sha256"] or
                        (evidence["backend_sha256"] is not None and
                         sha(folder / "backend.json") != evidence["backend_sha256"]) or
                        any(sha(folder / name) != digest for name, digest in evidence["saved_sha256"].items())):
                    raise ValueError("Previously completed case changed: " + evidence["key"])
            if reviewer is None:
                reviewer = load_module("unchanged_contact_original_audit", ORIGINAL_AUDIT).review
            assessment = reviewer(root)
            exclusive_json(root / "review-execution.json", assessment)
            accepted = assessment.get("passed") is True and not failed
            final = dict(state="complete" if not failed else "failed", passed=accepted,
                updated_utc=now(), completed_before_handoff=[row["key"] for row in completed],
                newly_completed=done, failed=failed, expected_paths=len(protocol["jobs"]),
                seconds=time.monotonic()-started, amendment=str(root / "execution-amendment.json"),
                independent_review=str(root / "review-execution.json"),
                independent_review_sha256=sha(root / "review-execution.json"),
                scientific_protocol_unchanged=True, numerical_backend_changed=backend["custom"],
                backend=backend.get("backend", "unchanged-original-worker"))
            atomic_json(root / "execution-status.json", final)
            if publish_final:
                # Publishing status is allowed only after every original result
                # exists and the unchanged independent audit has actually run.
                if failed or any(not (root / "cases" / job["key"] / "result.json").is_file()
                                 for job in protocol["jobs"]):
                    raise ValueError("Cannot publish final status with failed or unfinished paths")
                for name, evidence in preserved.items():
                    if sha(root / name) != evidence["sha256"]:
                        raise ValueError("Original status/failure/review changed after handoff")
                atomic_json(root / "status.json", final)
            return final
        except BaseException:
            failure = dict(error=traceback.format_exc(), updated_utc=now(),
                original_failure_preserved=True, original_protocol_unchanged=sha(root / "protocol.json") == manifest["protocol_sha256"])
            exclusive_json(root / "execution-failure.json", failure)
            atomic_json(root / "execution-status.json", dict(state="failed", passed=False,
                **failure, seconds=time.monotonic()-started))
            raise


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--old-unit", required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--validation", required=True, type=Path)
    parser.add_argument("--publish-final-status", action="store_true")
    parser.add_argument("--worker-script", type=Path)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--qualification", type=Path)
    args = parser.parse_args()
    outcome = dispatch(args.root, args.old_unit, args.workers, args.validation,
                       publish_final=args.publish_final_status, worker_script=args.worker_script,
                       threads=args.threads, qualification=args.qualification)
    print(json.dumps(outcome, indent=2, allow_nan=False))
    raise SystemExit(0 if outcome["passed"] else 1)
