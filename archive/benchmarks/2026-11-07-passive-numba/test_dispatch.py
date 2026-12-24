"""Temporary-directory safety tests for the resource-only worker dispatcher."""
import importlib.util
import json
import os
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np


HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("contact_dispatch_tested", HERE / "dispatch_unchanged.py")
d = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d)


class DispatchTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="contact-dispatch-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name).resolve()
        for name in ("specs", "cases", "engineering"):
            (self.root / name).mkdir()
        (self.root / "coordinator.lock").touch()
        self.specification = dict(kind="single", preparation="isolated", branch="isolated",
            radius=.2, extent=1.12, grid=120, dt=.001875, end=.075, interval=.075,
            mobility=2., interface_width=.0425, surface_tension=2., adhesion=4., repulsion=3.)
        self.jobs = [dict(key="job_" + name, spec="specs/job_" + name + ".json") for name in ("a", "b")]
        for job in self.jobs:
            d.exclusive_json(self.root / job["spec"], self.specification)
        self.protocol = dict(schema="thin-contact-calibration-v1", config=dict(root=str(self.root)),
            jobs=self.jobs, expected_paths=2,
            pinned_sha256={str(path): d.sha(path) for path in (d.ORIGINAL, d.ORIGINAL_AUDIT)})
        d.exclusive_json(self.root / "protocol.json", self.protocol)
        d.exclusive_json(self.root / "engineering/result.json", dict(passed=True))
        self.status = b'{"state":"running","completed":["job_a"]}\n'
        (self.root / "status.json").write_bytes(self.status)
        self.validation = self.root / "dispatch-tests.json"
        d.exclusive_json(self.validation, dict(passed=True, files={
            str(path): d.sha(path) for path in (HERE / "dispatch_unchanged.py", HERE / "test_dispatch.py")}))
        self.original = SimpleNamespace(
            verify=lambda p: [self.assertEqual(d.sha(path), digest) for path, digest in p["pinned_sha256"].items()],
            previous_code=lambda c: dict(unchanged_repository_pins=314),
            jobs=lambda c: self.jobs,
            specification=lambda c, j: self.specification.copy())
        self.service = lambda unit: dict(unit=unit, properties=dict(ActiveState="inactive", MainPID="0"))
        self.kwargs = dict(original=self.original, service_probe=self.service,
                           process_probe=lambda root: [], reviewer=lambda root: dict(complete=True, passed=True))

    def case(self, job, *, passed=True):
        folder = self.root / "cases" / job["key"]
        folder.mkdir()
        history = [dict(time=0., value=.5), dict(time=.075, value=.6)]
        checks = dict(finite=True, volume=passed)
        d.exclusive_json(folder / "setup.json", dict(spec=self.specification, initial_checks=dict(initial=True)))
        d.exclusive_json(folder / "history.json", history)
        for filename, time in (("initial.npz", 0.), ("endpoint.npz", .075)):
            np.savez_compressed(folder / filename, phi=np.zeros((1, 2, 2, 2)),
                metadata=np.array(json.dumps(dict(spec=self.specification, time=time,
                    physical_dt=self.specification["dt"], mobility=2.))))
        result = dict(schema="thin-contact-calibration-case-v1", complete=True, passed=passed,
            checks=checks, initial_checks=dict(initial=True), observations=2, endpoint=history[-1],
            stationarity=dict(candidate_equilibrium=False),
            saved_sha256={name: d.sha(folder / name) for name in d.SAVED})
        d.exclusive_json(folder / "result.json", result)
        d.exclusive_json(folder / "progress.json", dict(state="complete", passed=passed, time=.075))
        return folder

    def run_dispatch(self, **kwargs):
        options = dict(self.kwargs)
        options.update(kwargs)
        return d.dispatch(self.root, "original.service", 4, self.validation, **options)

    def test_complete_case_accepts_no_equilibrium(self):
        self.case(self.jobs[0])
        evidence = d.completed_case(self.root, self.jobs[0], self.specification)
        self.assertEqual(evidence["key"], "job_a")

    def test_corruption_refuses_skip(self):
        folder = self.case(self.jobs[0])
        (folder / "history.json").write_text("[]")
        with self.assertRaisesRegex(ValueError, "hashes differ"):
            d.completed_case(self.root, self.jobs[0], self.specification)

    def test_partial_case_refuses_resume_without_rewrites(self):
        folder = self.root / "cases/job_a"
        folder.mkdir()
        original = b'{"state":"interrupted"}'
        (folder / "progress.json").write_bytes(original)
        with self.assertRaisesRegex(ValueError, "Partial case"):
            self.run_dispatch()
        self.assertEqual((folder / "progress.json").read_bytes(), original)
        self.assertFalse((self.root / "execution-amendment.json").exists())

    def test_failed_result_never_becomes_success(self):
        self.case(self.jobs[0], passed=False)
        with self.assertRaisesRegex(ValueError, "checks failed"):
            self.run_dispatch()

    def test_backend_failure_rejects_an_otherwise_passing_case(self):
        folder = self.case(self.jobs[0])
        (folder / "backend_failure.json").write_text('{"error":"post-check failed"}')
        with self.assertRaisesRegex(ValueError, "backend failure"):
            d.completed_case(self.root, self.jobs[0], self.specification)

    def test_incomplete_or_nonpassed_backend_cannot_be_skipped(self):
        folder = self.case(self.jobs[0])
        record = dict(schema="passive-numba-case-backend-v1", key="job_a", state="complete",
            passed=True, unchanged_worker_gates=True, result_sha256=d.sha(folder / "result.json"))
        for change in (dict(state="running"), dict(passed=False), dict(unchanged_worker_gates=False),
                       dict(result_sha256="0"*64)):
            (folder / "backend.json").write_text(json.dumps(dict(record, **change)))
            with self.assertRaisesRegex(ValueError, "Backend did not pass"):
                d.completed_case(self.root, self.jobs[0], self.specification)

    def test_complete_backend_provenance_is_retained(self):
        folder = self.case(self.jobs[0])
        d.exclusive_json(folder / "backend.json", dict(schema="passive-numba-case-backend-v1",
            key="job_a", state="complete", passed=True, unchanged_worker_gates=True,
            result_sha256=d.sha(folder / "result.json")))
        evidence = d.completed_case(self.root, self.jobs[0], self.specification)
        self.assertEqual(evidence["backend_sha256"], d.sha(folder / "backend.json"))

    def test_case_metadata_is_checked_even_with_fresh_hash(self):
        folder = self.case(self.jobs[0])
        np.savez_compressed(folder / "endpoint.npz", metadata=np.array(json.dumps(dict(
            spec=self.specification, time=.075, physical_dt=.0001, mobility=2.))))
        result = d.read(folder / "result.json")
        result["saved_sha256"]["endpoint.npz"] = d.sha(folder / "endpoint.npz")
        (folder / "result.json").write_text(json.dumps(result))
        with self.assertRaisesRegex(ValueError, "physical metadata"):
            d.completed_case(self.root, self.jobs[0], self.specification)

    def test_quiescence_is_required_before_any_manifest(self):
        with self.assertRaisesRegex(RuntimeError, "remain active"):
            self.run_dispatch(process_probe=lambda root: [dict(pid=123, argv=["worker"])])
        self.assertFalse((self.root / "execution-amendment.json").exists())
        self.assertEqual((self.root / "status.json").read_bytes(), self.status)

    def test_active_service_is_rejected(self):
        result = SimpleNamespace(stdout="LoadState=loaded\nActiveState=active\nSubState=running\nMainPID=123\n")
        with patch.object(d.subprocess, "run", return_value=result):
            with self.assertRaisesRegex(RuntimeError, "not fully stopped"):
                d.old_service_inactive("original.service")

    def test_unknown_unit_is_not_proof_of_quiescence(self):
        result = SimpleNamespace(stdout="LoadState=not-found\nActiveState=inactive\nMainPID=0\n")
        with patch.object(d.subprocess, "run", return_value=result):
            with self.assertRaises(RuntimeError):
                d.old_service_inactive("wrong.service")

    def test_bad_validation_and_oversubscription_rejected(self):
        (self.validation).write_text(json.dumps(dict(passed=True, files={})))
        with self.assertRaisesRegex(ValueError, "passing validation"):
            self.run_dispatch()
        with self.assertRaisesRegex(ValueError, "one to four"):
            d.preflight(self.root, self.original, 5, self.validation)

    def test_only_missing_case_runs_and_prior_files_stay_exact(self):
        first = self.case(self.jobs[0])
        before = {path.name: path.read_bytes() for path in first.iterdir()}
        protocol_bytes = (self.root / "protocol.json").read_bytes()
        executed = []
        def execute(job):
            executed.append(job["key"])
            self.case(job)
            return 0
        result = self.run_dispatch(executor=execute)
        self.assertTrue(result["passed"])
        self.assertEqual(executed, ["job_b"])
        self.assertEqual(before, {path.name: path.read_bytes() for path in first.iterdir()})
        self.assertEqual((self.root / "protocol.json").read_bytes(), protocol_bytes)
        self.assertEqual((self.root / "status.json").read_bytes(), self.status)
        self.assertEqual((self.root / "execution-provenance/status.json").read_bytes(), self.status)
        self.assertEqual(d.read(self.root / "execution-amendment.json")["max_workers"], 4)
        self.assertFalse(d.read(self.root / "execution-amendment.json")["numerical_backend_changed"])
        with self.assertRaises(FileExistsError):
            self.run_dispatch(executor=execute)

    def test_worker_failure_and_original_failure_preserved(self):
        self.case(self.jobs[0])
        failure = b'{"error":"old coordinator intentionally stopped"}\n'
        (self.root / "failure.json").write_bytes(failure)
        result = self.run_dispatch(executor=lambda job: 1,
                                  reviewer=lambda root: dict(complete=False, passed=False, pending=["job_b"]))
        self.assertFalse(result["passed"])
        self.assertEqual(result["state"], "failed")
        self.assertEqual((self.root / "failure.json").read_bytes(), failure)
        self.assertEqual((self.root / "execution-provenance/failure.json").read_bytes(), failure)
        self.assertEqual((self.root / "status.json").read_bytes(), self.status)
        self.assertFalse(d.read(self.root / "review-execution.json")["passed"])

    def test_original_audit_failure_is_not_relaxed(self):
        self.case(self.jobs[0])
        def execute(job):
            self.case(job)
            return 0
        result = self.run_dispatch(executor=execute,
            reviewer=lambda root: dict(complete=True, passed=False, errors=["original timestep gate"]))
        self.assertFalse(result["passed"])
        self.assertEqual(d.read(self.root / "review-execution.json")["errors"], ["original timestep gate"])

    def test_publish_final_only_after_complete_original_review(self):
        self.case(self.jobs[0])
        def execute(job):
            self.case(job)
            return 0
        result = self.run_dispatch(executor=execute, publish_final=True)
        self.assertTrue(result["passed"])
        self.assertEqual(d.read(self.root / "status.json"), result)
        self.assertEqual((self.root / "execution-provenance/status.json").read_bytes(), self.status)

    def test_unchanged_original_worker_argv_and_cpu_environment(self):
        argv = d.unchanged_worker_argv(self.root, "job_a")
        self.assertEqual(argv[1:], [str(d.ORIGINAL), "worker", "--root", str(self.root), "--key", "job_a"])
        self.assertEqual(d.THREAD_ENV["CUDA_VISIBLE_DEVICES"], "")
        self.assertTrue(all(value == "1" for key, value in d.THREAD_ENV.items() if key != "CUDA_VISIBLE_DEVICES"))

    def test_scheduler_stops_new_admission_after_failure(self):
        executed = []
        def execute(job):
            executed.append(job["key"])
            return 1
        completed, failures = d.execute_remaining(self.jobs, 1, execute, lambda *a: None)
        self.assertEqual(executed, ["job_a"])
        self.assertEqual(completed, [])
        self.assertEqual(failures, [dict(key="job_a", returncode=1)])

    def qualification(self, **changes):
        worker = self.root / "worker_numba.py"
        kernel = self.root / "passive_numba.py"
        worker.write_text("# mock separately qualified worker\n")
        kernel.write_text("# mock kernel\n")
        report = dict(schema="passive-numba-qualification-v1", passed=True,
            protocol_sha256=d.sha(self.root / "protocol.json"),
            scope=dict(keys=[j["key"] for j in self.jobs], threads=[1, 2, 4]),
            pinned_sha256={str(path): d.sha(path) for path in (worker, kernel)})
        report.update(changes)
        path = self.root / "backend-qualification.json"
        d.exclusive_json(path, report)
        return worker, path

    def test_custom_worker_requires_exact_qualification_and_pins(self):
        worker, qualification = self.qualification()
        config = d.worker_configuration(self.root, self.protocol, self.jobs, worker, 2, qualification)
        self.assertTrue(config["custom"])
        self.assertEqual(config["environment"]["NUMBA_NUM_THREADS"], "2")
        self.assertEqual(d.worker_argv(self.root, "job_a", config)[1:],
            [str(worker), "--root", str(self.root), "--key", "job_a", "--threads", "2",
             "--qualification", str(qualification)])
        worker.write_text("# unqualified later change\n")
        with self.assertRaisesRegex(ValueError, "changed"):
            d.verify_worker_configuration(config)

    def test_custom_scope_cannot_be_expanded(self):
        worker, qualification = self.qualification(scope=dict(keys=["job_a"], threads=[1]))
        with self.assertRaisesRegex(ValueError, "keys/threads"):
            d.worker_configuration(self.root, self.protocol, self.jobs, worker, 2, qualification)

    def test_custom_qualification_cannot_target_another_protocol(self):
        worker, qualification = self.qualification(protocol_sha256="0" * 64)
        with self.assertRaisesRegex(ValueError, "exact scientific protocol"):
            d.worker_configuration(self.root, self.protocol, self.jobs, worker, 2, qualification)

    def test_custom_amendment_explicitly_records_backend_change(self):
        self.case(self.jobs[0])
        worker, qualification = self.qualification()
        def execute(job):
            self.case(job)
            return 0
        result = self.run_dispatch(worker_script=worker, threads=2,
                                   qualification=qualification, executor=execute)
        self.assertTrue(result["passed"])
        self.assertTrue(result["numerical_backend_changed"])
        amendment = d.read(self.root / "execution-amendment.json")
        self.assertEqual(amendment["requested_compute_threads"], 8)
        self.assertTrue(amendment["numerical_backend_changed"])
        self.assertEqual(amendment["backend"]["qualification_sha256"], d.sha(qualification))

    def test_original_mode_cannot_silently_request_kernel_threads(self):
        with self.assertRaisesRegex(ValueError, "unchanged original worker"):
            d.worker_configuration(self.root, self.protocol, self.jobs, None, 2, None)


if __name__ == "__main__":
    unittest.main(verbosity=2)
