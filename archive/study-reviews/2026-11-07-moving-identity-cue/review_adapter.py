"""Postprocessing-only JSON adapter for the completed, pinned moving-cue audit.

Never import this tool into the live coordinator. It can run only after all
eight GPU results and 32 reference results are present and successful, and
after the coordinator has released its existing lock. The scientific review
function and its acceptance gates are executed unchanged. Only its module-local
JSON interface converts NumPy scalars/arrays to their lossless JSON equivalents.
"""
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
from itertools import product
import json
from pathlib import Path

import numpy as np


REPO = Path(__file__).resolve().parents[3]
ORIGINAL_REVIEWER = REPO / "archive/study-runs/2026-11-06-moving-identity-cue/final_review.py"
VARIANTS = ("Radau_original", "BDF_original", "Radau_tighter", "BDF_tighter")
SIDECAR = "review-adapter-provenance.json"


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def numpy_json_value(value):
    """Convert only NumPy's documented scalar/array JSON equivalents.

    No rounding, float downcast, replacement of nonfinite values or conversion
    of unsupported objects is permitted. Long-double values whose ``item``
    remains a NumPy scalar are intentionally unsupported.
    """
    if isinstance(value, np.generic):
        converted = value.item()
        if isinstance(converted, np.generic):
            raise TypeError(f"No lossless Python scalar conversion for {type(value).__name__}")
        return converted
    if isinstance(value, np.ndarray):
        return value.tolist()
    raise TypeError(f"Object of type {type(value).__name__} is not JSON serializable")


class JsonFacade:
    """Replace one review module's JSON binding, never the global JSON module."""

    loads = staticmethod(json.loads)

    @staticmethod
    def dumps(value, *args, **kwargs):
        if "default" in kwargs or "cls" in kwargs:
            raise TypeError("Custom JSON converters are not permitted by this adapter")
        if kwargs.get("allow_nan", False) is not False:
            raise ValueError("Nonfinite JSON output is not permitted")
        kwargs["allow_nan"] = False
        return json.dumps(value, *args, default=numpy_json_value, **kwargs)


def _read(path):
    return json.loads(Path(path).read_text())


def _successful(result, path, *, reference=False):
    checks = result.get("checks")
    if (result.get("passed") is not True or not isinstance(checks, dict) or
            not checks or not all(value is True for value in checks.values()) or
            (reference and result.get("complete") is not True) or
            ("complete" in result and result["complete"] is not True)):
        raise ValueError(f"Incomplete or failed saved result: {path}")


def completed_inputs(root, reviewer_path=ORIGINAL_REVIEWER):
    """Verify pins and successful saved markers; perform no integrations/writes."""
    root, reviewer_path = Path(root).resolve(), Path(reviewer_path).resolve()
    protocol_path = root / "protocol.json"
    protocol = _read(protocol_path)
    pins = protocol.get("pinned_sha256")
    if not isinstance(pins, dict) or not pins:
        raise ValueError("The protocol has no pinned input hash map")
    if str(reviewer_path) not in pins:
        raise ValueError("The original review implementation is not pinned by this protocol")
    for name, expected in pins.items():
        path = Path(name)
        if not path.is_absolute() or not path.is_file() or digest(path) != expected:
            raise ValueError(f"Pinned input is missing or changed: {name}")
    jobs = protocol.get("jobs", [])
    expected = set(product(("no_division", "division"), ("sham", "high"), ("fine", "refined")))
    actual = {(job.get("mode"), job.get("case"), job.get("clock")) for job in jobs}
    keys = [job.get("key") for job in jobs]
    if (len(jobs) != 8 or actual != expected or len(set(keys)) != 8 or
            any(not isinstance(key, str) or Path(key).name != key or key in (".", "..") for key in keys)):
        raise ValueError("Exactly eight distinct registered moving-cue paths are required")
    result_hashes = {}
    for job in jobs:
        key = job["key"]
        folder = root / "paths" / key
        path = folder / "result.json"
        if not path.is_file():
            raise ValueError(f"Missing completed GPU result: {path}")
        result = _read(path)
        _successful(result, path)
        if result.get("job", {}).get("key") != key:
            raise ValueError(f"GPU result identity differs from its registered job: {path}")
        files = result.get("files")
        if not isinstance(files, dict) or not files:
            raise ValueError(f"Missing saved GPU output list: {path}")
        for name in files:
            if not (folder / name).is_file():
                raise ValueError(f"Missing saved GPU output: {folder / name}")
        result_hashes[str(path)] = digest(path)
        for variant in VARIANTS:
            reference = root / "references" / f"{key}__{variant}" / "result.json"
            if not reference.is_file():
                raise ValueError(f"Missing completed independent reference: {reference}")
            saved = _read(reference)
            _successful(saved, reference, reference=True)
            if saved.get("job") != key or saved.get("variant") != variant:
                raise ValueError(f"Independent reference identity differs from registration: {reference}")
            outputs = saved.get("files")
            if not isinstance(outputs, list) or not outputs:
                raise ValueError(f"Missing independent reference outputs: {reference}")
            for output in outputs:
                target = Path(output["path"])
                if not target.is_absolute():
                    target = reference.parent / target
                if not target.is_file():
                    raise ValueError(f"Missing independent reference output: {target}")
            result_hashes[str(reference)] = digest(reference)
    return dict(protocol=protocol, protocol_sha256=digest(protocol_path),
                original_review_sha256=digest(reviewer_path),
                completed_result_sha256=result_hashes)


@contextmanager
def coordinator_idle(root):
    """Use the existing coordinator lock without starting/stopping any process."""
    path = Path(root) / "coordinator.lock"
    if not path.is_file():
        raise ValueError("The existing coordinator lock file is required")
    with path.open("r") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError("The original study coordinator is still running") from error
        try:
            yield
        finally:
            fcntl.flock(stream, fcntl.LOCK_UN)


def run_review(root, reviewer_path=ORIGINAL_REVIEWER):
    """Invoke the unchanged completed-study review with module-local JSON repair."""
    root, reviewer_path = Path(root).resolve(), Path(reviewer_path).resolve()
    with coordinator_idle(root):
        verified = completed_inputs(root, reviewer_path)
        spec = importlib.util.spec_from_file_location(
            "moving_identity_cue_pinned_review_via_json_adapter", reviewer_path)
        if spec is None or spec.loader is None:
            raise ValueError("Cannot load the pinned scientific review implementation")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        module.json = JsonFacade
        answer = module.review(root)
        # The original review performs all scientific gates and writes review.json.
        review_path = root / "review.json"
        if not review_path.is_file():
            raise ValueError("The original review did not save review.json")
        provenance = dict(schema="moving-cue-json-review-adapter-v1",
            reviewed_utc=datetime.now(timezone.utc).isoformat(),
            adapter_path=str(Path(__file__).resolve()), adapter_sha256=digest(__file__),
            original_review_path=str(reviewer_path),
            original_review_sha256=verified["original_review_sha256"],
            protocol_sha256=verified["protocol_sha256"],
            completed_result_sha256=verified["completed_result_sha256"],
            review_sha256=digest(review_path), gpu_results=8, reference_results=32,
            operation="Module-local NumPy JSON conversion only; original scientific review function unchanged")
        destination = root / SIDECAR
        temporary = destination.with_name(destination.name + ".tmp")
        temporary.write_text(JsonFacade.dumps(provenance, indent=2) + "\n")
        temporary.replace(destination)
        return answer


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    arguments = parser.parse_args()
    result = run_review(arguments.root)
    print(JsonFacade.dumps(dict(passed=result["passed"],
                               numerical_accepted=result["numerical_accepted"],
                               provenance=str(arguments.root / SIDECAR)), indent=2))
