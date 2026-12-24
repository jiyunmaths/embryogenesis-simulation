"""Synthetic postprocessing checks; never execute against an active study."""
from copy import deepcopy
import fcntl
import importlib.util
from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from embryo.moving_cue_assays import FAMILIES, THRESHOLDS, clock_pair


FILE = Path(__file__).parents[1] / "archive/study-reviews/2026-11-07-moving-identity-cue/review_adapter.py"
SPEC = importlib.util.spec_from_file_location("moving_cue_review_adapter_test", FILE)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)


def test_digest_accepts_actual_module_file_string_without_monkeypatching():
    assert isinstance(M.__file__, str)
    assert M.digest(M.__file__) == M.digest(Path(M.__file__))
    assert M.digest(M.__file__) == M.digest(FILE)


def clock_histories():
    rows = []
    for time in 24. + np.arange(81) * .075:
        rows.append(dict(time=float(time), addresses=list(FAMILIES), ids=list(range(32)),
            volumes=[1.] * 32, paths={"2": dict(amounts=[[[1.] * 32, [1.] * 32, [.1] * 32]],
            concentrations=[[[1.] * 32, [1.] * 32, [1.] * 32]])}, axis_ratio=1.1,
            polarity=np.zeros((32, 3)).tolist(), transport_spectrum=[0.] * 32,
            profiles={name: [0] * 32 for name in THRESHOLDS}))
    second = deepcopy(rows)
    for row in second:
        row["paths"]["2"]["amounts"][0][0][0] *= 1.000001
        row["paths"]["2"]["concentrations"][0][0][0] *= 1.000001
    limits = dict(chemical_distribution_log=.01, contrast_absolute=.005, relative_axis=.01,
        relative_total_volume=.005, relative_whole_amount=.005, mean_polarity=.01,
        relative_spectrum=.01, unmatched_observations=40, cell_count_difference=1)
    return rows, second, limits


def test_real_clock_pair_json_failure_is_resolved_without_changing_values():
    pair = clock_pair(*clock_histories())
    with pytest.raises(TypeError):
        json.dumps(pair, allow_nan=False)
    converted = M.JsonFacade.loads(M.JsonFacade.dumps(pair, indent=2, allow_nan=False))
    assert converted["checks"] == pair["checks"]
    assert converted["errors"] == pair["errors"]
    assert converted["profile_disagreements"] == pair["profile_disagreements"]
    assert converted["cell_specific_claims_qualified"] == pair["cell_specific_claims_qualified"]


def test_numpy_json_conversion_preserves_integer_float_and_boolean_values():
    values = dict(integer=np.uint64(2 ** 64 - 1), flag=np.bool_(True),
                  float=np.float32(.1), array=np.array([[1., 2.], [3., 4.]]))
    saved = json.loads(M.JsonFacade.dumps(values))
    assert saved["integer"] == 2 ** 64 - 1
    assert saved["flag"] is True
    assert saved["float"] == values["float"].item()
    assert saved["array"] == values["array"].tolist()


@pytest.mark.parametrize("value", [object(), 1 + 2j, np.complex128(1 + 2j),
                                  np.array([object()], dtype=object)])
def test_unsupported_types_are_rejected(value):
    with pytest.raises(TypeError):
        M.JsonFacade.dumps(value)


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -float("inf"),
                                  np.float32("nan"), np.array([np.inf])])
def test_nonfinite_values_are_rejected_instead_of_replaced(value):
    with pytest.raises(ValueError):
        M.JsonFacade.dumps(value)


def test_global_json_is_unchanged_and_custom_converters_cannot_bypass_rejection():
    original_dumps, original_loads = json.dumps, json.loads
    assert M.JsonFacade.loads('{"a": 1}') == {"a": 1}
    M.JsonFacade.dumps(np.array([1., 2.]))
    assert json.dumps is original_dumps and json.loads is original_loads
    with pytest.raises(TypeError):
        json.dumps(np.bool_(True))
    with pytest.raises(TypeError, match="Custom JSON"):
        M.JsonFacade.dumps(object(), default=str)
    with pytest.raises(ValueError, match="Nonfinite"):
        M.JsonFacade.dumps(float("nan"), allow_nan=True)


def completed_fixture(tmp_path, *, failure=False):
    reviewer = tmp_path / "original_review.py"
    if failure:
        reviewer.write_text('import json\ndef review(root):\n    raise ValueError("scientific gate failed")\n')
    else:
        reviewer.write_text('import json\nimport numpy as np\ndef review(root):\n'
            '    result = {"passed": np.bool_(True), "numerical_accepted": True, "value": np.float32(.1)}\n'
            '    (root / "review.json").write_text(json.dumps(result, indent=2, allow_nan=False))\n'
            '    return result\n')
    (tmp_path / "coordinator.lock").touch()
    jobs = []
    for mode, case, clock in product(("no_division", "division"), ("sham", "high"), ("fine", "refined")):
        key = f"{mode}__{case}__{clock}"
        jobs.append(dict(mode=mode, case=case, clock=clock, key=key))
        folder = tmp_path / "paths" / key
        folder.mkdir(parents=True)
        output = folder / "history.json"
        output.write_text("[]\n")
        (folder / "result.json").write_text(json.dumps(dict(job=dict(key=key), passed=True,
            checks=dict(valid=True), files={output.name: M.digest(output)})))
        for variant in M.VARIANTS:
            reference = tmp_path / "references" / f"{key}__{variant}"
            reference.mkdir(parents=True)
            native = reference / "epoch-000.npz"
            native.write_bytes(b"synthetic output; scientific reviewer is replaced only in this test")
            (reference / "result.json").write_text(json.dumps(dict(job=key, variant=variant,
                complete=True, passed=True, checks=dict(valid=True),
                files=[dict(path=str(native), sha256=M.digest(native))])))
    protocol = dict(jobs=jobs, pinned_sha256={str(reviewer): M.digest(reviewer)})
    (tmp_path / "protocol.json").write_text(json.dumps(protocol))
    return reviewer, jobs


def test_completed_synthetic_audit_saves_provenance_and_preserves_global_json(tmp_path):
    reviewer, _ = completed_fixture(tmp_path)
    original = json.dumps
    answer = M.run_review(tmp_path, reviewer)
    assert answer["passed"] and json.dumps is original
    saved = json.loads((tmp_path / "review.json").read_text())
    assert saved["value"] == np.float32(.1).item()
    provenance = json.loads((tmp_path / M.SIDECAR).read_text())
    assert provenance["adapter_sha256"] == M.digest(FILE)
    assert provenance["original_review_sha256"] == M.digest(reviewer)
    assert provenance["review_sha256"] == M.digest(tmp_path / "review.json")
    assert len(provenance["completed_result_sha256"]) == 40
    assert provenance["gpu_results"] == 8 and provenance["reference_results"] == 32


@pytest.mark.parametrize("damage", ["missing_gpu", "missing_reference", "failed_reference",
    "incomplete_reference", "failed_gpu_check", "missing_output", "changed_pin", "wrong_job"])
def test_incomplete_failed_or_changed_inputs_cannot_invoke_review(tmp_path, damage):
    reviewer, jobs = completed_fixture(tmp_path)
    key = jobs[0]["key"]
    gpu = tmp_path / "paths" / key / "result.json"
    reference = tmp_path / "references" / f"{key}__{M.VARIANTS[0]}" / "result.json"
    if damage == "missing_gpu":
        gpu.unlink()
    elif damage == "missing_reference":
        reference.unlink()
    elif damage in ("failed_reference", "incomplete_reference"):
        saved = json.loads(reference.read_text())
        saved["passed" if damage == "failed_reference" else "complete"] = False
        reference.write_text(json.dumps(saved))
    elif damage == "failed_gpu_check":
        saved = json.loads(gpu.read_text()); saved["checks"]["valid"] = False
        gpu.write_text(json.dumps(saved))
    elif damage == "missing_output":
        (gpu.parent / "history.json").unlink()
    elif damage == "changed_pin":
        reviewer.write_text(reviewer.read_text() + "\n# changed\n")
    else:
        saved = json.loads(reference.read_text()); saved["job"] = "wrong"
        reference.write_text(json.dumps(saved))
    with pytest.raises(ValueError):
        M.run_review(tmp_path, reviewer)
    assert not (tmp_path / "review.json").exists()
    assert not (tmp_path / M.SIDECAR).exists()


def test_active_coordinator_cannot_be_raced(tmp_path):
    reviewer, _ = completed_fixture(tmp_path)
    with (tmp_path / "coordinator.lock").open("r") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with pytest.raises(ValueError, match="still running"):
            M.run_review(tmp_path, reviewer)
    assert not (tmp_path / "review.json").exists()


def test_scientific_gate_failure_propagates_without_acceptance_or_sidecar(tmp_path):
    reviewer, _ = completed_fixture(tmp_path, failure=True)
    with pytest.raises(ValueError, match="scientific gate failed"):
        M.run_review(tmp_path, reviewer)
    assert not (tmp_path / "review.json").exists()
    assert not (tmp_path / M.SIDECAR).exists()
