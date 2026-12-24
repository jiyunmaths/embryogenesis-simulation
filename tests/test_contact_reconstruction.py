"""Safety and truth-blindness checks for conditional contact reconstruction.

The successful fits in this module are exercised only after the prospective
candidate and panel have been registered.  Invalid-input checks never enter the
optimizer.
"""

import inspect
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from embryo import contact_reconstruction as reconstruction


def _small_simplex():
    axes = tuple(np.arange(n, dtype=float) * 0.014 for n in (4, 5, 6))
    fields = np.zeros((3, 4, 5, 6))
    fields[0] = 0.2
    fields[1] = 0.3
    fields[2] = 0.5
    return fields, axes


def _assert_unresolved(result):
    assert result["status"] == "UNRESOLVED"
    assert result["area"] is None
    assert result["conductance_over_P"] is None
    assert result["reason"]


@pytest.mark.parametrize(
    "defect",
    ["missing_phase", "shape", "nonfinite", "simplex", "negative_phase",
     "nonmonotone_axis", "unequal_spacing", "nonfinite_epsilon"],
)
def test_invalid_measurements_are_unresolved_without_optimization(monkeypatch, defect):
    fields, axes = _small_simplex()
    epsilon = 0.0425
    if defect == "missing_phase":
        fields = fields[:2]
    elif defect == "shape":
        fields = fields[:, :-1]
    elif defect == "nonfinite":
        fields[0, 0, 0, 0] = np.nan
    elif defect == "simplex":
        fields[2, 0, 0, 0] += 0.01
    elif defect == "negative_phase":
        fields[:, 0, 0, 0] = [-0.01, 0.3, 0.71]
    elif defect == "nonmonotone_axis":
        axes = (axes[0][::-1], *axes[1:])
    elif defect == "unequal_spacing":
        axes = (axes[0] * 2, *axes[1:])
    elif defect == "nonfinite_epsilon":
        epsilon = np.inf

    def optimizer_must_not_run(*args, **kwargs):
        pytest.fail("invalid measurement reached profile fitting")

    monkeypatch.setattr(reconstruction, "least_squares", optimizer_must_not_run)
    _assert_unresolved(reconstruction.reconstruct(fields, axes, epsilon))


def test_absent_cell_is_unresolved_even_with_sufficient_occupancy(monkeypatch):
    # More occupied voxels than the pinned training + held-out sample counts.
    # This reaches the absent-cell check rather than merely failing sample size.
    axes = tuple(np.arange(24, dtype=float) * 0.014 for _ in range(3))
    fields = np.zeros((3, 24, 24, 24))
    fields[0] = 0.4
    fields[2] = 0.6

    def optimizer_must_not_run(*args, **kwargs):
        pytest.fail("an absent cell reached profile fitting")

    monkeypatch.setattr(reconstruction, "least_squares", optimizer_must_not_run)
    result = reconstruction.reconstruct(fields, axes, 0.0425)
    _assert_unresolved(result)
    assert result["support_count"] >= reconstruction.TRAIN_COUNT + reconstruction.HOLDOUT_COUNT
    assert "positive weight" in result["reason"]


def test_candidate_api_has_no_ground_truth_or_fixture_input():
    parameters = inspect.signature(reconstruction.reconstruct).parameters
    assert list(parameters) == ["fields", "axes", "epsilon"]
    assert all(p.kind is inspect.Parameter.POSITIONAL_OR_KEYWORD for p in parameters.values())


@pytest.mark.parametrize("permeability", [0.0, 1.0])
def test_unresolved_contact_never_becomes_zero_exchange(permeability):
    result = {"status": "UNRESOLVED", "area": None, "conductance_over_P": None}
    with pytest.raises(ValueError):
        reconstruction.direct_conductance(result, permeability)


def _runner():
    root = Path(__file__).resolve().parents[1]
    path = root / "benchmarks/contact_reconstruction.py"
    specification = importlib.util.spec_from_file_location("contact_reconstruction_test_runner", path)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    config = json.loads((root / "docs/contact_reconstruction_config.json").read_text())
    return module, config


def _synthetic_record(spec, unresolved=False):
    # Fabricated reporting records, not results of profile fitting.
    touching = spec["gap_ratio"] == 0
    area = float(np.pi * spec["radius"] ** 2) if touching else 0.0
    return dict(
        spec=spec,
        operational_error=None,
        fit=dict(
            status="UNRESOLVED" if unresolved else "CONTACT" if touching else "GAP",
            area=None if unresolved else area,
            conductance_over_P=None if unresolved else area,
        ),
        truth=dict(area=area, category="touching" if touching else "gap", supplied_face_passed=True),
    )


def test_fixture_identity_is_independent_of_json_object_key_order():
    runner, config = _runner()
    expected = runner.fixture_specs(config)
    round_trip = json.loads(json.dumps(config, sort_keys=True))
    permuted = dict(reversed(list(config.items())))
    for key in ("normals", "shifts_voxels"):
        permuted[key] = dict(reversed(list(config[key].items())))
    assert runner.fixture_specs(round_trip) == expected
    assert runner.fixture_specs(permuted) == expected


def test_unresolved_core_remains_in_coverage_denominator():
    runner, config = _runner()
    records = [_synthetic_record(spec, unresolved=True) for spec in runner.fixture_specs(config)]
    summary = runner.summarize(records, config)
    assert summary["complete"]
    assert summary["n_core"] == 128
    assert summary["core_resolved"] == 0
    assert summary["off_model_unresolved"] == 16
    assert not summary["conditional_profile_passed"]
    assert not summary["developmental_promotion_allowed"]


def test_operational_error_is_not_successful_off_model_rejection():
    runner, config = _runner()
    records = [
        _synthetic_record(spec, unresolved=spec["kind"] == "off_model")
        for spec in runner.fixture_specs(config)
    ]
    assert runner.summarize(records, config)["conditional_profile_passed"]
    failed = next(record for record in records if record["spec"]["kind"] == "off_model")
    failed["operational_error"] = "RuntimeError: injected worker failure"
    summary = runner.summarize(records, config)
    assert summary["operational_errors"] == 1
    assert summary["off_model_unresolved"] == 15
    assert not summary["conditional_profile_passed"]


def test_status_mismatch_cannot_pass_even_with_exact_area():
    runner, config = _runner()
    records = [
        _synthetic_record(spec, unresolved=spec["kind"] == "off_model")
        for spec in runner.fixture_specs(config)
    ]
    failed = next(record for record in records if record["spec"]["kind"] == "core" and record["spec"]["gap_ratio"] > 0)
    failed["fit"]["status"] = "CONTACT"
    summary = runner.summarize(records, config)
    row = next(row for row in summary["cases"] if row["case_id"] == failed["spec"]["case_id"])
    assert not row["passed"]
    assert not summary["conditional_profile_passed"]


def test_evaluator_passes_measurements_only_and_scores_truth_afterward(monkeypatch):
    runner, config = _runner()
    spec = runner.fixture_specs(config)[0]
    fields, axes = _small_simplex()
    calls = []

    def spy(candidate_fields, candidate_axes, epsilon):
        assert candidate_fields is fields
        assert candidate_axes is axes
        assert epsilon == config["epsilon"]
        calls.append("candidate")
        return dict(status="UNRESOLVED", area=None, conductance_over_P=None, reason="spy")

    def score_truth(truth_spec, truth_config):
        assert calls == ["candidate"]
        assert truth_spec is spec and truth_config is config
        calls.append("truth")
        return dict(area=123.0, category="touching", withheld_truth_sidecar=True)

    monkeypatch.setattr(runner, "generate_fixture", lambda *_: (fields, axes))
    monkeypatch.setattr(runner, "geometric_truth", score_truth)
    monkeypatch.setattr(reconstruction, "reconstruct", spy)
    record = runner.evaluate_fixture(spec, config)
    assert calls == ["candidate", "truth"]
    assert record["operational_error"] is None
    assert record["truth"]["withheld_truth_sidecar"]
    assert "withheld_truth_sidecar" not in record["fit"]


def test_cell_label_swap_preserves_reconstructed_geometry():
    runner, config = _runner()
    # A registered quarter-width gap at oblique orientation and subvoxel offset.
    # Cell labels must only reverse the inferred normal, never change contact.
    spec = next(
        spec for spec in runner.fixture_specs(config)
        if spec["kind"] == "core" and spec["dx"] == 0.014
        and spec["radius"] == 0.15 and spec["gap_ratio"] == 0.25
        and spec["normal"] == "diag123" and spec["shift"] == "offset"
    )
    fields, axes = runner.generate_fixture(spec, config)
    original = reconstruction.reconstruct(fields, axes, config["epsilon"])
    swapped = reconstruction.reconstruct(fields[[1, 0, 2]], axes, config["epsilon"])
    assert original["status"] == swapped["status"] == "GAP"
    assert original["area"] == swapped["area"] == 0.0
    assert original["conductance_over_P"] == swapped["conductance_over_P"] == 0.0
    assert all(original["gates"].values()) and all(swapped["gates"].values())
    np.testing.assert_allclose(original["fit"]["center"], swapped["fit"]["center"], atol=1e-8, rtol=0)
    np.testing.assert_allclose(original["fit"]["normal"], -np.asarray(swapped["fit"]["normal"]), atol=1e-8, rtol=0)
    assert original["fit"]["radius"] == pytest.approx(swapped["fit"]["radius"], abs=1e-8)
    assert original["fit"]["gap"] == pytest.approx(swapped["fit"]["gap"], abs=1e-8)
    assert original["sampling"] == swapped["sampling"]

