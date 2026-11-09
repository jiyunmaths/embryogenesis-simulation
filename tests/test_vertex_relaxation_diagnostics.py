"""Synthetic geometry/energy quadrature checks; no saved scientific scoring."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

SPEC = importlib.util.spec_from_file_location("vertex_relaxation_workflow", Path(__file__).parents[1]/"benchmarks/vertex_relaxation_diagnostics.py")
workflow = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(workflow)


def two_tetrahedra():
    vertices = np.array([[-1., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.], [0., 0., -1.]])
    free_upper = np.array([[0, 1, 3], [1, 2, 3], [2, 0, 3]])
    free_lower = np.where(free_upper == 3, 4, free_upper)[:, ::-1]
    interface = np.array([[0, 2, 1]])
    return vertices, [free_upper, free_lower], interface


def test_junction_classes_are_disjoint_and_complete():
    vertices, _, interface = two_tetrahedra()
    classes = workflow.topology_classes(len(vertices), interface)
    assert np.array_equal(classes["free_interior"], [3, 4])
    assert np.array_equal(classes["rim"], [0, 1, 2])
    assert classes["interface_interior"].size == 0


def test_positive_orthogonal_parts_close_areal_metric_dissipation():
    vertices, free, interface = two_tetrahedra()
    velocity = np.random.default_rng(9).normal(size=vertices.shape)
    masses = np.linspace(.1, .7, len(vertices))
    parts = workflow.dissipation_components(vertices, velocity, masses, free, interface, .05)
    assert parts["total"] == pytest.approx(np.sum(masses[:, None]*velocity**2)/.05)
    assert parts["primary_closure_relative"] < 1e-14
    assert parts["rim_closure_relative"] < 1e-14
    assert all(value >= 0 for value in parts.values())


def test_velocity_partition_is_rigid_motion_invariant():
    vertices, free, interface = two_tetrahedra()
    velocity = np.random.default_rng(3).normal(size=vertices.shape)
    masses = np.ones(len(vertices))
    rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    original = workflow.dissipation_components(vertices, velocity, masses, free, interface, .05)
    moved = workflow.dissipation_components(vertices@rotation+[4, 2, -5], velocity@rotation, masses, free, interface, .05)
    for key in original:
        assert moved[key] == pytest.approx(original[key], abs=1e-12)


def test_normal_free_interior_velocity_has_zero_free_tangent_part():
    vertices, free, interface = two_tetrahedra()
    velocity = np.zeros_like(vertices)
    normal = workflow.incident_area_vectors(vertices, np.vstack(free))
    velocity[3:] = normal[3:]
    parts = workflow.dissipation_components(vertices, velocity, np.ones(len(vertices)), free, interface, .05)
    assert parts["free_interior_normal"] > 0
    assert parts["free_interior_tangent"] == 0
    assert parts["rim_total"] == 0


def test_accepted_source_quadrature_is_separate_from_actual_energy_loss():
    data = dict(internal_times=np.array([0., .5, 1., 1.5]),
        diag__accepted_dt=np.array([.5, .5, .5]),
        diag__dissipation_rate=np.array([4., 3., 2.]),
        diag__energy_before=np.array([10., 8., 6.5]),
        diag__energy_after=np.array([8., 6.5, 5.5]))
    result = workflow.accepted_energy_budget(data, [.5, 1.5])
    assert result["actual_energy_loss"] == 2.5
    assert result["source_dissipation_integral"] == 2.5
    assert result["actual_minus_source"] == 0
    assert result["overlap_duration"] == 1.
    data["diag__energy_after"][-1] = 5.6
    result = workflow.accepted_energy_budget(data, [.5, 1.5])
    assert result["actual_energy_loss"] == pytest.approx(2.4)
    assert result["source_dissipation_integral"] == 2.5
    assert result["actual_minus_source"] == pytest.approx(-.1)


def test_energy_budget_rejects_mismatched_actual_clocks():
    data = dict(internal_times=np.array([0., 1.]), diag__accepted_dt=np.array([.5]),
                diag__dissipation_rate=np.array([1.]), diag__energy_before=np.array([2.]),
                diag__energy_after=np.array([1.]))
    with pytest.raises(ValueError, match="actual dt"):
        workflow.accepted_energy_budget(data, [0., 1.])


def configuration():
    import json
    return json.loads((Path(__file__).parents[1]/"docs/vertex_relaxation_diagnostics_config.json").read_text())


def test_late_budget_gate_uses_maximum_energy_budget_denominator():
    data = dict(internal_times=np.array([0., 1.]), diag__accepted_dt=np.array([1.]),
                diag__dissipation_rate=np.array([2.5]), diag__energy_before=np.array([10.]),
                diag__energy_after=np.array([7.6]))
    result = workflow.accepted_energy_budget(data, [0., 1.], final_dissipation=2.)
    assert result["late_budget_relative"] == pytest.approx(.1/2.5)
    assert result["source_dissipation_trapezoid"] == pytest.approx(2.25)
    with pytest.raises(ValueError, match="exact saved accepted clocks"):
        workflow.accepted_energy_budget(data, [.5, 1.])


def synthetic_records():
    records = []
    for dt in (.02, .01):
        records.append(dict(spec=dict(physical_id="synthetic", preparation="control", mesh_index=0, dt=dt),
            accepted_late_budget=dict(actual_energy_loss=.01, source_dissipation_integral=.01001),
            sampled_late_fractions=dict(tangential_total=.9, geometry_direction_total=.1),
            metrics=dict(late_area_relative_span=1e-5, late_wire_ratio_span=1e-5),
            checks=dict(source_velocity_absolute=True, positive_late_budget=True,
                        sampled_budget_relative=True, late_budget_relative=True)))
    return records


def test_mechanical_label_requires_budgets_and_both_clock_agreements():
    config = configuration()
    records = synthetic_records()
    checks = workflow.apply_classifications(records, config)
    assert checks[0]["passed"]
    assert all(r["classification"] == "compatible_mesh_redistribution" for r in records)
    records = synthetic_records()
    records[0]["accepted_late_budget"]["actual_energy_loss"] *= 2
    workflow.apply_classifications(records, config)
    assert all(r["classification"] == "unresolved" for r in records)
    assert all(r["fraction_scope"] == "sampled profiles only" for r in records)


def test_tangential_profile_is_not_interpreted_when_sample_coverage_fails():
    records = synthetic_records()
    records[0]["checks"]["sampled_budget_relative"] = False
    workflow.apply_classifications(records, configuration())
    assert records[0]["classification"] == "unresolved"
    assert records[0]["tangential_motion_is_artifact_proof"] is False


def test_geometric_direction_label_and_mixed_label_are_separate():
    records = synthetic_records()
    for record in records:
        record["sampled_late_fractions"] = dict(tangential_total=.1, geometry_direction_total=.9)
    workflow.apply_classifications(records, configuration())
    assert all(r["classification"] == "geometry_direction_dominated" for r in records)
    records = synthetic_records()
    for record in records:
        record["metrics"]["late_area_relative_span"] = .1
    workflow.apply_classifications(records, configuration())
    assert all(r["classification"] == "mixed" for r in records)


def test_prepare_pins_inputs_and_reuses_embedding_by_hash_without_scoring(tmp_path, monkeypatch):
    import json
    config = configuration()
    design = tmp_path/"design.md"
    design.write_text("Frozen synthetic registration before scoring.\n")
    config["design_path"] = str(design)
    config_path = tmp_path/"config.json"
    config_path.write_text(json.dumps(config))
    def forbidden(*args):
        raise AssertionError("prepare must not evaluate saved meshes or import mechanics")
    monkeypatch.setattr(workflow, "analyze_case", forbidden)
    monkeypatch.setattr(workflow, "isolated_module", forbidden)
    output = tmp_path/"analysis"
    manifest = workflow.prepare(output, config_path)
    assert len(manifest["fixtures"]) == 8
    assert manifest["original_qualification_preserved"] is True
    assert manifest["original_qualification_status"] is False
    assert workflow.validate_pins(output) == manifest
    paths = {pin["path"] for pin in manifest["pins"]}
    assert str(Path(config["input_root"])/"independent_review.json") in paths
    assert str(Path(config["input_root"])/"rim_parameterization_diagnostic.json") in paths
    assert not (output/"cases").exists()
    design.write_text("Changed after preparation.\n")
    with pytest.raises(ValueError, match="Frozen input or source changed"):
        workflow.validate_pins(output)


def test_input_contract_rejects_duplicate_paths_and_incomplete_budget():
    config = configuration()
    config["case_ids"][1] = config["case_ids"][0]
    with pytest.raises(ValueError, match="eight unique"):
        workflow.specifications(config)
    config = configuration()
    config["budget"]["saved_meshes"] = 967
    with pytest.raises(ValueError, match="fixed saved-data budget"):
        workflow.specifications(config)
