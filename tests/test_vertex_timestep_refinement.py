"""Bounded clock protocol and adversarial numerical decisions; no scientific runs."""
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

ROOT = Path(__file__).parents[1]
SPEC = importlib.util.spec_from_file_location("vertex_timestep_workflow", ROOT/"benchmarks/vertex_timestep_refinement.py")
workflow = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(workflow)


def config():
    return json.loads((ROOT/"docs/vertex_timestep_refinement_config.json").read_text())


def saved_pair():
    vertices = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    topology = np.array([[0, 1, 2]], dtype=np.int64)
    result = []
    for dt in (.01, .005):
        data = dict(initial_vertices=vertices.copy(), final_vertices=vertices.copy(), states=np.array([vertices, vertices]),
                    times=np.array([0., 1.]), diag__accepted_dt=np.full(round(1/dt), dt))
        data.update({key: topology.copy() for key in workflow.TOPOLOGY_KEYS})
        result.append(data)
    return result


def records():
    result = []
    for dt in (.01, .005):
        result.append(dict(spec=dict(physical_id="synthetic", preparation="distorted", mesh_index=1, dt=dt),
            accepted_late_budget=dict(actual_energy_loss=.01, source_dissipation_integral=.010001),
            sampled_late_fractions=dict(tangential_total=.99, geometry_direction_total=.01),
            metrics=dict(late_area_relative_span=1e-5, late_wire_ratio_span=1e-5),
            checks=dict(source_velocity_absolute=True, positive_late_budget=True, sampled_budget_relative=True, late_budget_relative=True),
            numerical=dict(passed=True)))
    return result


def pair_comparison(rows=None, arrays=None):
    arrays = saved_pair() if arrays is None else arrays
    observations = [dict(areas=np.ones((2, 3))) for _ in range(2)]
    return workflow.compare_pair(records() if rows is None else rows, arrays, observations, config(), 1., 1.)


def test_close_positions_cannot_hide_energy_budget_or_rate_timestep_failure():
    rows = records()
    rows[0]["accepted_late_budget"]["source_dissipation_integral"] = .03
    rows[0]["checks"]["late_budget_relative"] = False
    pair = pair_comparison(rows)
    assert pair["metrics"]["dt_vertex_rms_scaled"] < 1e-14
    assert pair["checks"]["dt_vertex_rms_scaled"]
    assert not pair["checks"]["dt_late_dissipation_relative"]
    assert not workflow.finalize_records(rows, pair, config())
    assert all(row["classification"] == "unresolved" for row in rows)


def test_actual_accepted_dt_must_refine_even_when_requested_caps_differ():
    arrays = saved_pair()
    arrays[0]["diag__accepted_dt"] = arrays[1]["diag__accepted_dt"].copy()
    pair = pair_comparison(arrays=arrays)
    assert pair["metrics"]["actual_step_mean_ratio"] == 1.
    assert not pair["checks"]["actual_step_mean_ratio_min"]
    rows = records()
    assert not workflow.finalize_records(rows, pair, config())
    assert all(not row["late_profile_resolved"] for row in rows)


def test_both_paths_require_both_numerical_audits_before_classification():
    rows = records()
    rows[0]["numerical"]["passed"] = False
    pair = pair_comparison(rows)
    assert pair["passed"]
    assert not workflow.finalize_records(rows, pair, config())
    assert all(not row["checks"]["numerical_pair"] and row["classification"] == "unresolved" for row in rows)


def test_matching_rates_and_geometry_allow_only_scoped_resolution():
    rows = records()
    assert workflow.finalize_records(rows, pair_comparison(rows), config())
    assert all(row["classification"] == "compatible_mesh_redistribution" for row in rows)
    assert all(not row["tangential_motion_is_artifact_proof"] for row in rows)


@pytest.mark.parametrize("key", ["initial_vertices", *workflow.TOPOLOGY_KEYS])
def test_paired_preparation_and_topology_are_exact_not_tolerant(key):
    first, second = saved_pair()
    second[key] = second[key].copy()
    second[key].flat[0] += 1 if np.issubdtype(second[key].dtype, np.integer) else 1e-15
    with pytest.raises(ValueError, match="Exact archived"):
        workflow.require_exact_preparation(first, second)


def test_topology_dtype_is_part_of_exact_reference():
    first, second = saved_pair()
    second["interface_faces"] = second["interface_faces"].astype(np.int32)
    with pytest.raises(ValueError, match="interface_faces"):
        workflow.require_exact_preparation(first, second)


def test_rigid_motion_alignment_does_not_hide_nonrigid_displacement():
    first = np.array([[0., 0., 0.], [1., 0., 0.], [0., 2., 0.], [0., 0., 3.]])
    rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    assert workflow.aligned_vertex_rms(first, first@rotation+[2., -3., 4.]) < 1e-14
    second = first.copy(); second[0, 0] += .1
    assert workflow.aligned_vertex_rms(first, second) > .01


def test_constructing_refinement_never_reinitializes_or_retracts(monkeypatch, tmp_path):
    cfg = config(); cfg["parent_root"] = str(tmp_path)
    (tmp_path/"protocol.json").write_text(json.dumps(dict(config=dict(parameters=dict(volume=4., gamma_contact=1.2, mobility=.05), solver=dict(volume_tolerance=2e-13)))))
    baseline = saved_pair()[0]
    calls = []
    class CaptureModel:
        def __init__(self, initial, cell_faces, interface, **kwargs):
            calls.append((initial, cell_faces, interface, kwargs))
    module = SimpleNamespace(VertexDoublet=CaptureModel)
    workflow.make_model(cfg, baseline, dict(gamma_medium=1.), module)
    assert len(calls) == 1
    initial, faces, interface, kwargs = calls[0]
    assert np.array_equal(initial, baseline["initial_vertices"])
    assert kwargs["target_volumes"] == [4., 4.]
    assert np.array_equal(faces[0], baseline["cell0_faces"])
    assert np.array_equal(interface, baseline["interface_faces"])


def prepared(tmp_path):
    cfg = config()
    design = tmp_path/"design.md"; design.write_text("Prospective single-clock registration.\n")
    cfg["design_path"] = str(design)
    path = tmp_path/"config.json"; path.write_text(json.dumps(cfg))
    output = tmp_path/"analysis"
    manifest = workflow.prepare(output, path)
    return cfg, path, output, manifest


def test_prepare_uses_pinned_saved_baseline_without_loading_a_solver(tmp_path, monkeypatch):
    monkeypatch.setattr(workflow, "make_model", lambda *args: pytest.fail("preparation cannot construct a solver"))
    monkeypatch.setattr(workflow.HELPER, "analyze_case", lambda *args: pytest.fail("preparation cannot score arrays"))
    _, _, output, manifest = prepared(tmp_path)
    assert manifest["new_trajectories"] == manifest["reused_trajectories"] == 1
    assert [spec["dt"] for spec in manifest["fixtures"]] == [.01, .005]
    pins = {pin["path"] for pin in manifest["pins"]}
    assert any(path.endswith("free-vertex-doublet-v1/analysis/independent_review.json") for path in pins)
    assert any(path.endswith("free-vertex-relaxation-diagnostics-v1/analysis/independent_review.json") for path in pins)
    assert not (output/"started.json").exists()
    assert workflow.validate_pins(output) == manifest


def test_changed_configuration_is_rejected_before_any_integration(tmp_path):
    _, path, output, _ = prepared(tmp_path)
    path.write_text(path.read_text()+"\n")
    with pytest.raises(ValueError, match="Frozen input or source changed"):
        workflow.validate_pins(output)


def test_incomplete_pin_set_is_rejected(tmp_path):
    _, _, output, manifest = prepared(tmp_path)
    manifest["pins"].pop()
    workflow.write_json(output/"protocol.json", manifest)
    with pytest.raises(ValueError, match="incomplete or changed"):
        workflow.validate_pins(output)


@pytest.mark.parametrize("mutation", [
    lambda c: c.update(timesteps=[.01, .0025]),
    lambda c: c.update(duration=120.),
    lambda c: c["budget"].update(new_trajectories=2),
    lambda c: c["gates"].update(late_budget_relative=.1),
])
def test_no_automatic_new_clocks_horizons_paths_or_looser_budget_gates(mutation):
    cfg = config(); mutation(cfg)
    with pytest.raises(ValueError):
        workflow.specifications(cfg)


@pytest.mark.parametrize("marker", ["started.json", "raw", "cases", "review.json", "operational_failure.json"])
def test_existing_execution_never_launches_again(tmp_path, monkeypatch, marker):
    output = tmp_path/"analysis"; output.mkdir()
    workflow.write_json(output/"protocol.json", dict(config=config(), fixtures=[{}, {}]))
    monkeypatch.setattr(workflow, "validate_pins", lambda _: dict(config=config(), fixtures=[{}, {}]))
    (output/marker).touch()
    monkeypatch.setattr(workflow, "make_model", lambda *args: pytest.fail("a second launch is forbidden"))
    with pytest.raises(FileExistsError, match="one-shot"):
        workflow.run(output)


def test_solver_failure_is_retained_without_retry_or_baseline_integration(tmp_path, monkeypatch):
    output = tmp_path/"analysis"; output.mkdir()
    cfg = config(); specs = workflow.specifications(cfg)
    manifest = dict(config=cfg, fixtures=specs)
    workflow.write_json(output/"protocol.json", manifest)
    monkeypatch.setattr(workflow, "validate_pins", lambda _: manifest)
    monkeypatch.setattr(workflow, "isolated_module", lambda *args: object())
    calls = []
    class BrokenModel:
        initial_vertices = saved_pair()[0]["initial_vertices"]
        def integrate(self, **kwargs):
            calls.append(kwargs)
            raise FloatingPointError("synthetic bounded failure")
    monkeypatch.setattr(workflow, "make_model", lambda *args: BrokenModel())
    monkeypatch.setattr(workflow, "load_arrays", lambda _: saved_pair()[0])
    with pytest.raises(FloatingPointError, match="synthetic bounded failure"):
        workflow.run(output)
    assert len(calls) == 1 and calls[0]["dt"] == .005
    assert np.array_equal(calls[0]["initial_vertices"], saved_pair()[0]["initial_vertices"])
    failure = json.loads((output/"operational_failure.json").read_text())
    assert not failure["retry_allowed"] and not failure["original_qualification_status"]
    assert json.loads((output/"progress.json").read_text())["state"] == "failed"
    with pytest.raises(FileExistsError, match="one-shot"):
        workflow.run(output)
    assert len(calls) == 1


def test_endpoint_readout_failure_preserves_raw_coordinates_and_step_trail(tmp_path, monkeypatch):
    output = tmp_path/"analysis"; output.mkdir()
    cfg = config(); specs = workflow.specifications(cfg)
    manifest = dict(config=cfg, fixtures=specs)
    workflow.write_json(output/"protocol.json", manifest)
    monkeypatch.setattr(workflow, "validate_pins", lambda _: manifest)
    monkeypatch.setattr(workflow, "isolated_module", lambda *args: object())
    first = saved_pair()[0]
    trajectory = dict(times=first["times"], states=first["states"], internal_times=np.array([0., 1.]),
        sample_indices=np.array([0, 1]), final_vertices=first["final_vertices"], final_time=1., complete=True,
        diagnostics=dict(accepted_dt=np.array([1.])), attempt_diagnostics=dict(accepted=np.array([False, True])),
        topology_changes=0, cap_or_symmetry_projection=False, self_intersection_checked=False)
    class EndpointFailure:
        initial_vertices = first["initial_vertices"]
        cell_faces = [first["cell0_faces"], first["cell1_faces"]]
        free_faces = [first["free0_faces"], first["free1_faces"]]
        interface_faces = first["interface_faces"]
        def integrate(self, **kwargs):
            return trajectory
        def energy_gradient(self, vertices):
            raise FloatingPointError("synthetic endpoint readout failure")
    monkeypatch.setattr(workflow, "make_model", lambda *args: EndpointFailure())
    monkeypatch.setattr(workflow, "load_arrays", lambda _: first)
    with pytest.raises(FloatingPointError, match="endpoint readout failure"):
        workflow.run(output)
    raw_path = output/"raw/cases"/(cfg["refined_case_id"]+".npz")
    with np.load(raw_path, allow_pickle=False) as data:
        assert np.array_equal(data["states"], trajectory["states"])
        assert np.array_equal(data["attempt__accepted"], [False, True])
        assert np.array_equal(data["diag__accepted_dt"], [1.])
    raw_record = json.loads(raw_path.with_suffix(".json").read_text())
    assert raw_record["arrays_sha256"] == workflow.sha256(raw_path)
    assert (output/"operational_failure.json").exists()
