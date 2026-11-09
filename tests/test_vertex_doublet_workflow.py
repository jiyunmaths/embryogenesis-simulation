"""Small registration and observation-map tests; never run the fixed panel."""
from copy import deepcopy
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

SPEC = importlib.util.spec_from_file_location("vertex_workflow", Path(__file__).parents[1]/"benchmarks/vertex_doublet.py")
workflow = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(workflow)


def configuration():
    return json.loads((Path(__file__).parents[1]/"docs/vertex_doublet_config.json").read_text())


def test_fixed_panel_literal_budget_and_distinct_clock_caps():
    config = configuration()
    specs = workflow.fixture_specs(config)
    assert len(specs) == config["budget"]["paths"] == 8
    assert {s["preparation"] for s in specs} == {"control", "distorted"}
    assert {s["dt"] for s in specs} == {.02, .01}
    assert all("final_vertices" not in s and "target_angle" not in s for s in specs)


@pytest.mark.parametrize("change", [
    lambda c: c["timesteps"].__setitem__(1, c["timesteps"][0]),
    lambda c: c["mesh_levels"].__setitem__(1, deepcopy(c["mesh_levels"][0])),
    lambda c: c["budget"].update(paths=7),
    lambda c: c["gates"].pop("intersection_area_scaled"),
    lambda c: c["parameters"].update(target_angle=1.),
    lambda c: c["sources"].pop(),
])
def test_unregistered_duplicates_or_incomplete_contract_are_rejected(change):
    config = configuration()
    change(config)
    with pytest.raises(ValueError):
        workflow.fixture_specs(config)


@pytest.mark.parametrize("mesh_index", [0, 1])
def test_registered_initializer_has_nonaxisymmetric_nonplanar_volume_constrained_distortion(mesh_index):
    config = configuration()
    spec = next(s for s in workflow.fixture_specs(config) if s["mesh_index"] == mesh_index and s["preparation"] == "distorted")
    model, initial, preparation = workflow.make_candidate(config, spec)
    shape = workflow.interface_shape_readout(initial, model.interface_faces)
    r0 = model.reference_length
    volumes, _ = model.volumes_and_gradients(initial)
    assert np.max(abs(volumes/config["parameters"]["volume"]-1)) <= config["solver"]["volume_tolerance"]
    assert shape["axis_ratio"] >= config["gates"]["initial_distorted_rim_axis_ratio_min"]
    assert shape["plane_rms"]/r0 >= config["gates"]["initial_distorted_planarity_rms_scaled_min"]
    assert preparation["newton_iterations"] >= 1
    assert not np.array_equal(initial, model.initial_vertices)


def test_free_sphere_fit_reads_geometry_without_input_tensions_or_targets():
    config = configuration()
    spec = workflow.fixture_specs(config)[0]
    model, initial, _ = workflow.make_candidate(config, spec)
    fit = workflow.sphere_fit_readout(initial, model.cell_faces, model.interface_faces)
    target = workflow.independent_young_target(config["parameters"]["volume"], spec["gamma_medium"], config["parameters"]["gamma_contact"])
    assert fit["maximum_rms"] < 1e-12
    assert fit["mean_angle"] == pytest.approx(target["external_angle"], abs=1e-12)
    transformed = initial@np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])+np.array([2., 3., -1.])
    rotated = workflow.sphere_fit_readout(transformed, model.cell_faces, model.interface_faces)
    assert rotated["mean_angle"] == pytest.approx(fit["mean_angle"], abs=1e-12)
    assert workflow.aligned_vertex_rms(initial, transformed) < 1e-12


def test_saved_surface_energy_counts_shared_interface_once():
    config = configuration()
    spec = workflow.fixture_specs(config)[0]
    model, initial, _ = workflow.make_candidate(config, spec)
    readout = workflow.surface_readout(initial, model.cell_faces, model.interface_faces, model.gamma_medium, model.gamma_contact)
    energy, _ = model.energy_gradient(initial)
    volumes, _ = model.volumes_and_gradients(initial)
    assert readout["energy"] == pytest.approx(energy, rel=1e-14)
    assert readout["volumes"] == pytest.approx(volumes, rel=1e-14)
    assert all(c["closed_oriented"] and c["euler_characteristic"] == 2 for c in readout["cells"])


def test_prepare_runs_no_candidate_and_pins_design(tmp_path, monkeypatch):
    config = configuration()
    design = tmp_path/"design.md"
    design.write_text("Fixed design, no outcomes.\n")
    config["design_path"] = str(design)
    path = tmp_path/"config.json"
    path.write_text(json.dumps(config))
    def forbidden():
        raise AssertionError("prepare must not import or run the candidate")
    monkeypatch.setattr(workflow, "candidate_module", forbidden)
    output = tmp_path/"analysis"
    manifest = workflow.prepare(output, path)
    assert len(manifest["pins"]) == 7
    assert workflow.validate_pins(output) == manifest
    assert not (output/"cases").exists()
    design.write_text("Changed design.\n")
    with pytest.raises(ValueError, match="Frozen source changed"):
        workflow.validate_pins(output)


def test_started_panel_is_never_overwritten(tmp_path):
    config = configuration()
    design = tmp_path/"design.md"
    design.write_text("Fixed design.\n")
    config["design_path"] = str(design)
    path = tmp_path/"config.json"
    path.write_text(json.dumps(config))
    output = tmp_path/"analysis"
    workflow.prepare(output, path)
    (output/"started.json").write_text("{}")
    with pytest.raises(FileExistsError, match="one-shot"):
        workflow.run(output)


def test_array_checkpoint_is_saved_even_when_saved_data_audit_raises(tmp_path, monkeypatch):
    config = configuration()
    config["duration"] = config["sample_interval"] = .01
    spec = workflow.fixture_specs(config)[0]
    model, initial, preparation = workflow.make_candidate(config, spec)
    velocity, diagnostic = model.velocity(initial)
    volume, _ = model.volumes_and_gradients(initial)
    energy = diagnostic["energy"]
    step = dict(accepted_dt=.01, energy_before=energy, energy_after=energy,
        volume0=volume[0], volume1=volume[1], gram_condition=diagnostic["gram_condition"],
        maximum_volume_rate=diagnostic["maximum_volume_rate"], radius_or_shape_clipping_count=0)
    trajectory = dict(times=np.array([0., .01]), states=np.array([initial, initial]),
        internal_times=np.array([0., .01]), sample_indices=np.array([0, 1]),
        final_vertices=initial.copy(), diagnostics={k: np.array([v]) for k, v in step.items()},
        attempt_diagnostics=dict(accepted=np.array([True]), reason=np.array(["accepted"])),
        topology_changes=0, cap_or_symmetry_projection=False, self_intersection_checked=False)
    monkeypatch.setattr(model, "integrate", lambda **kwargs: trajectory)
    monkeypatch.setattr(workflow, "make_candidate", lambda config, spec: (model, initial, preparation))
    def broken(*args):
        raise RuntimeError("intentional observation-map failure")
    monkeypatch.setattr(workflow, "audit_saved_path", broken)
    record = workflow.execute_case(tmp_path, config, spec)
    assert "intentional observation-map failure" in record["operational_error"]
    assert record["arrays_sha256"] == workflow.sha256(tmp_path/(spec["case_id"]+".npz"))
    with np.load(tmp_path/(spec["case_id"]+".npz")) as arrays:
        assert np.array_equal(arrays["final_vertices"], initial)
        assert "final_energy_gradient" in arrays
    with pytest.raises(FileExistsError, match="twice"):
        workflow.execute_case(tmp_path, config, spec)
