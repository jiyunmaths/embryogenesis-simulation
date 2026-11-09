"""Workflow and algebra checks; no registered nine-path study is executed."""

from copy import deepcopy
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


def _runner():
    root = Path(__file__).resolve().parents[1]
    spec = importlib.util.spec_from_file_location("tracking_test_runner", root/"benchmarks/contact_geometry.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    config = json.loads((root/"docs/contact_tracking_config.json").read_text())
    return module, config


def test_registered_paths_and_json_identity():
    runner, config = _runner()
    specs = runner.tracking_fixture_specs(config)
    assert len(specs) == 9
    assert len({s["case_id"] for s in specs}) == 9
    assert specs == runner.tracking_fixture_specs(json.loads(json.dumps(config)))
    modified = deepcopy(config)
    modified["timesteps"].append(1/256)
    with pytest.raises(ValueError, match="fixed registered"):
        runner.tracking_fixture_specs(modified)


@pytest.mark.parametrize("key", ["paths", "reference_paths", "reference_solver_segments",
                                 "audit_reference_paths", "audit_reference_solver_segments",
                                 "developmental_histories", "experimental_datasets", "parameter_fits"])
def test_registered_budget_cannot_expand_silently(key):
    runner, config = _runner()
    config["budget"][key] += 1
    with pytest.raises(ValueError, match="fixed registered"):
        runner.tracking_fixture_specs(config)


@pytest.mark.parametrize("clock", [.5, 1.5])
def test_exact_zero_area_exchange_has_no_roundoff_contact(clock):
    runner, config = _runner()
    payload = runner.tracking_geometry(clock, 0., config)
    assert set(payload) == {"domain", "cells", "medium"}
    assert all(set(cell) == {"owner", "lower", "upper"} for cell in payload["cells"])
    assert payload["cells"][0]["upper"][0] == 0.
    assert payload["cells"][2]["upper"][0] == 0.
    _, areas = runner.tracking_truth(clock, 0., config)
    assert areas[0, 3] == areas[1, 2] == 0.


def test_amount_generator_conserves_columns_and_respects_zero_permeability():
    runner, config = _runner()
    volumes, areas = runner.tracking_truth(.2, .1, config)
    generator = runner._amount_generator(areas, volumes, .2)
    np.testing.assert_allclose(generator.sum(axis=0), 0., atol=1e-15)
    assert np.min(generator-np.diag(np.diag(generator))) >= 0
    np.testing.assert_array_equal(generator[:2, 2:], 0.)
    np.testing.assert_array_equal(runner._amount_generator(areas, volumes, 0.), 0.)
    # Dilution changes c=m/V even without exchange; m is the conserved state.
    later_volumes, _ = runner.tracking_truth(.4, .1, config)
    initial_amounts = volumes*np.asarray(config["initial_concentrations"])
    assert not np.array_equal(initial_amounts/later_volumes, initial_amounts/volumes)


def _records(runner, config):
    records = []
    for spec in runner.tracking_fixture_specs(config):
        medium = config["cases"][spec["case_index"]]["gap"] > 0
        records.append(dict(spec=spec, operational_error=None, all_states_resolved=True, contact_episodes_valid=True,
                            maximum_area_absolute_error=0., maximum_mesh_closure_absolute_error=0.,
                            maximum_volume_relative_error=0., maximum_mesh_volume_relative_error=0.,
                            maximum_cross_row_area=0. if medium else 1., maximum_amount_change=0.,
                            episode_counts={"1-4": 0, "2-3": 0} if medium else {"1-4": 2, "2-3": 1},
                            maximum_relative_mass_error=0., minimum_amount=.1,
                            maximum_concentration_absolute_error=0.))
    refs = [dict(case_name=c["name"], maximum_concentration_absolute_difference=0.) for c in config["cases"]]
    return records, refs


@pytest.mark.parametrize("defect", ["missing", "unresolved", "negative", "mass", "medium", "episode", "reference", "refinement"])
def test_saved_report_gates_reject_failed_coverage_and_controls(defect):
    runner, config = _runner()
    records, refs = _records(runner, config)
    assert runner.summarize_tracking(records, refs, config)["closed_partition_tracking_passed"]
    if defect == "missing":
        records.pop()
    elif defect == "unresolved":
        records[0]["all_states_resolved"] = False
    elif defect == "negative":
        records[0]["minimum_amount"] = -.01
    elif defect == "mass":
        records[0]["maximum_relative_mass_error"] = 1e-6
    elif defect == "medium":
        records[3]["maximum_cross_row_area"] = 1e-15
    elif defect == "episode":
        records[0]["episode_counts"]["1-4"] = 1
    elif defect == "reference":
        refs[0]["maximum_concentration_absolute_difference"] = 1e-6
    elif defect == "refinement":
        records[2]["maximum_concentration_absolute_error"] = 2e-6
    result = runner.summarize_tracking(records, refs, config)
    assert not result["closed_partition_tracking_passed"]
    assert not result["mechanics_qualified"]
    assert not result["developmental_promotion_allowed"]


def test_prepare_pins_registered_design_and_refuses_overwrite(tmp_path):
    runner, config = _runner()
    design = tmp_path/"registered_design.md"
    design.write_text("Unit workflow snapshot, not the registered scientific study.\n")
    config["design_path"] = str(design)
    configuration = tmp_path/"config.json"
    configuration.write_text(json.dumps(config))
    output = tmp_path/"workflow"
    manifest = runner.prepare(output, configuration)
    assert manifest["config"]["kind"] == "closed_partition_tracking"
    assert str(design) in [pin["path"] for pin in manifest["pins"]]
    assert not any(pin["path"].endswith("docs/contact_tracking.md") for pin in manifest["pins"])
    assert runner.validate_pins(output) == manifest
    with pytest.raises(FileExistsError):
        runner.prepare(output, configuration)
    design.write_text("Changed source\n")
    with pytest.raises(ValueError, match="Frozen source changed"):
        runner.validate_pins(output)


def test_existing_start_marker_refuses_all_solver_calls(tmp_path, monkeypatch):
    runner, config = _runner()
    (tmp_path/"execution_started.json").write_text("{}")
    def forbidden(*args, **kwargs):
        pytest.fail("No solver may run after an earlier attempt started")
    monkeypatch.setattr(runner, "tracking_reference", forbidden)
    with pytest.raises(ValueError, match="automatic rerun/overwrite refused"):
        runner.run_tracking(tmp_path, dict(config=config))


@pytest.mark.parametrize("tamper", ["source", "protocol"])
def test_execution_rechecks_immutable_inputs_before_saving_results(tmp_path, monkeypatch, tamper):
    runner, config = _runner()
    design = tmp_path/"registered_design.md"
    design.write_text("Unit workflow source.\n")
    config["design_path"] = str(design)
    configuration = tmp_path/"config.json"
    configuration.write_text(json.dumps(config))
    output = tmp_path/"workflow"
    manifest = runner.prepare(output, configuration)
    fabricated, _ = _records(runner, config)
    def reference(case, times, config, method):
        return np.zeros((len(times), 4))
    def candidate(spec, config, reference):
        if tamper == "source":
            design.write_text("Source changed during mocked execution.\n")
        else:
            (output/"protocol.json").write_text(json.dumps(manifest)+" \n")
        record = next(r for r in fabricated if r["spec"] == spec)
        return record, dict(times=np.array([0.]))
    monkeypatch.setattr(runner, "tracking_reference", reference)
    monkeypatch.setattr(runner, "evaluate_tracking_path", candidate)
    message = "Frozen source changed" if tamper == "source" else "Frozen protocol changed"
    with pytest.raises(ValueError, match=message):
        runner.run_tracking(output, manifest)
    assert not (output/"summary.json").exists()
    assert not (output/"paths.npz").exists()
