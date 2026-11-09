"""Registration, independent geometry, and saved-array gates for cap mechanics.

Small equilibrium fixtures test the evaluator without executing its scientific
12-path panel. The benchmark is a cap-family mechanics check, not calibration.
"""
from copy import deepcopy
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
import pytest

from embryo.contact_dynamics import CapDoublet


SPEC = importlib.util.spec_from_file_location("cap_workflow", Path(__file__).parents[1]/"benchmarks/contact_dynamics.py")
workflow = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(workflow)


def configuration():
    return json.loads((Path(__file__).parents[1]/"docs/cap_doublet_config.json").read_text())


def equilibrium_fixture():
    config = configuration()
    config["duration"] = .5
    config["sample_interval"] = .25
    spec = workflow.cap_fixture_specs(config)[0]
    target = workflow.cap_reference_target(config["parameters"], spec["gamma_medium"])
    spec["initial_a"] = target["a"]
    times = np.linspace(0, .5, 11)
    state = np.column_stack([np.full(11, target["a"]), target["contact_area"]*times, np.zeros(11)])
    p = config["parameters"]
    model = CapDoublet(volume=p["volume"], gamma_medium=spec["gamma_medium"],
                       gamma_contact=p["gamma_contact"], mobility=p["mobility"])
    geometry = np.array([[model.geometry(a)["computed_volume" if key == "volume" else key]
                           for key in workflow.CAP_GEOMETRY_COLUMNS] for a in state[:, 0]])
    arrays = dict(internal_times=times, internal_states=state, times=times[::5], states=state[::5],
        geometry=geometry,
        concentrations=workflow.cap_tracer(state[:, 1], p["volume"], p["P"], p["initial_concentrations"]),
        zero_permeability_concentrations=workflow.cap_tracer(state[:, 1], p["volume"], 0., p["initial_concentrations"]))
    return config, spec, arrays, state.copy()


def test_fixed_panel_counts_and_no_prescribed_end_geometry():
    config = configuration()
    specs = workflow.fixture_specs(config)
    assert len(specs) == 12
    assert len({s["physical_id"] for s in specs}) == 4
    assert [s["dt"] for s in specs[:3]] == [.05, .025, .0125]
    assert all(s["kind"] == workflow.CAP_KIND for s in specs)
    assert all("target_a" not in s and "final_area" not in s for s in specs)


@pytest.mark.parametrize("change", [
    lambda c: c["parameters"].update(target_a=.8),
    lambda c: c["initial_contact_radii"].__setitem__(0, 0.),
    lambda c: c["gamma_medium"].__setitem__(0, .5),
    lambda c: c["timesteps"].__setitem__(0, .03),
])
def test_invalid_or_prescribed_geometry_inputs_rejected(change):
    config = configuration()
    change(config)
    with pytest.raises(ValueError):
        workflow.cap_fixture_specs(config)


@pytest.mark.parametrize("gamma", [1., 2.])
def test_independent_target_has_correct_measured_young_angle_and_volume(gamma):
    config = configuration()
    p = config["parameters"]
    target = workflow.cap_reference_target(p, gamma)
    geometry = workflow.cap_reference_geometry(target["a"], p["volume"], gamma, p["gamma_contact"])
    assert geometry[2] == pytest.approx(p["volume"], rel=2e-14)
    assert geometry[0] == pytest.approx(target["h"], rel=2e-14)
    assert geometry[7] == pytest.approx(target["external_angle"], abs=2e-14)
    assert abs(geometry[6]) < 1e-13


def test_reference_equations_do_not_load_candidate(monkeypatch):
    config, spec, arrays, _ = equilibrium_fixture()
    spec["initial_a"] = float(arrays["internal_states"][0, 0])
    def forbidden():
        raise AssertionError("reference called the candidate")
    monkeypatch.setattr(workflow, "_candidate_module", forbidden)
    values, metadata = workflow.cap_reference_path(config, spec, "Radau", arrays["internal_times"])
    assert metadata["success"]
    assert np.max(abs(values-arrays["internal_states"])) < 2e-13


def test_passive_exchange_conserves_amount_and_zero_P_is_exact():
    p = configuration()["parameters"]
    exposure = np.array([0., .1, 10., 1e5])
    concentration = workflow.cap_tracer(exposure, p["volume"], p["P"], p["initial_concentrations"])
    assert np.max(abs(concentration.sum(axis=1)-sum(p["initial_concentrations"]))) < 5e-16
    assert concentration[0] == pytest.approx(p["initial_concentrations"])
    assert concentration[-1] == pytest.approx([.6, .6])
    assert np.array_equal(workflow.cap_tracer(exposure, p["volume"], 0., p["initial_concentrations"]),
                          np.broadcast_to(p["initial_concentrations"], (4, 2)))


def test_equilibrium_saved_arrays_pass_all_path_gates():
    config, spec, arrays, reference = equilibrium_fixture()
    audit = workflow.cap_audit_path(arrays, reference, config, spec)
    assert audit["passed"], audit
    assert audit["checks"]["clocks"]


@pytest.mark.parametrize("field", ["concentrations", "geometry", "states", "zero_permeability_concentrations"])
def test_saved_array_tampering_fails_even_with_correct_reference(field):
    config, spec, arrays, reference = equilibrium_fixture()
    arrays = {k: v.copy() for k, v in arrays.items()}
    arrays[field][-1, 0] += .1
    audit = workflow.cap_audit_path(arrays, reference, config, spec)
    assert not audit["passed"]


def test_closed_mesh_readout_has_opposed_shared_disk_and_second_level_improves():
    config = configuration()
    model = CapDoublet()
    a = model.equilibrium()["a"]
    geometry = workflow.cap_reference_geometry(a, model.volume, model.gamma_medium, model.gamma_contact)
    reviews = []
    for index, level in enumerate(config["mesh_levels"]):
        mesh = model.closed_meshes(a, polar_rings=level["polar"], azimuth_segments=level["azimuth"])
        review = workflow.cap_mesh_audit(mesh, geometry, config, index)
        assert review["passed"], review
        assert all(s["euler_characteristic"] == 2 for s in review["cells"])
        reviews.append(review)
    for key in ("area_relative", "volume_relative", "disk_area_relative"):
        assert reviews[1][key] < reviews[0][key]
    mesh["cells"][0]["faces"] = mesh["cells"][0]["faces"][:-1]
    assert not workflow.cap_mesh_audit(mesh, geometry, config, 1)["passed"]


def test_prepare_pins_without_running_and_changed_design_is_rejected(tmp_path, monkeypatch):
    config = configuration()
    design = tmp_path/"design.md"
    design.write_text("Registered fixture; no outcomes.\n")
    config["design_path"] = str(design)
    config_path = tmp_path/"config.json"
    config_path.write_text(json.dumps(config))
    def forbidden():
        raise AssertionError("prepare executed candidate")
    monkeypatch.setattr(workflow, "_candidate_module", forbidden)
    output = tmp_path/"analysis"
    manifest = workflow.prepare(output, config_path)
    assert len(manifest["fixtures"]) == 12
    assert (output/"protocol.json").exists()
    assert not (output/"references.npz").exists()
    assert workflow.validate_pins(output) == manifest
    design.write_text("Changed after freeze.\n")
    with pytest.raises(ValueError, match="Frozen source changed"):
        workflow.validate_pins(output)


def test_existing_execution_is_not_overwritten(tmp_path):
    config = configuration()
    design = tmp_path/"design.md"
    design.write_text("Fixed design.\n")
    config["design_path"] = str(design)
    config_path = tmp_path/"config.json"
    config_path.write_text(json.dumps(config))
    output = tmp_path/"analysis"
    workflow.prepare(output, config_path)
    (output/"started.json").write_text("{}")
    with pytest.raises(FileExistsError, match="one-shot"):
        workflow.run(output)
