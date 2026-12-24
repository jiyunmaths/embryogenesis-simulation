"""Mechanical event, conservation, and reporting contracts for the reduced pilot.

The contact model is a two-body unilateral benchmark, not a production tissue
solver. Valid paths are executed only after registration of the protocol.
"""

from copy import deepcopy
import importlib.util
import inspect
import json
from pathlib import Path

import numpy as np
import pytest

from embryo import contact_dynamics as dynamics


def _parameters(**overrides):
    result = dict(k=2., mu=1., radii=[1., 1.], volumes=[1., 2.],
                  initial_x=-.1, P=1., initial_concentrations=[1., 0.])
    result.update(overrides)
    return result


def _segments():
    return [dict(end=1., force=1.), dict(end=2., force=-1.),
            dict(end=3., force=1.)]


def test_candidate_does_not_accept_prescribed_contact_tags_or_events():
    assert list(inspect.signature(dynamics.simulate).parameters) == ["parameters", "segments", "dt"]
    for key in ("status", "events", "episode_id", "contact_on_time", "area"):
        with pytest.raises((TypeError, ValueError)):
            dynamics.simulate(_parameters(**{key: "prescribed"}), _segments(), .01)
    for key in ("status", "events", "area"):
        segments = _segments()
        segments[0][key] = "prescribed"
        with pytest.raises((TypeError, ValueError)):
            dynamics.simulate(_parameters(), segments, .01)


@pytest.mark.parametrize("initial_x,expected", [(-1.e-12, "GAP"), (0., "TRANSITION"), (1.e-12, "CONTACT")])
def test_exact_transition_is_distinct_and_no_distance_cutoff(initial_x, expected):
    result = dynamics.classify_contact(initial_x, .5)
    assert result["status"] == expected
    if expected == "CONTACT":
        assert result["area"] > 0.
        assert dynamics.conductance_from_contact(result, 1.) > 0.
    else:
        assert result["area"] == 0.
        assert dynamics.conductance_from_contact(result, 1.) == 0.


@pytest.mark.parametrize("x,width", [(0., 1.e-6), (1.e-6, 1.e-6), (-1.e-6, 1.e-6)])
@pytest.mark.parametrize("permeability", [0., 1.])
def test_interval_touching_transition_stays_unresolved_even_at_zero_P(x, width, permeability):
    result = dynamics.classify_contact(x, .5, declared_uncertainty=width)
    assert result["status"] == "UNRESOLVED"
    assert result["area"] is None
    assert result["conductance_over_P"] is None
    with pytest.raises(ValueError):
        dynamics.conductance_from_contact(result, permeability)


def test_interval_strictly_inside_one_regime_can_be_classified():
    assert dynamics.classify_contact(.01, .5, declared_uncertainty=.001)["status"] == "CONTACT"
    assert dynamics.classify_contact(-.01, .5, declared_uncertainty=.001)["status"] == "GAP"


@pytest.mark.parametrize("permeability", [-1., np.nan, np.inf])
def test_invalid_permeability_cannot_create_exchange(permeability):
    with pytest.raises(ValueError):
        dynamics.conductance_from_contact(dict(status="CONTACT", area=1., conductance_over_P=1.), permeability)


@pytest.mark.parametrize("area", [-1., 0., np.nan, np.inf])
def test_invalid_saved_area_cannot_create_exchange(area):
    with pytest.raises(ValueError):
        dynamics.conductance_from_contact(dict(status="CONTACT", area=area, conductance_over_P=area), 1.)


def test_release_opens_gap_and_recontact_creates_new_episode():
    result = dynamics.simulate(_parameters(), _segments(), .01)
    events = result["events"]
    assert [event["kind"] for event in events] == ["ON", "OFF", "ON"]
    assert [event["episode_id"] for event in events] == [1, 1, 2]
    times = [event["time"] for event in events]
    assert 0. < times[0] < 1. < times[1] < 2. < times[2] < 3.
    assert max(abs(event["root_residual"]) for event in events) < 1.e-9
    assert all(state["conductance"] == 0. for state in result["states"] if state["x"] < 0.)
    assert any(state["status"] == "GAP" for state in result["states"])
    assert any(state["status"] == "CONTACT" and state["episode_id"] == 2 for state in result["states"])


def test_initial_contact_is_not_invented_on_event_and_force_free_gap_does_not_close():
    initial = dynamics.simulate(_parameters(initial_x=.1), [dict(end=.1, force=0.)], .01)
    assert initial["events"] == []
    assert initial["states"][0]["episode_id"] == 1
    gap = dynamics.simulate(_parameters(initial_x=-.1), [dict(end=.1, force=0.)], .01)
    assert gap["events"] == []
    assert all(state["x"] == -.1 and state["conductance"] == 0. for state in gap["states"])


def test_force_free_contact_relaxes_without_finite_cutoff_release():
    result = dynamics.simulate(_parameters(initial_x=.1), [dict(end=8., force=0.)], .01)
    assert result["events"] == []
    assert all(state["x"] > 0. and state["status"] == "CONTACT" for state in result["states"])
    assert 0. < result["states"][-1]["x"] < 1.e-6 * result["states"][0]["x"]


@pytest.mark.parametrize("force,kind", [(1., "ON"), (-1., None), (0., None)])
def test_force_selects_departure_from_exact_initial_transition(force, kind):
    result = dynamics.simulate(_parameters(initial_x=0.), [dict(end=.1, force=force)], .01)
    assert result["states"][0]["status"] == "TRANSITION"
    assert result["states"][0]["area"] == 0.
    assert [event["kind"] for event in result["events"]] == ([] if kind is None else [kind])
    if kind:
        assert result["events"][0]["time"] == 0.


def test_endpoint_touch_and_immediate_reversal_clears_episode_without_exchange():
    # Binary-representable values isolate the event policy from root rounding.
    result = dynamics.simulate(_parameters(initial_x=-.125), [dict(end=.125, force=1.), dict(end=.25, force=-1.)], .03125)
    assert [event["kind"] for event in result["events"]] == ["ON", "OFF"]
    assert result["events"][0]["time"] == .125
    assert result["events"][1]["time"] == .125
    assert result["states"][-1]["episode_id"] is None
    assert result["states"][-1]["status"] == "GAP"
    assert result["states"][-1]["J"] == 0.
    assert result["states"][-1]["concentrations"] == [1., 0.]
    assert all(event["zero_duration"] for event in result["events"])
    assert result["diagnostics"]["n_contact_episodes"] == 0


def test_unequal_volume_mass_conserved_across_off_and_recontact():
    result = dynamics.simulate(_parameters(), _segments(), .01)
    states = result["states"]
    volumes = np.asarray([1., 2.])
    previous_J = -np.inf
    for state in states:
        concentration = np.asarray(state["concentrations"])
        assert np.all(np.isfinite(concentration))
        assert np.all(concentration >= -1.e-13)
        assert np.dot(volumes, concentration) == pytest.approx(1., abs=2.e-12)
        assert state["J"] >= previous_J - 1.e-13
        previous_J = state["J"]
    # The gap pauses direct exchange rather than resetting chemical differences.
    gap_states = [state for state in states if 1. < state["time"] < 2. and state["status"] == "GAP"]
    assert len(gap_states) > 1
    assert np.allclose(gap_states[0]["concentrations"], gap_states[-1]["concentrations"], atol=1.e-13, rtol=0.)
    assert states[-1]["concentrations"][1] > gap_states[-1]["concentrations"][1]


def test_zero_permeability_preserves_chemistry_but_not_mechanical_events():
    result = dynamics.simulate(_parameters(P=0.), _segments(), .01)
    assert [event["kind"] for event in result["events"]] == ["ON", "OFF", "ON"]
    assert all(state["concentrations"] == [1., 0.] for state in result["states"])


def test_energy_declines_on_each_constant_force_piece():
    result = dynamics.simulate(_parameters(), _segments(), .01)
    assert result["substeps"]
    for piece in result["substeps"]:
        assert piece["energy_end"] <= piece["energy_start"] + 1.e-11
        assert piece["dissipation_integral"] >= -1.e-13
        assert abs(piece["energy_balance_residual"]) < 1.e-8


@pytest.mark.parametrize("changes", [
    dict(k=0.), dict(k=-1.), dict(mu=0.), dict(mu=np.nan),
    dict(radii=[0., 1.]), dict(radii=[1., -1.]),
    dict(volumes=[0., 2.]), dict(volumes=[1., np.inf]),
    dict(P=-1.), dict(P=np.nan), dict(initial_x=np.nan),
    dict(initial_concentrations=[1., -1.]), dict(initial_concentrations=[1., np.inf]),
])
def test_bad_physical_parameters_rejected(changes):
    with pytest.raises((TypeError, ValueError)):
        dynamics.simulate(_parameters(**changes), _segments(), .01)


@pytest.mark.parametrize("segments,dt", [
    ([dict(end=1., force=np.nan)], .01),
    ([dict(end=1., force=np.inf)], .01),
    ([dict(end=-1., force=1.)], .01),
    ([dict(end=1., force=1.), dict(end=.5, force=-1.)], .01),
    ([dict(end=1., force=1.)], 0.),
    ([dict(end=1., force=1.)], .1),  # dt * mu * k exceeds the registered RK4 bound.
])
def test_bad_force_schedule_or_timestep_rejected(segments, dt):
    with pytest.raises((TypeError, ValueError)):
        dynamics.simulate(_parameters(), segments, dt)


def _runner():
    root = Path(__file__).resolve().parents[1]
    path = root / "benchmarks/contact_dynamics.py"
    specification = importlib.util.spec_from_file_location("contact_dynamics_test_runner", path)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    config = json.loads((root / "docs/contact_dynamics_config.json").read_text())
    return module, config


def test_fixture_ids_survive_json_round_trip():
    runner, config = _runner()
    specs = runner.fixture_specs(config)
    assert runner.fixture_specs(json.loads(json.dumps(config, sort_keys=True))) == specs
    assert len({spec["case_id"] for spec in specs}) == len(specs)
    assert sum(spec["kind"] == "core" for spec in specs) == 21
    assert sum(spec["kind"] == "unknown" for spec in specs) == 3


@pytest.fixture(scope="module")
def reporting_panel():
    # This repeats the frozen, bounded panel only after protocol registration;
    # it supplies honest reports for corruption tests, not acceptance-by-mock.
    runner, config = _runner()
    records = [runner.evaluate_fixture(spec, config) for spec in runner.fixture_specs(config)]
    return runner, config, records


def test_unknown_controls_are_successful_abstentions_not_worker_failures(reporting_panel):
    runner, config, records = reporting_panel
    summary = runner.summarize(deepcopy(records), config)
    assert summary["complete"]
    assert summary["unknown_total"] == summary["unknown_passed"] == 3
    assert summary["operational_errors"] == 0
    assert summary["reduced_mechanical_contact_passed"]
    assert not summary["developmental_promotion_allowed"]


def test_missing_path_cannot_be_replaced_by_duplicate(reporting_panel):
    runner, config, originals = reporting_panel
    records = deepcopy(originals)
    records[-1] = deepcopy(records[-2])
    summary = runner.summarize(records, config)
    assert not summary["complete"]
    assert not summary["reduced_mechanical_contact_passed"]


@pytest.mark.parametrize("tamper", ["event_count", "event_episode", "status"])
def test_saved_pass_boolean_does_not_override_wrong_events_or_state_status(reporting_panel, tamper):
    runner, config, originals = reporting_panel
    records = deepcopy(originals)
    record = next(record for record in records if record["spec"].get("protocol_id") == "cycle")
    assert record["audit"]["passed"]
    if tamper == "event_count":
        record["candidate"]["events"].pop()
    elif tamper == "event_episode":
        record["candidate"]["events"][0]["episode_id"] = 999
    else:
        record["candidate"]["states"][0]["status"] = "CONTACT"
    summary = runner.summarize(records, config)
    assert not summary["reduced_mechanical_contact_passed"]
    failed = next(row for row in summary["case_checks"] if row["case_id"] == record["spec"]["case_id"])
    assert not failed["passed"]


def test_worker_failure_does_not_count_as_unknown_rejection(reporting_panel):
    runner, config, originals = reporting_panel
    records = deepcopy(originals)
    record = next(record for record in records if record["spec"]["kind"] == "unknown")
    record["operational_error"] = "RuntimeError: injected worker failure"
    summary = runner.summarize(records, config)
    assert summary["operational_errors"] == 1
    assert summary["unknown_passed"] == 2
    assert not summary["reduced_mechanical_contact_passed"]


@pytest.mark.parametrize("tamper", ["increment", "total"])
def test_tiny_positive_gap_exposure_cannot_hide_under_transport_tolerance(reporting_panel, tamper):
    runner, config, originals = reporting_panel
    records = deepcopy(originals)
    record = next(record for record in records if record["spec"].get("protocol_id") == "cycle")
    gap = next(piece for piece in record["candidate"]["substeps"] if piece["branch"].lower() == "gap")
    if tamper == "increment":
        gap["exposure_increment"] = 1.e-30
    else:
        gap["J_end"] = gap["J_start"] + 1.e-30
    summary = runner.summarize(records, config)
    assert not summary["reduced_mechanical_contact_passed"]
    audit = runner._mechanical_audit(record["candidate"], record["reference"]["trajectory"], config["gates"])
    assert not audit["gap_exposure_exactly_zero"]
    assert audit["gap_exposure_violations"]


def test_energy_increase_is_scaled_by_mechanical_energy_not_absolute_units(reporting_panel):
    runner, config, originals = reporting_panel
    record = deepcopy(next(record for record in originals if record["spec"].get("protocol_id") == "cycle"))
    gap = next(piece for piece in record["candidate"]["substeps"] if piece["branch"].lower() == "gap")
    gap["x_end"] = gap["x_start"] - 1.e-13
    audit = runner._mechanical_audit(record["candidate"], record["reference"]["trajectory"], config["gates"])
    # Deliberately below the old unscaled tolerance, but above the registered
    # dimensionless budget. Other continuity checks may also reject this report.
    raw = audit["maximum_energy_increase_within_force_pieces"]
    normalized = audit["maximum_normalized_energy_increase_within_force_pieces"]
    assert 0. < raw < config["gates"]["energy_slack"]
    assert normalized > config["gates"]["energy_slack"]
    assert normalized == pytest.approx(raw / audit["energy_normalization"])
    assert not audit["passed"]


def test_saved_tiny_negative_concentration_is_not_allowed_by_error_tolerance():
    runner, config = _runner()
    parameters = deepcopy(config["parameters"])
    parameters["initial_concentrations"] = [1., 0.]
    reference = runner.reference_trajectory(parameters, config["protocols"][0]["segments"])
    state = runner.reference_at(reference, 0.)
    state.update(concentrations=[1., -1.e-30], conductance=0.)
    audit, _ = runner._state_audit([state], reference, config["gates"])
    assert audit["invalid_state_indices"] == [0]
    assert not audit["passed"]


def _prepared(tmp_path):
    runner, config = _runner()
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config))
    output = tmp_path / "registered"
    runner.prepare(output, config_path)
    return runner, config_path, output


def test_source_pin_detects_changed_config_before_execution(tmp_path):
    runner, config_path, output = _prepared(tmp_path)
    config = json.loads(config_path.read_text())
    config["parameters"]["P"] *= 2
    config_path.write_text(json.dumps(config))
    with pytest.raises(ValueError, match="changed|mismatch|Frozen"):
        runner.validate_pins(output)


@pytest.mark.parametrize("tamper", ["config", "fixture"])
def test_embedded_protocol_drift_is_rejected(tmp_path, tamper):
    runner, _, output = _prepared(tmp_path)
    path = output / "protocol.json"
    manifest = json.loads(path.read_text())
    if tamper == "config":
        manifest["config"]["parameters"]["P"] *= 2
    else:
        manifest["fixtures"][0]["dt"] *= 2
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="changed|mismatch|canonical|Frozen|config|fixture"):
        runner.validate_pins(output)


def test_resume_rejects_wrong_checkpoint_protocol_before_workers(tmp_path):
    runner, _, output = _prepared(tmp_path)
    manifest = json.loads((output / "protocol.json").read_text())
    spec = manifest["fixtures"][0]
    (output / "cases").mkdir()
    (output / "cases" / (spec["case_id"] + ".json")).write_text(json.dumps(
        dict(spec=spec, source_protocol_sha256="wrong-protocol")))
    with pytest.raises(ValueError, match="Checkpoint protocol mismatch"):
        runner.run(output, workers=1)
