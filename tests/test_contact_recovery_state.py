"""Restricted passive reconstruction and exact finite grid translations."""
import copy
from dataclasses import asdict
import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from embryo.contact_calibration_setup import advance, make_case


PATH = Path(__file__).resolve().parents[1] / "archive/study-runs/2026-11-07-contact-recovery/state.py"
SPEC = importlib.util.spec_from_file_location("contact_recovery_state_tests", PATH)
state = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(state)


def source_spec(**changes):
    return dict(kind="doublet", preparation="tangent", branch="stronger",
        grid=32, extent=1.12, radius=.2, dt=.001875, adhesion=32., repulsion=3.,
        reference_width=.085, reference_surface_tension=1., interface_width=.0425,
        surface_tension=2., mobility=2., volume_stiffness=12., end=3., interval=.075) | changes


@pytest.fixture
def small_panel(monkeypatch):
    # Explicit test-only production-grid substitution; no runtime bypass flag.
    monkeypatch.setattr(state, "_GRID", 32)
    state._template.cache_clear()
    yield
    state._template.cache_clear()


def prepared(spec=None):
    spec = source_spec() if spec is None else spec
    sim = make_case(spec)
    sim.contact_recovery_spec = spec
    sim.contact_recovery_source = dict(root="unused-unit-test-source", key="source")
    sim.contact_recovery_metadata = {}
    return sim


def write_json(path, data):
    path.write_text(json.dumps(data, allow_nan=False))


def create_source(root, spec=None):
    sim = prepared(spec)
    state._clock(sim, 3.)
    key = "source"
    case = root / "cases" / key
    case.mkdir(parents=True)
    (root / "specs").mkdir()
    spec_path = root / "specs/source.json"
    write_json(spec_path, sim.contact_recovery_spec)
    metadata = dict(spec=sim.contact_recovery_spec, config=asdict(sim.config),
                    setup=sim.compaction_setup, time=sim.time,
                    physical_dt=sim.physical_dt, mobility=sim.interface_mobility)
    for name in ("initial.npz", "endpoint.npz"):
        np.savez_compressed(case / name, phi=sim.phi, phase_carry=sim.phase_carry,
                            target=sim.target, metadata=np.array(json.dumps(metadata)))
    write_json(case / "setup.json", dict(spec=sim.contact_recovery_spec, setup=sim.compaction_setup))
    write_json(case / "history.json", [state.observe(sim)])
    write_json(case / "result.json", dict(complete=True, passed=True,
        saved_sha256={name: state._sha(case / name) for name in
                      ("setup.json", "history.json", "initial.npz", "endpoint.npz")}))
    write_json(root / "protocol.json", dict(jobs=[dict(key=key, spec="specs/source.json")],
        pinned_sha256={str(spec_path): state._sha(spec_path)}))
    write_json(root / "review-execution.json", dict(complete=True, passed=True,
        cases={key: dict(complete=True, worker_passed=True, passed=True)}))
    return sim


def assert_exact(sim, other):
    for name in state._ARRAYS:
        left, right = getattr(sim, name), getattr(other, name)
        assert left.dtype == right.dtype
        assert np.array_equal(left.view(np.uint8), right.view(np.uint8)), name
    for name in ("time", "step_number", "physical_dt", "interface_mobility", "interface_scaled_time"):
        assert getattr(sim, name) == getattr(other, name)


def test_public_validator_rejects_a_nonproduction_grid():
    sim = prepared()
    with pytest.raises(ValueError, match="grid"):
        state.validate_passive(sim)


@pytest.mark.parametrize("preparation", ["tangent", "overlap"])
@pytest.mark.parametrize("dt", [.001875, .0009375])
def test_source_restore_is_exact_and_continues_same_native_path(tmp_path, small_panel, preparation, dt):
    spec = source_spec(preparation=preparation, dt=dt)
    if preparation == "overlap":
        spec["overlap_fraction"] = .25
    original = create_source(tmp_path, spec)
    restored = state.load_source(tmp_path, "source")
    assert_exact(original, restored)
    assert restored.contact_recovery_source["protocol_sha256"] == state._sha(tmp_path / "protocol.json")
    for _ in range(4):
        advance(original)
        advance(restored)
        assert_exact(original, restored)


def test_isolated_source_is_supported_but_not_pair_perturbation(tmp_path, small_panel):
    original = create_source(tmp_path, source_spec(kind="single", preparation="isolated", adhesion=4., branch="isolated"))
    restored = state.load_source(tmp_path, "source")
    assert_exact(original, restored)
    with pytest.raises(ValueError, match="doublet"):
        state.translate_pair(restored, 0)


@pytest.mark.parametrize("mutation", ["artifact", "pin", "audit", "clock", "config"])
def test_source_tampering_or_incomplete_audit_is_rejected(tmp_path, small_panel, mutation):
    create_source(tmp_path)
    case = tmp_path / "cases/source"
    if mutation == "artifact":
        with (case / "endpoint.npz").open("ab") as stream:
            stream.write(b"changed")
    elif mutation == "pin":
        (tmp_path / "specs/source.json").write_text("{}")
    elif mutation == "audit":
        audit = state._read(tmp_path / "review-execution.json")
        audit["passed"] = False
        write_json(tmp_path / "review-execution.json", audit)
    else:
        arrays, metadata = state._load_arrays(case / "endpoint.npz")
        if mutation == "clock":
            metadata["time"] = 2.9
        else:
            metadata["config"]["adhesion"] = 31.
        np.savez_compressed(case / "endpoint.npz", **arrays, metadata=np.array(json.dumps(metadata)))
        result = state._read(case / "result.json")
        result["saved_sha256"]["endpoint.npz"] = state._sha(case / "endpoint.npz")
        write_json(case / "result.json", result)
    with pytest.raises((ValueError, KeyError)):
        state.load_source(tmp_path, "source")


def test_checkpoint_round_trip_and_zero_sham_preserve_continuation(tmp_path, small_panel):
    create_source(tmp_path / "source")
    original = state.load_source(tmp_path / "source", "source")
    for _ in range(3):
        advance(original)
    checkpoint = tmp_path / "checkpoint.npz"
    state.save_checkpoint(checkpoint, original, dict(stage="branch", arbitrary=[1, 2]))
    restored = state.load_checkpoint(checkpoint)
    assert restored.contact_recovery_metadata == dict(stage="branch", arbitrary=[1, 2])
    assert_exact(original, restored)
    record = state.translate_pair(restored, 0)
    assert record["total_delta"] == 0.
    assert record["lost_tail_volumes"] == [0., 0.]
    assert_exact(original, restored)
    for _ in range(5):
        advance(original)
        advance(restored)
        assert_exact(original, restored)


def test_checkpoint_publication_refuses_to_replace_existing_file(tmp_path, small_panel):
    create_source(tmp_path / "source")
    sim = state.load_source(tmp_path / "source", "source")
    checkpoint = tmp_path / "checkpoint.npz"
    state.save_checkpoint(checkpoint, sim, {})
    digest = state._sha(checkpoint)
    with pytest.raises(FileExistsError):
        state.save_checkpoint(checkpoint, sim, dict(changed=True))
    assert state._sha(checkpoint) == digest
    assert not list(tmp_path.glob(".*.tmp"))


@pytest.mark.parametrize("change", ["carry_dtype", "active_feedback", "nonzero_polarity", "random_stream", "event", "clock"])
def test_invalid_hidden_state_cannot_be_saved(tmp_path, small_panel, change):
    sim = prepared()
    if change == "carry_dtype":
        sim.phase_carry = sim.phase_carry.astype(np.float32)
    elif change == "active_feedback":
        sim.config.feedback = True
    elif change == "nonzero_polarity":
        sim.polarity[0, 0] = 1.
    elif change == "random_stream":
        sim.rng.normal()
    elif change == "event":
        sim.divisions[0] = {}
    else:
        sim.time = .1
    with pytest.raises(ValueError):
        state.save_checkpoint(tmp_path / "invalid.npz", sim, {})
    assert not (tmp_path / "invalid.npz").exists()


@pytest.mark.parametrize("direction", [-1, 1])
def test_opposing_shift_preserves_every_retained_phase_and_carry_bit(small_panel, direction):
    sim = prepared()
    old_phi, old_carry = sim.phi.copy(), sim.phase_carry.copy()
    old_clock = sim.time, sim.step_number, sim.interface_scaled_time
    record = state.translate_pair(sim, direction)
    assert record["passed"]
    assert record["total_delta"] == direction * 2. * sim.dx
    assert record["actual_separation_delta"] == pytest.approx(record["total_delta"], abs=2e-15)
    assert max(record["occupancy_volume_relative_errors"]) < 1e-10
    assert max(record["centroid_errors_over_radius"]) < 1e-8
    assert old_clock == (sim.time, sim.step_number, sim.interface_scaled_time)
    for cell, shift in enumerate((-direction, direction)):
        destination = slice(1, None) if shift > 0 else slice(None, -1)
        source = slice(None, -1) if shift > 0 else slice(1, None)
        assert np.array_equal(sim.phi[cell, destination].view(np.uint8), old_phi[cell, source].view(np.uint8))
        assert np.array_equal(sim.phase_carry[cell, destination].view(np.uint8), old_carry[cell, source].view(np.uint8))
        edge = 0 if shift > 0 else -1
        assert not np.any(sim.phi[cell, edge])
        assert not np.any(sim.phase_carry[cell, edge])


def test_failed_translation_does_not_modify_input_arrays(small_panel):
    sim = prepared()
    sim.phi[0, 0, 0, 0] = .8
    before_phi, before_carry = sim.phi.copy(), sim.phase_carry.copy()
    with pytest.raises(FloatingPointError):
        state.translate_pair(sim, 1)
    assert np.array_equal(sim.phi.view(np.uint8), before_phi.view(np.uint8))
    assert np.array_equal(sim.phase_carry.view(np.uint8), before_carry.view(np.uint8))


@pytest.mark.parametrize("direction", [True, .5, 2, "1"])
def test_undeclared_or_boolean_translations_are_rejected(small_panel, direction):
    with pytest.raises(ValueError, match="direction"):
        state.translate_pair(prepared(), direction)


def test_checkpoint_rejects_consumed_rng_metadata_and_wrong_step_number(tmp_path, small_panel):
    create_source(tmp_path / "source")
    sim = state.load_source(tmp_path / "source", "source")
    original = tmp_path / "checkpoint.npz"
    state.save_checkpoint(original, sim, {})
    arrays, metadata = state._load_arrays(original)
    for name in ("step_number", "fixed_state"):
        changed = copy.deepcopy(metadata)
        if name == "step_number":
            changed[name] += 1
        else:
            changed[name]["random_streams"][0]["state"]["state"] += 1
        path = tmp_path / (name + ".npz")
        np.savez_compressed(path, **arrays, metadata=np.array(json.dumps(changed)))
        with pytest.raises(ValueError):
            state.load_checkpoint(path)


def test_template_cache_amortizes_factory_but_shares_no_arrays_or_rngs(tmp_path, small_panel, monkeypatch):
    create_source(tmp_path)
    original_factory = state.make_case
    calls = []
    def counted_factory(spec):
        calls.append(copy.deepcopy(spec))
        return original_factory(spec)
    monkeypatch.setattr(state, "make_case", counted_factory)
    first = state.load_source(tmp_path, "source")
    second = state.load_source(tmp_path, "source")
    assert len(calls) == 1
    assert state._template.cache_info().maxsize == 4
    assert_exact(first, second)
    for name in state._ARRAYS + ("xyz",):
        assert not np.shares_memory(getattr(first, name), getattr(second, name))
    first.phi[0, 0, 0, 0] = .5
    first.xyz[0, 0, 0, 0] = 999.
    first.compaction_setup["centers"][0][0] = 999.
    first.rng.normal()
    third = state.load_source(tmp_path, "source")
    assert len(calls) == 1
    assert_exact(second, third)
    assert np.array_equal(second.xyz, third.xyz)
    assert second.compaction_setup == third.compaction_setup
    assert second.rng.bit_generator.state == third.rng.bit_generator.state


def test_bad_saved_configuration_is_rejected_before_expensive_factory(tmp_path, small_panel, monkeypatch):
    create_source(tmp_path)
    case = tmp_path / "cases/source"
    arrays, metadata = state._load_arrays(case / "endpoint.npz")
    metadata["config"]["steps"] += 1
    np.savez_compressed(case / "endpoint.npz", **arrays, metadata=np.array(json.dumps(metadata)))
    result = state._read(case / "result.json")
    result["saved_sha256"]["endpoint.npz"] = state._sha(case / "endpoint.npz")
    write_json(case / "result.json", result)
    def forbidden_factory(spec):
        raise AssertionError("Invalid metadata must not start the expensive factory")
    monkeypatch.setattr(state, "make_case", forbidden_factory)
    with pytest.raises(ValueError, match="hash-verified source"):
        state.load_source(tmp_path, "source")
