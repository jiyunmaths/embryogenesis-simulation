"""Frozen, bounded audits of mechanically generated contact geometry.

The historical mode tests a one-coordinate linear nonadhesive compliance
proxy against analytic gap/contact branches. The ``cap_doublet_dynamics``
mode tests force-driven relaxation within an analytic spherical-cap surface
family, with volume-root geometry and adaptive independent ODE references.
Its curved meshes are readouts, not the mechanical degrees of freedom.
Neither mode calibrates production tissue mechanics or executes during prepare.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def utcnow():
    return datetime.now(timezone.utc).isoformat()


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True,
                                   allow_nan=False) + "\n")
    temporary.replace(path)


def _candidate_module():
    """Load the standalone candidate without importing production package init."""
    name = "_frozen_contact_dynamics_candidate"
    fingerprint = sha256(ROOT/"embryo/contact_dynamics.py")
    if name not in sys.modules or getattr(sys.modules[name], "_source_sha256", None) != fingerprint:
        spec = importlib.util.spec_from_file_location(name, ROOT/"embryo/contact_dynamics.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        module._source_sha256 = fingerprint
        sys.modules[name] = module
    return sys.modules[name]


def _parameters(config, protocol):
    result = dict(config["parameters"])
    result.update(protocol.get("parameter_overrides", {}))
    return result


def fixture_specs(config):
    """Canonical core/uncertainty IDs; the candidate does not receive these."""
    if config.get("kind") == "cap_doublet_dynamics":
        return cap_fixture_specs(config)
    result = []
    ids = [str(p["id"]) for p in config["protocols"]]
    if len(ids) != len(set(ids)) or any(not x or "/" in x for x in ids):
        raise ValueError("Protocol IDs must be unique and safe path components")
    for pi, protocol in enumerate(config["protocols"]):
        parameters = _parameters(config, protocol)
        tau = 1 / (float(parameters["mu"]) * float(parameters["k"]))
        for divisor in config["dt_divisors"]:
            divisor = int(divisor)
            if divisor <= 0:
                raise ValueError("Timestep divisor must be positive")
            result.append(dict(case_id=f"core-{protocol['id']}-dt{divisor:03d}",
                               kind="core", protocol_id=protocol["id"],
                               protocol_index=pi, dt_divisor=divisor,
                               dt=tau/divisor))
    for ui, control in enumerate(config["unknown_controls"]):
        result.append(dict(case_id=f"unknown-{control['id']}", kind="unknown",
                           control_index=ui))
    if len({s["case_id"] for s in result}) != len(result):
        raise ValueError("Fixture IDs must be unique")
    return result


def _branch_flow(x, duration, force, k, mu, branch):
    """Exact reference flow and integral of positive approach on one branch."""
    if duration < 0:
        raise ValueError("Reference duration cannot be negative")
    if branch == "GAP":
        return x + mu*force*duration, 0.0
    rate, equilibrium = mu*k, force/k
    lost = -math.expm1(-rate*duration)
    end = x + (equilibrium-x)*lost
    integral = equilibrium*duration + (x-equilibrium)*lost/rate
    # The analytic nonnegative integral can have roundoff at a short onset.
    if integral < 0 and abs(integral) < 1e-14*max(1., abs(x*duration)):
        integral = 0.0
    return end, integral


def _crossing_delay(x, force, k, mu, branch):
    if branch == "GAP" and force > 0 and x < 0:
        return -x/(mu*force)
    if branch == "CONTACT" and force < 0 and x > 0:
        return math.log1p(k*x/(-force))/(mu*k)
    return None


def reference_trajectory(parameters, segments):
    """Analytic, event-resolved reference, with no candidate mechanics calls."""
    k, mu = float(parameters["k"]), float(parameters["mu"])
    radii = [float(v) for v in parameters["radii"]]
    if k <= 0 or mu <= 0 or len(radii) != 2 or min(radii) <= 0:
        raise ValueError("Reference needs positive stiffness, mobility and two radii")
    rstar = radii[0]*radii[1]/sum(radii)
    coefficient = math.pi*rstar
    x = float(parameters["initial_x"])
    initial_x = x
    now, exposure, episode_count = 0., 0., int(x > 0)
    episode = 1 if x > 0 else None
    pieces, events = [], []
    for segment in segments:
        end, force = float(segment["end"]), float(segment["force"])
        if not math.isfinite(end) or end <= now or not math.isfinite(force):
            raise ValueError("Reference force segments must have finite increasing ends")
        if x == 0 and episode is not None and force < 0:
            events.append(dict(time=now, kind="OFF", direction=-1,
                               episode_id=episode, root_residual=0.))
            episode = None
        while now < end:
            branch = "CONTACT" if x > 0 or (x == 0 and force > 0) else "GAP"
            # A zero-duration onset can arise when a force jump acts on x=0.
            if x == 0 and force > 0 and episode is None:
                episode_count += 1
                episode = episode_count
                events.append(dict(time=now, kind="ON", direction=1,
                                   episode_id=episode, root_residual=0.))
            crossing = _crossing_delay(x, force, k, mu, branch)
            duration = end-now
            crossing_here = crossing is not None and crossing <= duration
            if crossing_here:
                duration = crossing
            x_end, positive_integral = _branch_flow(x, duration, force, k, mu, branch)
            exposure_end = exposure + coefficient*positive_integral
            stop = now+duration
            if crossing_here:
                x_end = 0.
            pieces.append(dict(start=now, end=stop, force=force, branch=branch,
                               x_start=x, x_end=x_end, J_start=exposure,
                               J_end=exposure_end, episode_id=episode))
            now, x, exposure = stop, x_end, exposure_end
            if crossing_here:
                if branch == "GAP":
                    episode_count += 1
                    episode = episode_count
                    events.append(dict(time=now, kind="ON", direction=1,
                                       episode_id=episode, root_residual=0.))
                else:
                    events.append(dict(time=now, kind="OFF", direction=-1,
                                       episode_id=episode, root_residual=0.))
                    episode = None
            if not crossing_here:
                now = end
    scale = max(abs(initial_x), *(abs(float(s["force"]))/k for s in segments))
    if scale == 0:
        raise ValueError("This registered panel needs a positive approach normalization")
    return dict(parameters=parameters, pieces=pieces, events=events,
                initial_x=initial_x, initial_J=0., final_time=now,
                effective_radius=rstar, area_coefficient=coefficient,
                scales=dict(approach=scale, time=1/(mu*k),
                            exposure=exposure),
                initial_contact_episode=1 if initial_x > 0 else None)


def reference_at(reference, when):
    """Sample exact branch reference at any registered observation time."""
    when = float(when)
    if when < 0 or when > reference["final_time"]+1e-13:
        raise ValueError("Reference sample outside observation interval")
    p = reference["parameters"]
    if when == 0:
        x, exposure = reference["initial_x"], 0.
    else:
        piece = next((piece for piece in reference["pieces"]
                      if piece["start"] <= when <= piece["end"]+1e-15), None)
        if piece is None:
            raise ValueError("Reference pieces do not cover the observation")
        duration = min(when-piece["start"], piece["end"]-piece["start"])
        x, integral = _branch_flow(piece["x_start"], duration, piece["force"],
                                   float(p["k"]), float(p["mu"]), piece["branch"])
        exposure = piece["J_start"]+reference["area_coefficient"]*integral
        # Resolve the mathematically exact event node without a proximity rule.
        if any(when == event["time"] for event in reference["events"]):
            x = 0.
    volumes = np.asarray(p["volumes"], dtype=float)
    initial = np.asarray(p["initial_concentrations"], dtype=float)
    mean = float(volumes @ initial/volumes.sum())
    contrast = float(initial[0]-initial[1])*math.exp(
        -float(p["P"])*exposure*float(np.sum(1/volumes)))
    concentrations = np.array([mean+volumes[1]/volumes.sum()*contrast,
                               mean-volumes[0]/volumes.sum()*contrast])
    active_episode = reference["initial_contact_episode"]
    for event in reference["events"]:
        if event["time"] <= when:
            active_episode = event["episode_id"] if event["kind"] == "ON" else None
    return dict(time=when, x=float(x), J=float(exposure),
                area=reference["area_coefficient"]*max(float(x), 0.),
                status="CONTACT" if x > 0 else "GAP" if x < 0 else "TRANSITION",
                episode_id=active_episode,
                concentrations=concentrations.tolist(),
                amount=float(volumes @ concentrations))


def _max_or_zero(values):
    return float(max(values, default=0.))


def _direction(value):
    if value in (1, "+1", "increasing"):
        return 1
    if value in (-1, "-1", "decreasing"):
        return -1
    return None


def _state_audit(states, reference, gates):
    """Compare observations and independently close passive exchange by expm."""
    p = reference["parameters"]
    volumes = np.asarray(p["volumes"], dtype=float)
    initial = np.asarray(p["initial_concentrations"], dtype=float)
    initial_amount = float(volumes @ initial)
    normalizer = reference["scales"]["approach"]
    jnormalizer = reference["scales"]["exposure"]
    event_bound = gates["normalized_event_time"]*reference["scales"]["time"]
    errors = dict(normalized_state=[], exposure_absolute=[], concentration_absolute=[],
                  relative_amount=[], expm_absolute=[], area_absolute=[])
    status_errors, invalid, refs = [], [], []
    for index, state in enumerate(states):
        when, x, exposure = float(state["time"]), float(state["x"]), float(state["J"])
        area = float(state["area"])
        concentrations = np.asarray(state["concentrations"], dtype=float)
        values = [when, x, exposure, area, *concentrations.tolist()]
        if len(concentrations) != 2 or not all(math.isfinite(v) for v in values):
            raise ValueError("Candidate state must contain finite two-compartment data")
        truth = reference_at(reference, when)
        refs.append(truth)
        errors["normalized_state"].append(abs(x-truth["x"])/normalizer)
        errors["exposure_absolute"].append(abs(exposure-truth["J"]))
        errors["concentration_absolute"].append(float(np.max(np.abs(concentrations-truth["concentrations"]))))
        errors["relative_amount"].append(abs(float(volumes @ concentrations)-initial_amount)/abs(initial_amount))
        errors["area_absolute"].append(abs(area-reference["area_coefficient"]*max(x, 0.)))
        integrated_generator = float(p["P"])*exposure*np.array([
            [-1/volumes[0], 1/volumes[0]], [1/volumes[1], -1/volumes[1]]])
        matrix_concentrations = expm(integrated_generator) @ initial
        errors["expm_absolute"].append(float(np.max(np.abs(concentrations-matrix_concentrations))))
        expected_status = "CONTACT" if x > 0 else "GAP" if x < 0 else "TRANSITION"
        if state["status"] != expected_status:
            status_errors.append(dict(index=index, reason="status disagrees with mechanical state"))
        near_event = any(abs(when-event["time"]) <= event_bound for event in reference["events"])
        if not near_event and state["status"] != truth["status"]:
            status_errors.append(dict(index=index, reason="status disagrees with exact branch"))
        if not near_event and state.get("episode_id") != truth["episode_id"]:
            status_errors.append(dict(index=index, reason="wrong active episode"))
        if area < 0 or exposure < -1e-15 or np.min(concentrations) < 0:
            invalid.append(index)
        if x > 0 and area <= 0:
            invalid.append(index)
        if x <= 0 and (area != 0 or float(state["conductance"]) != 0):
            invalid.append(index)
        if abs(float(state["conductance"])-float(p["P"])*area) > 1e-14:
            invalid.append(index)
        if "amount" in state and abs(float(state["amount"])-float(volumes @ concentrations)) > gates["relative_amount"]*abs(initial_amount):
            invalid.append(index)
    metrics = {key: _max_or_zero(value) for key, value in errors.items()}
    metrics["relative_exposure"] = (metrics["exposure_absolute"]/jnormalizer
                                     if jnormalizer > 0 else metrics["exposure_absolute"])
    metrics["status_errors"] = status_errors
    metrics["invalid_state_indices"] = sorted(set(invalid))
    metrics["count"] = len(states)
    metrics["passed"] = bool(states and not status_errors and not invalid and
        metrics["normalized_state"] <= gates["normalized_state"] and
        metrics["relative_exposure"] <= gates["relative_exposure"] and
        metrics["concentration_absolute"] <= gates["concentration_absolute"] and
        metrics["relative_amount"] <= gates["relative_amount"] and
        metrics["expm_absolute"] <= gates["expm_absolute"] and
        metrics["area_absolute"] <= 1e-12)
    return metrics, refs


def _mechanical_audit(candidate, reference, gates):
    p = reference["parameters"]
    expected, events = reference["events"], candidate["events"]
    identities_ok = len(expected) == len(events)
    errors = []
    for truth, measured in zip(expected, events):
        identities_ok &= (truth["kind"] == measured["kind"] and
                          truth["episode_id"] == measured["episode_id"] and
                          truth["direction"] == _direction(measured.get("direction")))
        errors.append(abs(float(measured["time"])-truth["time"])/reference["scales"]["time"])
    root_errors = [abs(float(e["root_residual"]))/reference["scales"]["approach"] for e in events]
    substeps = candidate["substeps"]
    energy_increases, continuity_errors, j_increases, gap_violations = [], [], [], []
    last_end, last_x, last_j = 0., float(p["initial_x"]), 0.
    for index, substep in enumerate(substeps):
        start, end = float(substep["start"]), float(substep["end"])
        force = float(substep["force"])
        xs, xe = float(substep["x_start"]), float(substep["x_end"])
        js, je = float(substep["J_start"]), float(substep["J_end"])
        continuity_errors.append(max(abs(start-last_end)/reference["scales"]["time"],
                                     abs(xs-last_x)/reference["scales"]["approach"], abs(js-last_j)))
        if end <= start:
            continuity_errors.append(math.inf)
        es = .5*float(p["k"])*max(xs, 0.)**2-force*xs
        ee = .5*float(p["k"])*max(xe, 0.)**2-force*xe
        energy_increases.append(max(ee-es, 0.))
        j_increases.append(max(js-je, 0.))
        if substep["branch"].lower() == "gap" and (
                je != js or float(substep["exposure_increment"]) != 0.):
            gap_violations.append(index)
        last_end, last_x, last_j = end, xe, je
    coverage_error = abs(last_end-reference["final_time"])/reference["scales"]["time"]
    maximum_event = _max_or_zero(errors)
    maximum_root = _max_or_zero(root_errors)
    maximum_energy = _max_or_zero(energy_increases)
    energy_scale = float(p["k"])*reference["scales"]["approach"]**2
    normalized_energy = maximum_energy/energy_scale
    maximum_continuity = _max_or_zero(continuity_errors)
    maximum_j_decrease = _max_or_zero(j_increases)
    passed = bool(identities_ok and substeps and
        maximum_event <= gates["normalized_event_time"] and
        maximum_root <= gates["normalized_state"] and
        normalized_energy <= gates["energy_slack"] and not gap_violations and
        maximum_continuity <= 1e-12 and coverage_error <= 1e-12 and
        maximum_j_decrease <= 1e-14)
    return dict(passed=passed, expected_events=expected, measured_events=events,
                event_identities_passed=bool(identities_ok),
                normalized_event_time=maximum_event, normalized_root_residual=maximum_root,
                maximum_energy_increase_within_force_pieces=maximum_energy,
                maximum_normalized_energy_increase_within_force_pieces=normalized_energy,
                energy_normalization=energy_scale,
                gap_exposure_exactly_zero=not gap_violations,
                gap_exposure_violations=gap_violations,
                maximum_continuity_error=maximum_continuity,
                normalized_coverage_error=coverage_error,
                maximum_exposure_decrease=maximum_j_decrease)


def audit_core(candidate, reference, common, config, spec):
    """Recheck saved candidate observations; stored pass flags are not evidence."""
    gates, parameters = config["gates"], reference["parameters"]
    segments = config["protocols"][spec["protocol_index"]]["segments"]
    clocks = np.linspace(0, reference["final_time"], int(config["common_clock_points"]))
    observed_times = [float(s["time"]) for s in candidate["states"]]
    common_times = np.asarray([float(s["time"]) for s in common])
    clock_ok = (len(common) == len(clocks) and np.array_equal(common_times, clocks) and
                bool(observed_times) and observed_times[0] == 0. and
                abs(observed_times[-1]-reference["final_time"]) <= 1e-14 and
                all(b > a for a, b in zip(observed_times, observed_times[1:])))
    observed_audit, observed_reference = _state_audit(candidate["states"], reference, gates)
    common_audit, common_reference = _state_audit(common, reference, gates)
    mechanical = _mechanical_audit(candidate, reference, gates)
    all_states = candidate["states"]+common
    no_exchange = all(float(s["J"]) == 0. and float(s["area"]) == 0. and
                      s["concentrations"] == parameters["initial_concentrations"]
                      for s in all_states) if reference["scales"]["exposure"] == 0 else True
    pzero = (all(s["concentrations"] == parameters["initial_concentrations"]
                 for s in all_states) if float(parameters["P"]) == 0 else True)
    zero_release_ok = (not any(e["kind"] == "OFF" for e in candidate["events"]) and
                       all(float(s["x"]) > 0 for s in all_states
                           if float(s["time"]) > float(segments[0]["end"]))) if spec["protocol_id"] == "zero_release" else True
    audit = dict(passed=bool(clock_ok and observed_audit["passed"] and common_audit["passed"] and
                           mechanical["passed"] and no_exchange and pzero and zero_release_ok),
                 clocks_passed=bool(clock_ok), observed=observed_audit,
                 common_clocks=common_audit, mechanical=mechanical,
                 no_exchange_control_passed=bool(no_exchange),
                 zero_permeability_control_passed=bool(pzero),
                 zero_release_no_spurious_detachment=bool(zero_release_ok))
    return audit, observed_reference, common_reference


def evaluate_fixture(spec, config):
    """Execute one frozen fixture; exceptions never count as abstention/pass."""
    started = time.monotonic()
    record = dict(spec=spec, candidate=None, reference=None, audit=None,
                  operational_error=None)
    try:
        if spec["kind"] == "unknown":
            module = _candidate_module()
            control = config["unknown_controls"][spec["control_index"]]
            radii = config["parameters"]["radii"]
            rstar = float(radii[0])*float(radii[1])/sum(radii)
            measured = module.classify_contact(float(control["x_est"]), rstar,
                                              declared_uncertainty=float(control["error_bound"]))
            rejects = []
            for permeability in (0., float(config["parameters"]["P"])):
                try:
                    module.conductance_from_contact(measured, permeability)
                except (ValueError, TypeError):
                    rejects.append(True)
                else:
                    rejects.append(False)
            record["candidate"] = measured
            record["audit"] = dict(passed=bool(measured.get("status") == "UNRESOLVED" and
                measured.get("area") is None and measured.get("conductance_over_P") is None and all(rejects)),
                unresolved_exchange_rejected=rejects, permeability_values=[0., config["parameters"]["P"]])
        else:
            module = _candidate_module()
            protocol = config["protocols"][spec["protocol_index"]]
            parameters = _parameters(config, protocol)
            segments = protocol["segments"]
            candidate = module.simulate(parameters, segments, float(spec["dt"]))
            reference = reference_trajectory(parameters, segments)
            clocks = np.linspace(0, reference["final_time"], int(config["common_clock_points"]))
            common = module.sample_trajectory(candidate, clocks.tolist())
            if isinstance(common, dict):
                common = common["states"]
            audit, observed_reference, common_reference = audit_core(
                candidate, reference, common, config, spec)
            record.update(candidate=candidate,
                          reference=dict(trajectory=reference, observed=observed_reference,
                                         common_clocks=common_reference),
                          common_clock_states=common,
                          audit=audit)
    except Exception as exc:
        record["operational_error"] = f"{type(exc).__name__}: {exc}"
    record["wall_seconds"] = time.monotonic()-started
    return record


def summarize(records, config):
    expected = fixture_specs(config)
    by_id = {s["case_id"]: s for s in expected}
    complete = bool(len(records) == len(expected) and
                    {r["spec"]["case_id"] for r in records} == set(by_id) and
                    all(r["spec"] == by_id[r["spec"]["case_id"]] for r in records))
    checked, rows = [], []
    for record in records:
        row = dict(case_id=record["spec"]["case_id"], kind=record["spec"]["kind"],
                   passed=False, operational_error=record.get("operational_error"))
        reevaluated = dict(record)
        if not row["operational_error"]:
            try:
                spec = record["spec"]
                if spec["kind"] == "core":
                    protocol = config["protocols"][spec["protocol_index"]]
                    reference = reference_trajectory(_parameters(config, protocol), protocol["segments"])
                    reevaluated["audit"] = audit_core(record["candidate"], reference,
                        record["common_clock_states"], config, spec)[0]
                    row["passed"] = bool(reevaluated["audit"]["passed"])
                else:
                    measured, audit = record["candidate"], record.get("audit") or {}
                    row["passed"] = bool(measured.get("status") == "UNRESOLVED" and
                        measured.get("area") is None and measured.get("conductance_over_P") is None and
                        audit.get("unresolved_exchange_rejected") == [True, True])
            except Exception as exc:
                row["operational_error"] = f"{type(exc).__name__}: {exc}"
        checked.append(reevaluated)
        rows.append(row)
    core = [r for r in checked if r["spec"]["kind"] == "core"]
    unknown = [r for r in checked if r["spec"]["kind"] == "unknown"]
    refinement = []
    for protocol in config["protocols"]:
        group = sorted([r for r in core if r["spec"]["protocol_id"] == protocol["id"]],
                       key=lambda r: r["spec"]["dt_divisor"])
        checks = []
        for section, metric in (("common_clocks", "normalized_state"),
                                ("common_clocks", "relative_exposure"),
                                ("common_clocks", "concentration_absolute"),
                                ("mechanical", "normalized_event_time")):
            values = [((r.get("audit") or {}).get(section) or {}).get(metric) for r in group]
            valid = len(values) == len(config["dt_divisors"]) and all(
                isinstance(v, (float, int)) and math.isfinite(v) for v in values)
            monotonic = bool(valid and all(b <= a+config["gates"]["refinement_slack"]
                                          for a, b in zip(values, values[1:])))
            checks.append(dict(section=section, metric=metric, errors=values, passed=monotonic))
        refinement.append(dict(protocol_id=protocol["id"], checks=checks,
                               passed=all(c["passed"] for c in checks)))
    success = bool(complete and all(r["passed"] for r in rows+refinement))
    return dict(complete=complete, total=len(records), expected_total=len(expected),
                core_total=len(core), core_passed=sum(r["passed"] for r in rows if r["kind"] == "core"),
                unknown_total=len(unknown), unknown_passed=sum(r["passed"] for r in rows if r["kind"] == "unknown"),
                operational_errors=sum(bool(r.get("operational_error")) for r in rows),
                case_checks=rows, refinement_checks=refinement,
                reduced_mechanical_contact_passed=success,
                curved_contact_reconstruction_qualified=False,
                molecular_junction_formation_qualified=False,
                phase_field_material_topology_qualified=False,
                experimental_mechanics_calibrated=False,
                developmental_promotion_allowed=False)



# The cap-doublet branch is deliberately isolated from the historical unilateral
# proxy above.  Its references use scalar volume roots, not candidate geometry.
CAP_KIND = "cap_doublet_dynamics"
CAP_GEOMETRY_COLUMNS = ["h", "R", "volume", "free_area", "contact_area",
                        "energy", "force", "external_angle"]
CAP_GATES = {"volume_relative", "energy_step_relative", "end_force_normalized",
    "young_angle_absolute", "equilibrium_area_relative", "candidate_a_absolute",
    "candidate_J_scaled", "candidate_concentration_absolute", "amount_relative",
    "energy_balance_relative", "source_a_absolute", "source_J_scaled",
    "source_D_scaled", "refinement_slack", "mesh_coarse_relative", "mesh_fine_relative"}


def cap_fixture_specs(config):
    p = config["parameters"]
    if set(config["gates"]) != CAP_GATES or not all(
            math.isfinite(float(v)) and float(v) > 0 for v in config["gates"].values()):
        raise ValueError("Cap numerical gates must be complete, positive and finite")
    if config["reference"]["methods"] != ["Radau", "BDF"]:
        raise ValueError("Exactly the registered Radau and BDF source references are required")
    if len(config["mesh_levels"]) != 2 or any(
            set(level) != {"polar", "azimuth"} or any(
                isinstance(v, bool) or not isinstance(v, int) or v < 3 for v in level.values())
            for level in config["mesh_levels"]):
        raise ValueError("Exactly two valid triangular cap mesh levels are required")
    required = {"reference_radius", "volume", "gamma_contact", "mobility", "P",
                "initial_concentrations"}
    if set(p) != required:
        raise ValueError("Cap parameters must match the registered physical inputs")
    scalar = [float(p[k]) for k in required-{"initial_concentrations"}]
    if not all(math.isfinite(x) and x > 0 for x in scalar):
        raise ValueError("Cap physical inputs must be positive and finite")
    if len(p["initial_concentrations"]) != 2 or not all(
            math.isfinite(float(x)) and float(x) >= 0 for x in p["initial_concentrations"]):
        raise ValueError("Two nonnegative tracer concentrations are required")
    duration, interval = float(config["duration"]), float(config["sample_interval"])
    if duration <= 0 or interval <= 0 or not math.isclose(duration/interval, round(duration/interval)):
        raise ValueError("Cap duration must contain an integer number of sample intervals")
    result = []
    for gi, gamma in enumerate(config["gamma_medium"]):
        gamma = float(gamma)
        if not math.isfinite(gamma) or gamma <= 0 or not 0 < float(p["gamma_contact"])/(2*gamma) < 1:
            raise ValueError("Cap doublet requires 0 < gamma_contact/(2 gamma_medium) < 1")
        for ai, initial in enumerate(config["initial_contact_radii"]):
            if not math.isfinite(float(initial)) or float(initial) <= 0:
                raise ValueError("Initial contact radius must be positive")
            for di, dt in enumerate(config["timesteps"]):
                dt = float(dt)
                if dt <= 0 or not math.isclose(interval/dt, round(interval/dt)):
                    raise ValueError("Each timestep must divide the sample interval")
                result.append(dict(case_id=f"gm{gi:02d}-a{ai:02d}-dt{di:02d}",
                    physical_id=f"gm{gi:02d}-a{ai:02d}", kind=CAP_KIND,
                    gamma_medium=gamma, initial_a=float(initial), dt=dt,
                    gamma_index=gi, initial_index=ai, timestep_index=di))
    finest = min(float(dt) for dt in config["timesteps"])
    if any(not math.isclose(float(dt)/finest, round(float(dt)/finest)) for dt in config["timesteps"]):
        raise ValueError("Cap timesteps must nest on the finest reference observation grid")
    physical_count = len(config["gamma_medium"])*len(config["initial_contact_radii"])
    expected_budget = dict(paths=len(result), source_reference_paths=2*physical_count,
        audit_reference_paths=physical_count, mesh_states=2*physical_count, mesh_levels=2,
        developmental_histories=0, experimental_datasets=0, parameter_fits=0)
    if config["budget"] != expected_budget:
        raise ValueError("Cap execution budget must match its literal bounded panel")
    if not result or len({r["case_id"] for r in result}) != len(result):
        raise ValueError("Cap panel must contain unique fixtures")
    if len(set(config["timesteps"])) != len(config["timesteps"]):
        raise ValueError("Repeated cap timesteps would duplicate paths")
    return result


def cap_reference_geometry(a, volume, gamma_medium, gamma_contact):
    """Independent scalar volume solve and literal spherical-cap identities."""
    a, volume = float(a), float(volume)
    if a <= 0 or volume <= 0:
        raise ValueError("Independent cap geometry requires positive a and V")
    h = brentq(lambda x: x*x*x+3*a*a*x-6*volume/math.pi,
               0., np.cbrt(6*volume/math.pi), xtol=5e-15, rtol=1e-14)
    hp = -2*a*h/(h*h+a*a)
    radius = (h*h+a*a)/(2*h)
    free, contact = math.pi*(h*h+a*a), math.pi*a*a
    energy = 2*gamma_medium*free+gamma_contact*contact
    derivative = 4*gamma_medium*math.pi*(h*hp+a)+2*gamma_contact*math.pi*a
    angle = 2*math.acos((h*h-a*a)/(h*h+a*a))
    actual_volume = math.pi*h*(h*h+3*a*a)/6
    return np.array([h, radius, actual_volume, free, contact, energy, -derivative, angle])


def cap_reference_target(parameters, gamma):
    alpha = float(parameters["gamma_contact"])/(2*float(gamma))
    radius = (3*float(parameters["volume"])/(math.pi*(2+3*alpha-alpha**3)))**(1/3)
    return dict(alpha=alpha, R=radius, a=radius*math.sqrt(1-alpha*alpha),
                h=radius*(1+alpha), external_angle=2*math.acos(alpha),
                contact_area=math.pi*radius*radius*(1-alpha*alpha))


def cap_reference_path(config, spec, method, times):
    """One independent adaptive solve; no candidate model calls or root tuning."""
    p, gamma = config["parameters"], float(spec["gamma_medium"])
    volume, cc, mobility = float(p["volume"]), float(p["gamma_contact"]), float(p["mobility"])
    def rhs(t, state):
        geometry = cap_reference_geometry(state[0], volume, gamma, cc)
        force, area = geometry[6], geometry[4]
        return [mobility*force, area, mobility*force*force]
    tolerances = config["reference"]
    solution = solve_ivp(rhs, [0., float(config["duration"])], [spec["initial_a"], 0., 0.],
        method=method, rtol=float(tolerances["rtol"]), atol=float(tolerances["atol"]),
        max_step=float(tolerances["max_step"]), t_eval=np.asarray(times), dense_output=False)
    if not solution.success or len(solution.t) != len(times):
        raise RuntimeError(f"{method} cap reference failed: {solution.message}")
    return solution.y.T, dict(method=method, nfev=int(solution.nfev), njev=int(solution.njev),
        nlu=int(solution.nlu), success=bool(solution.success), message=solution.message)


def cap_tracer(exposure, volume, permeability, initial):
    """Equal-volume passive exchange, evaluated without another integration."""
    exposure = np.asarray(exposure, dtype=float)
    initial = np.asarray(initial, dtype=float)
    if permeability == 0:
        return np.broadcast_to(initial, exposure.shape+(2,)).copy()
    mean = float(initial.mean())
    contrast = float(initial[0]-initial[1])*np.exp(-2*float(permeability)*exposure/float(volume))
    return np.stack([mean+contrast/2, mean-contrast/2], axis=-1)


def cap_audit_path(arrays, reference, config, spec):
    """Recompute all gates from saved arrays and separately constructed targets."""
    p, gates = config["parameters"], config["gates"]
    t, y = arrays["internal_times"], arrays["internal_states"]
    common_t, common_y = arrays["times"], arrays["states"]
    volume, r0, duration = float(p["volume"]), float(p["reference_radius"]), float(config["duration"])
    jscale = r0*r0*duration
    geometry = np.asarray([cap_reference_geometry(a, volume, spec["gamma_medium"],
                            p["gamma_contact"]) for a in y[:, 0]])
    energy0 = float(geometry[0, 5])
    expected_times = np.arange(round(duration/spec["dt"])+1, dtype=float)*spec["dt"]
    sample_stride = round(config["sample_interval"]/spec["dt"])
    expected_common = expected_times[::sample_stride]
    clocks = (np.array_equal(t, expected_times) and np.array_equal(common_t, expected_common) and
              y.shape == (len(t), 3) and common_y.shape == (len(common_t), 3))
    sampled_indices = np.rint(common_t/spec["dt"]).astype(int)
    clocks = clocks and np.array_equal(common_y, y[sampled_indices])
    candidate_geometry = arrays["geometry"]
    candidate_geometry_error = float(np.max(np.abs(candidate_geometry-geometry)/
                                  np.maximum(1., np.abs(geometry))))
    target = cap_reference_target(p, spec["gamma_medium"])
    tracer = cap_tracer(y[:, 1], volume, p["P"], p["initial_concentrations"])
    zero_tracer = cap_tracer(y[:, 1], volume, 0., p["initial_concentrations"])
    reference_tracer = cap_tracer(reference[:, 1], volume, p["P"], p["initial_concentrations"])
    amount0 = volume*sum(p["initial_concentrations"])
    metrics = dict(
        volume_relative=float(np.max(np.abs(candidate_geometry[:, 2]/volume-1))),
        energy_step_relative=float(max(0., np.max(np.diff(candidate_geometry[:, 5])))/energy0),
        end_force_normalized=abs(float(candidate_geometry[-1, 6]))/(2*math.pi*spec["gamma_medium"]*r0),
        young_angle_absolute=abs(float(candidate_geometry[-1, 7])-target["external_angle"]),
        equilibrium_area_relative=abs(float(candidate_geometry[-1, 4])/target["contact_area"]-1),
        candidate_a_absolute=float(np.max(np.abs(y[:, 0]-reference[:, 0])))/r0,
        candidate_J_scaled=float(np.max(np.abs(y[:, 1]-reference[:, 1])))/jscale,
        candidate_concentration_absolute=float(np.max(np.abs(tracer-reference_tracer))),
        amount_relative=float(np.max(np.abs(volume*np.sum(arrays["concentrations"], axis=1)-amount0)))/abs(amount0),
        energy_balance_relative=float(np.max(np.abs(candidate_geometry[:, 5]-energy0+y[:, 2])))/energy0,
        candidate_geometry_relative=candidate_geometry_error,
        tracer_formula_absolute=float(np.max(np.abs(arrays["concentrations"]-tracer))),
        maximum_exposure_decrease=float(max(0., -np.min(np.diff(y[:, 1])))),
        maximum_dissipation_decrease=float(max(0., -np.min(np.diff(y[:, 2])))))
    required_metrics = [key for key in gates if key in metrics]
    checks = {key: bool(math.isfinite(metrics[key]) and metrics[key] <= float(gates[key]))
              for key in required_metrics}
    checks.update(clocks=bool(clocks),
        initial_state_exact=bool(np.array_equal(y[0], [spec["initial_a"], 0., 0.])),
        finite=bool(all(np.all(np.isfinite(v)) for v in arrays.values())),
        positive_radius=bool(np.all(y[:, 0] > 0)),
        candidate_geometry=bool(candidate_geometry_error <= 1e-12),
        tracer_formula=bool(metrics["tracer_formula_absolute"] <= 1e-15),
        zero_permeability_exact=bool(np.array_equal(arrays["zero_permeability_concentrations"], zero_tracer)),
        exposure_nondecreasing=bool(metrics["maximum_exposure_decrease"] <= 1e-14),
        dissipation_nondecreasing=bool(metrics["maximum_dissipation_decrease"] <= 1e-14))
    return dict(passed=all(checks.values()), metrics=metrics, checks=checks, target=target)


def cap_mesh_statistics(vertices, faces):
    vertices, faces = np.asarray(vertices, dtype=float), np.asarray(faces, dtype=int)
    triangles = vertices[faces]
    crosses = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    area = float(np.linalg.norm(crosses, axis=1).sum()/2)
    volume = float(np.einsum("ij,ij->i", triangles[:, 0], np.cross(triangles[:, 1], triangles[:, 2])).sum()/6)
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
    sorted_edges = np.sort(edges, axis=1)
    _, inverse, counts = np.unique(sorted_edges, axis=0, return_inverse=True, return_counts=True)
    signs = np.where(edges[:, 0] < edges[:, 1], 1, -1)
    winding = np.bincount(inverse, weights=signs)
    euler = len(vertices)-len(counts)+len(faces)
    area_vector_residual = float(np.linalg.norm(crosses.sum(axis=0))/max(1., 2*area))
    closed = bool(np.all(counts == 2) and np.all(winding == 0) and euler == 2
                  and area_vector_residual <= 1e-12)
    return dict(area=area, signed_volume=volume, closed_oriented=closed,
                euler_characteristic=int(euler), area_vector_residual=area_vector_residual,
                edge_count=int(len(counts)), face_count=int(len(faces)), vertex_count=int(len(vertices)))


def cap_mesh_audit(mesh, geometry, config, level_index):
    expected_area = float(geometry[3]+geometry[4])
    volume = float(config["parameters"]["volume"])
    stats = [cap_mesh_statistics(cell["vertices"], cell["faces"]) for cell in mesh["cells"]]
    area_error = max(abs(s["area"]/expected_area-1) for s in stats)
    volume_error = max(abs(s["signed_volume"]/volume-1) for s in stats)
    patch = mesh["shared_patch"]
    upper, lower = np.asarray(patch["upper_faces"]), np.asarray(patch["lower_faces"])
    vertices = np.asarray(patch["vertices"])
    uptri, lotri = vertices[upper], vertices[lower]
    un = np.cross(uptri[:, 1]-uptri[:, 0], uptri[:, 2]-uptri[:, 0])
    ln = np.cross(lotri[:, 1]-lotri[:, 0], lotri[:, 2]-lotri[:, 0])
    opposite = bool(np.array_equal(np.sort(upper, axis=1), np.sort(lower, axis=1)) and
                    np.all(np.einsum("ij,ij->i", un, ln) < 0))
    def canonical_triangles(triangles):
        return sorted(tuple(sorted(map(tuple, triangle))) for triangle in triangles)
    included = True
    for cell, patch_triangles in zip(mesh["cells"], (uptri, lotri)):
        cell_triangles = np.asarray(cell["vertices"])[np.asarray(cell["faces"])]
        planar = cell_triangles[np.all(cell_triangles[:, :, 2] == 0., axis=1)]
        included = included and canonical_triangles(planar) == canonical_triangles(patch_triangles)
    disk_area = float(np.linalg.norm(un, axis=1).sum()/2)
    disk_error = abs(disk_area/geometry[4]-1)
    limit = config["gates"]["mesh_coarse_relative" if level_index == 0 else "mesh_fine_relative"]
    return dict(passed=bool(len(stats) == 2 and all(s["closed_oriented"] and s["signed_volume"] > 0 for s in stats)
                and opposite and included and max(area_error, volume_error, disk_error) <= limit),
        cells=stats, area_relative=area_error, volume_relative=volume_error,
        disk_area_relative=disk_error, opposite_shared_patch=opposite,
        patch_in_both_closed_boundaries=bool(included))


def _cap_sources(config_path, config):
    return [Path(__file__).resolve(), ROOT/"embryo/contact_dynamics.py",
            ROOT/"tests/test_cap_doublet.py", ROOT/"tests/test_cap_doublet_workflow.py", Path(config_path).resolve(),
            Path(config["design_path"]).resolve()]


def cap_prepare(output, config_path):
    output, config_path = Path(output), Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    specs = cap_fixture_specs(config)
    sources = _cap_sources(config_path, config)
    pins = [dict(path=str(path), sha256=sha256(path)) for path in sources]
    output.mkdir(parents=True, exist_ok=False)
    manifest = dict(created_utc=utcnow(), config=config, config_path=str(config_path),
        fixtures=specs, pins=pins, scope="Force-driven analytic spherical-cap surface family; meshed readout only.",
        developmental_promotion_allowed=False)
    write_json(output/"protocol.json", manifest)
    write_json(output/"progress.json", dict(state="prepared", completed=0, total=len(specs), updated_utc=utcnow()))
    return manifest


def cap_validate_pins(output):
    manifest = json.loads((Path(output)/"protocol.json").read_text())
    config, config_path = manifest["config"], Path(manifest["config_path"])
    for pin in manifest["pins"]:
        if sha256(pin["path"]) != pin["sha256"]:
            raise ValueError(f"Frozen source changed: {pin['path']}")
    if {pin["path"] for pin in manifest["pins"]} != {str(p) for p in _cap_sources(config_path, config)}:
        raise ValueError("Frozen cap source manifest is incomplete or changed")
    if config != json.loads(config_path.read_text()) or manifest["fixtures"] != cap_fixture_specs(config):
        raise ValueError("Frozen cap configuration or fixtures changed")
    return manifest


def cap_run(output, workers=1):
    """Execute each bounded path once; no resume or repeated reference solves."""
    output = Path(output)
    manifest = cap_validate_pins(output)
    if any((output/name).exists() for name in ("started.json", "references.npz", "cases", "review.json")):
        raise FileExistsError("Cap panel is one-shot; an existing execution cannot be overwritten or resumed")
    config, specs = manifest["config"], manifest["fixtures"]
    protocol_sha = sha256(output/"protocol.json")
    with (output/"started.json").open("x") as marker:
        json.dump(dict(started_utc=utcnow(), source_protocol_sha256=protocol_sha), marker)
        marker.write("\n")
    started = time.monotonic()
    cases = output/"cases"
    cases.mkdir()
    module = _candidate_module()
    p = config["parameters"]
    finest = min(config["timesteps"])
    fine_times = np.arange(round(config["duration"]/finest)+1, dtype=float)*finest
    physical = {}
    for spec in specs:
        physical.setdefault(spec["physical_id"], spec)
    reference_arrays = {"times": fine_times}
    reference_metadata = {}
    reference_checks = []
    for physical_id, spec in physical.items():
        metadata = {}
        for method in config["reference"]["methods"]:
            values, info = cap_reference_path(config, spec, method, fine_times)
            reference_arrays[f"{physical_id}__{method}"] = values
            metadata[method] = info
        radau = reference_arrays[f"{physical_id}__Radau"]
        bdf = reference_arrays[f"{physical_id}__BDF"]
        geometry0 = cap_reference_geometry(spec["initial_a"], p["volume"], spec["gamma_medium"], p["gamma_contact"])
        errors = dict(source_a_absolute=float(np.max(abs(radau[:, 0]-bdf[:, 0])))/p["reference_radius"],
            source_J_scaled=float(np.max(abs(radau[:, 1]-bdf[:, 1])))/(p["reference_radius"]**2*config["duration"]),
            source_D_scaled=float(np.max(abs(radau[:, 2]-bdf[:, 2])))/geometry0[5])
        reference_checks.append(dict(physical_id=physical_id, metrics=errors,
            passed=all(value <= config["gates"][key] for key, value in errors.items())))
        reference_metadata[physical_id] = metadata
    np.savez_compressed(output/"references.npz", **reference_arrays)
    write_json(output/"references.json", dict(source_protocol_sha256=protocol_sha,
        integrations=sum(len(m) for m in reference_metadata.values()), cases=reference_metadata,
        geometry_columns=CAP_GEOMETRY_COLUMNS, external_angle_units="radians",
        state_columns=["a", "J", "D"], checks=reference_checks))
    records, mesh_arrays, mesh_reviews = [], {}, []
    for spec in specs:
        model = module.CapDoublet(volume=p["volume"], gamma_medium=spec["gamma_medium"],
            gamma_contact=p["gamma_contact"], mobility=p["mobility"])
        candidate = model.integrate(spec["initial_a"], spec["dt"], config["duration"], config["sample_interval"])
        times = np.asarray(candidate["internal_times"])
        states = np.asarray(candidate["internal_states"])
        geometry = np.asarray([[model.geometry(a)["computed_volume" if key == "volume" else key]
                                for key in CAP_GEOMETRY_COLUMNS] for a in states[:, 0]])
        arrays = dict(internal_times=times, internal_states=states,
            times=np.asarray(candidate["times"]), states=np.asarray(candidate["states"]), geometry=geometry,
            concentrations=cap_tracer(states[:, 1], p["volume"], p["P"], p["initial_concentrations"]),
            zero_permeability_concentrations=cap_tracer(states[:, 1], p["volume"], 0., p["initial_concentrations"]))
        fine_indices = np.rint(times/finest).astype(int)
        reference = reference_arrays[f"{spec['physical_id']}__Radau"][fine_indices]
        audit = cap_audit_path(arrays, reference, config, spec)
        np.savez_compressed(cases/(spec["case_id"]+".npz"), **arrays)
        record = dict(spec=spec, source_protocol_sha256=protocol_sha, audit=audit,
            candidate_diagnostics=candidate["diagnostics"], arrays_sha256=sha256(cases/(spec["case_id"]+".npz")))
        write_json(cases/(spec["case_id"]+".json"), record)
        records.append(record)
        if spec["dt"] == finest:
            for state_name, a in (("initial", float(states[0, 0])), ("final", float(states[-1, 0]))):
                state_reviews = []
                analytic = cap_reference_geometry(a, p["volume"], spec["gamma_medium"], p["gamma_contact"])
                for li, level in enumerate(config["mesh_levels"]):
                    mesh = model.closed_meshes(a, polar_rings=level["polar"], azimuth_segments=level["azimuth"])
                    prefix = f"{spec['physical_id']}__{state_name}__level{li}"
                    for ci, cell in enumerate(mesh["cells"]):
                        for key in ("vertices", "faces"):
                            mesh_arrays[f"{prefix}__cell{ci}_{key}"] = np.asarray(cell[key])
                    for key in ("vertices", "upper_faces", "lower_faces"):
                        mesh_arrays[f"{prefix}__patch_{key}"] = np.asarray(mesh["shared_patch"][key])
                    state_reviews.append(cap_mesh_audit(mesh, analytic, config, li))
                nonincrease = all(state_reviews[1][key] <= state_reviews[0][key]+config["gates"]["refinement_slack"]
                    for key in ("area_relative", "volume_relative", "disk_area_relative"))
                mesh_reviews.append(dict(physical_id=spec["physical_id"], state=state_name, a=a,
                    levels=state_reviews, refinement_passed=bool(nonincrease),
                    passed=bool(nonincrease and all(row["passed"] for row in state_reviews))))
        write_json(output/"progress.json", dict(state="running", completed=len(records), total=len(specs),
            source_protocol_sha256=protocol_sha, run_wall_seconds=time.monotonic()-started, updated_utc=utcnow()))
    np.savez_compressed(output/"meshes.npz", **mesh_arrays)
    refinement = []
    for physical_id in physical:
        group = sorted([r for r in records if r["spec"]["physical_id"] == physical_id],
                       key=lambda r: -r["spec"]["dt"])
        checks = []
        for key in ("candidate_a_absolute", "candidate_J_scaled", "candidate_concentration_absolute", "energy_balance_relative"):
            errors = [r["audit"]["metrics"][key] for r in group]
            checks.append(dict(metric=key, errors=errors, passed=all(
                b <= a+config["gates"]["refinement_slack"] for a, b in zip(errors, errors[1:]))))
        refinement.append(dict(physical_id=physical_id, checks=checks, passed=all(c["passed"] for c in checks)))
    cap_validate_pins(output)
    if sha256(output/"protocol.json") != protocol_sha:
        raise ValueError("Frozen cap protocol changed during execution")
    success = all(r["audit"]["passed"] for r in records) and all(r["passed"] for r in reference_checks+mesh_reviews+refinement)
    summary = dict(complete=len(records) == len(specs), total=len(records), expected_total=len(specs),
        source_reference_paths=len(physical)*len(config["reference"]["methods"]),
        candidate_paths=len(records), mesh_states=len(mesh_reviews), mesh_levels=len(config["mesh_levels"]),
        case_checks=[dict(case_id=r["spec"]["case_id"], **r["audit"]) for r in records],
        reference_checks=reference_checks, refinement_checks=refinement, mesh_checks=mesh_reviews,
        force_driven_cap_doublet_passed=bool(success), reduced_mechanical_contact_passed=bool(success),
        free_shape_mechanics_qualified=False, curved_rearrangement_qualified=False,
        experimental_mechanics_calibrated=False, developmental_promotion_allowed=False)
    review = dict(source_protocol_sha256=protocol_sha, source_pins=manifest["pins"], reviewed_utc=utcnow(), summary=summary)
    write_json(output/"review.json", review)
    write_json(output/"progress.json", dict(state="complete", completed=len(records), total=len(specs),
        passed=bool(success), run_wall_seconds=time.monotonic()-started, source_protocol_sha256=protocol_sha, updated_utc=utcnow()))
    return review


def prepare(output, config_path):
    """Freeze inputs/code before executing any candidate panel path."""
    output, config_path = Path(output), Path(config_path).resolve()
    config = json.loads(config_path.read_text())
    if config.get("kind") == CAP_KIND:
        return cap_prepare(output, config_path)
    specs = fixture_specs(config)
    sources = [Path(__file__).resolve(), ROOT/"embryo/contact_dynamics.py",
               ROOT/"docs/contact_dynamics.md", config_path]
    pins = [dict(path=str(path), sha256=sha256(path)) for path in sources]
    output.mkdir(parents=True, exist_ok=False)
    manifest = dict(created_utc=utcnow(), config=config, config_path=str(config_path),
                    fixtures=specs, pins=pins,
                    candidate_protocol=_candidate_module().protocol(),
                    scope="Linear unilateral, nonadhesive compliance proxy; mechanically generated dry-contact active set and passive exchange only.",
                    developmental_promotion_allowed=False)
    write_json(output/"protocol.json", manifest)
    write_json(output/"progress.json", dict(state="prepared", completed=0, total=len(specs), updated_utc=utcnow()))
    return manifest


def validate_pins(output):
    manifest = json.loads((Path(output)/"protocol.json").read_text())
    if manifest["config"].get("kind") == CAP_KIND:
        return cap_validate_pins(output)
    for pin in manifest["pins"]:
        if sha256(pin["path"]) != pin["sha256"]:
            raise ValueError(f"Frozen source changed: {pin['path']}")
    config_path = Path(manifest["config_path"])
    expected_sources = {str(Path(__file__).resolve()), str(ROOT/"embryo/contact_dynamics.py"),
                        str(ROOT/"docs/contact_dynamics.md"),
                        str(config_path)}
    if {pin["path"] for pin in manifest["pins"]} != expected_sources:
        raise ValueError("Frozen source manifest is incomplete or changed")
    if manifest["config"] != json.loads(config_path.read_text()):
        raise ValueError("Frozen configuration differs from its pinned source")
    if manifest["fixtures"] != fixture_specs(manifest["config"]):
        raise ValueError("Frozen fixture definitions differ from their canonical configuration")
    return manifest


def run(output, workers=4):
    output = Path(output)
    manifest = validate_pins(output)
    if manifest["config"].get("kind") == CAP_KIND:
        return cap_run(output, workers)
    protocol_sha = sha256(output/"protocol.json")
    config, specs = manifest["config"], manifest["fixtures"]
    cases = output/"cases"
    cases.mkdir(exist_ok=True)
    records, pending = [], []
    for spec in specs:
        checkpoint = cases/(spec["case_id"]+".json")
        if checkpoint.exists():
            saved = json.loads(checkpoint.read_text())
            if saved.get("source_protocol_sha256") != protocol_sha or saved["spec"] != spec:
                raise ValueError(f"Checkpoint protocol mismatch: {checkpoint}")
            records.append(saved)
        else:
            pending.append(spec)
    started = time.monotonic()
    def progress(state):
        write_json(output/"progress.json", dict(state=state, completed=len(records), total=len(specs),
            workers=workers, operational_errors=sum(bool(r.get("operational_error")) for r in records),
            run_wall_seconds=time.monotonic()-started, source_protocol_sha256=protocol_sha, updated_utc=utcnow()))
    progress("running")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(evaluate_fixture, spec, config): spec for spec in pending}
        for future in as_completed(futures):
            spec = futures[future]
            try:
                record = future.result()
            except Exception as exc:
                record = dict(spec=spec, candidate=None, reference=None, audit=None,
                              operational_error=f"{type(exc).__name__}: {exc}", wall_seconds=None)
            record["source_protocol_sha256"] = protocol_sha
            write_json(cases/(spec["case_id"]+".json"), record)
            records.append(record)
            progress("running")
    records.sort(key=lambda r: r["spec"]["case_id"])
    review = dict(source_protocol_sha256=protocol_sha, source_pins=manifest["pins"],
                  reviewed_utc=utcnow(), summary=summarize(records, config))
    write_json(output/"review.json", review)
    progress("complete")
    return review


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    command = sub.add_parser("prepare")
    command.add_argument("--config", type=Path, required=True)
    command.add_argument("--output", type=Path, required=True)
    command = sub.add_parser("run")
    command.add_argument("--output", type=Path, required=True)
    command.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if args.command == "prepare":
        result = prepare(args.output, args.config)
        print(json.dumps(dict(state="prepared", total=len(result["fixtures"]))))
    else:
        if args.workers < 1:
            parser.error("workers must be positive")
        result = run(args.output, args.workers)
        print(json.dumps({key: result["summary"][key] for key in
                          ("complete", "reduced_mechanical_contact_passed", "developmental_promotion_allowed")}))


if __name__ == "__main__":
    main()
