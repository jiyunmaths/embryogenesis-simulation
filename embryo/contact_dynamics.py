"""Two reduced CPU mechanics references; neither is production embryo mechanics.

The original dry-contact event reference uses a deliberately imposed closure.
A signed approach ``x`` evolves by overdamped gradient flow of
``E = k * max(x, 0)**2 / 2 - force * x``.  Positive approach is compliant
indentation; negative approach is a gap.  The imposed dry, nonadhesive active
set excludes intervening medium whenever indentation is positive.  It neither
models film drainage nor infers molecular junction formation.

The area rule ``pi * effective_radius * max(x, 0)`` is a separate imposed
small-indentation proxy.  The linear force law is not Hertz contact and has
not been calibrated to embryonic cortex mechanics.  Passive tracer exchange
uses this area, fixed unequal volumes and no reactions.  Full ligand dynamics
in the production model are unaffected.

``CapDoublet`` instead evolves an actual shared circular interface between two
closed, equal-volume spherical caps by a constrained surface-energy gradient.
This second reference includes volume-conserving shape changes and force
balance, but imposes the cap family and symmetry axis. Its meshes only observe
the analytic geometry: they do not solve free-surface or vertex forces. Contact
nucleation, molecular junctions and experimentally calibrated times are absent.
"""

from __future__ import annotations

import math
from bisect import bisect_left
from numbers import Real

import numpy as np
from scipy.optimize import brentq


PROFILE_ID = "dry-linear-unilateral-contact-events-v1"
_EPS = np.finfo(float).eps
_PARAMETER_KEYS = {
    "k", "mu", "radii", "volumes", "initial_x", "P", "initial_concentrations"
}


def protocol():
    """Return choices fixed independently of any scored trajectory."""
    return {
        "profile_id": PROFILE_ID,
        "mechanics": "x_dot=mu*(force-k*max(x,0))",
        "energy": "k*max(x,0)^2/2-force*x",
        "area": "pi*(r1*r2/(r1+r2))*max(x,0)",
        "closure": "imposed dry nonadhesive unilateral active set",
        "method": "fixed maximum step RK4 on each smooth contact branch; exact gap branch",
        "maximum_mu_k_dt": 0.125,
        "force_changes": "split at supplied force segment endpoints",
        "contact_creation": "exact linear gap root when compression reaches x=0",
        "contact_loss": "Brent root of RK4 contact trial when tension brackets x=0",
        "root_xtol": "8*machine_epsilon*max(abs(t0),abs(t1),interval_length)",
        "root_rtol": "8*machine_epsilon",
        "root_residual_limit": "256*machine_epsilon*max(abs(x_start),abs(force/k))",
        "contact_at_zero": "TRANSITION, exactly zero area; force selects the subsequent branch",
        "boundary_grazing": "same-clock ON/OFF markers allowed, flagged zero_duration; excluded from positive-area episode count",
        "distance_cutoff": None,
        "uncertainty": "declared input interval; not a proved numerical error bound",
        "unresolved_exchange": "raises, including permeability zero",
        "transport": "exact conserved-contrast update from RK4-integrated area exposure",
        "unsupported": ["adhesion", "fluid-film drainage", "molecular junction formation",
                        "closed-cell geometry", "phase-field topology extraction",
                        "extracellular signaling", "division", "developmental calibration"],
    }


def _number(value, name, *, positive=False, nonnegative=False):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a finite real number")
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"{name} must be a finite real number")
    if positive and result <= 0:
        raise ValueError(f"{name} must be positive")
    if nonnegative and result < 0:
        raise ValueError(f"{name} must be nonnegative")
    return result


def _pair(value, name, *, positive=False, nonnegative=False):
    if not isinstance(value, (list, tuple, np.ndarray)) or len(value) != 2:
        raise ValueError(f"{name} requires two numbers")
    return [_number(v, f"{name}[{i}]", positive=positive, nonnegative=nonnegative)
            for i, v in enumerate(value)]


def classify_contact(x, effective_radius, declared_uncertainty=0.0):
    """Classify signed approach without a proximity cutoff.

    An explicitly declared nonzero uncertainty interval that touches or crosses
    zero is UNRESOLVED.  An exact value of zero with no declared uncertainty is
    a known mechanical TRANSITION, not unknown topology.  Away from zero, area
    uses the point estimate; interval metadata does not certify its accuracy.
    """
    x = _number(x, "x")
    radius = _number(effective_radius, "effective_radius", positive=True)
    uncertainty = _number(declared_uncertainty, "declared_uncertainty", nonnegative=True)
    lower, upper = x - uncertainty, x + uncertainty
    if not math.isfinite(lower) or not math.isfinite(upper):
        raise ValueError("declared uncertainty interval must be finite")
    if uncertainty > 0 and lower <= 0 <= upper:
        status, area = "UNRESOLVED", None
    else:
        status = "CONTACT" if x > 0 else "GAP" if x < 0 else "TRANSITION"
        area = math.pi * radius * max(x, 0.0)
        if status == "CONTACT" and (area <= 0 or not math.isfinite(area)):
            raise FloatingPointError("positive contact area cannot be represented at floating precision")
    return {
        "status": status, "area": area, "conductance_over_P": area,
        "x": x, "declared_uncertainty": uncertainty,
        "interval": [lower, upper],
    }


def conductance_from_contact(record, permeability):
    """Convert a resolved area to conductance; unknown never means zero."""
    if not isinstance(record, dict) or record.get("status") not in {
        "CONTACT", "GAP", "TRANSITION"
    }:
        raise ValueError("cannot exchange through unresolved contact")
    area = _number(record.get("area"), "area", nonnegative=True)
    reported = _number(record.get("conductance_over_P"), "conductance_over_P", nonnegative=True)
    if area != reported:
        raise ValueError("inconsistent area and conductance_over_P")
    if record["status"] == "CONTACT" and area <= 0:
        raise ValueError("contact requires strictly positive area")
    if record["status"] != "CONTACT" and area != 0:
        raise ValueError("gap and transition require exactly zero area")
    permeability = _number(permeability, "permeability", nonnegative=True)
    result = permeability * area
    if not math.isfinite(result):
        raise ValueError("conductance must be finite")
    return result


def _energy(x, force, k):
    return 0.5 * k * max(x, 0.0) ** 2 - force * x


def _contact_rk4(x, interval, force, k, mu, area_factor):
    """One smooth-branch RK4 trial, including area and dissipation integrals.

    The linear branch is extended for root bracketing only.  Accepted contact
    intervals stop at its numerically verified root before entering a gap.
    """
    a = mu * (force - k * x)
    x2 = x + interval * a / 2
    b = mu * (force - k * x2)
    x3 = x + interval * b / 2
    c = mu * (force - k * x3)
    x4 = x + interval * c
    d = mu * (force - k * x4)
    end_x = x + interval * (a + 2*b + 2*c + d) / 6
    exposure = area_factor * interval * (x + 2*x2 + 2*x3 + x4) / 6
    dissipation = interval * (a*a + 2*b*b + 2*c*c + d*d) / (6*mu)
    return end_x, exposure, dissipation


def simulate(parameters, segments, dt):
    """Integrate a force-driven contact cycle without reference event times.

    Parameters are ``k, mu, radii[2], volumes[2], initial_x, P`` and
    ``initial_concentrations[2]``.  Each segment has exactly ``end, force``;
    the first begins at zero and ends must increase.  No true contact labels,
    event times, reference areas or other hidden fixture metadata are accepted.

    Returns JSON-compatible states at every accepted piece, event records,
    smooth substeps and diagnostics.  J is integrated area, not conductance;
    permeability enters only the passive-tracer contrast conversion.
    """
    if not isinstance(parameters, dict) or set(parameters) != _PARAMETER_KEYS:
        raise ValueError("parameters must contain exactly the documented physical inputs")
    k = _number(parameters["k"], "k", positive=True)
    mu = _number(parameters["mu"], "mu", positive=True)
    radii = _pair(parameters["radii"], "radii", positive=True)
    volumes = _pair(parameters["volumes"], "volumes", positive=True)
    initial = _pair(parameters["initial_concentrations"], "initial_concentrations", nonnegative=True)
    x = _number(parameters["initial_x"], "initial_x")
    permeability = _number(parameters["P"], "P", nonnegative=True)
    dt = _number(dt, "dt", positive=True)
    if not math.isfinite(mu*k*dt) or mu*k*dt > 0.125 * (1 + 8*_EPS):
        raise ValueError("mu*k*dt must not exceed 0.125")
    if not isinstance(segments, (list, tuple)) or not segments:
        raise ValueError("at least one force segment is required")
    clean_segments, previous = [], 0.0
    for i, segment in enumerate(segments):
        if not isinstance(segment, dict) or set(segment) != {"end", "force"}:
            raise ValueError("each force segment requires exactly end and force")
        end = _number(segment["end"], f"segments[{i}].end", positive=True)
        force = _number(segment["force"], f"segments[{i}].force")
        if end <= previous:
            raise ValueError("force segment endpoints must strictly increase")
        clean_segments.append({"end": end, "force": force})
        previous = end
    radius = radii[0] * radii[1] / (radii[0] + radii[1])
    if radius <= 0 or not math.isfinite(radius):
        raise ValueError("effective radius must be finite and positive")
    area_factor = math.pi * radius
    total_volume = sum(volumes)
    amount0 = volumes[0]*initial[0] + volumes[1]*initial[1]
    contrast0 = initial[0] - initial[1]
    inverse_volume_sum = 1/volumes[0] + 1/volumes[1]
    time, exposure = 0.0, 0.0
    episode_counter = int(x > 0)
    active_episode = episode_counter if x > 0 else None
    events, states, substeps, changes = [], [], [], []
    positive_area_episodes = set()

    def state(force):
        contact = classify_contact(x, radius)
        contrast_loss = -math.expm1(-permeability * exposure * inverse_volume_sum)
        c1 = initial[0] - volumes[1] / total_volume * contrast0 * contrast_loss
        c2 = initial[1] + volumes[0] / total_volume * contrast0 * contrast_loss
        amount = volumes[0]*c1 + volumes[1]*c2
        result = {
            "time": time, "x": x, "J": exposure,
            "area": contact["area"],
            "conductance": conductance_from_contact(contact, permeability),
            "status": contact["status"], "episode_id": active_episode,
            "concentrations": [c1, c2], "amount": amount, "force": force,
            "gap": max(-x, 0.0), "indentation": max(x, 0.0),
            "reaction": k*max(x, 0.0), "energy": _energy(x, force, k),
        }
        if not all(math.isfinite(result[key]) for key in ("x", "J", "area", "conductance", "amount", "energy")):
            raise FloatingPointError("nonfinite accepted contact state")
        return result

    states.append(state(clean_segments[0]["force"]))
    for si, segment in enumerate(clean_segments):
        force, end = segment["force"], segment["end"]
        if si:
            old_force = clean_segments[si-1]["force"]
            changes.append({
                "time": time, "force_before": old_force, "force_after": force,
                "energy_before": _energy(x, old_force, k),
                "energy_after": _energy(x, force, k),
                "external_parameter_work": -(force-old_force)*x,
            })
        if x == 0 and active_episode is not None and force < 0:
            # A load reversal can remove a zero-area contact exactly at a
            # segment boundary.  This is a verified zero, not a proximity
            # rule, and consumes no mechanics interval or tracer exposure.
            events.append({"time": time, "kind": "OFF", "episode_id": active_episode,
                           "root_residual": 0.0, "direction": -1})
            active_episode = None
        while time < end:
            step_end = min(time + dt, end)
            if step_end <= time:
                raise FloatingPointError("time step cannot advance at floating precision")
            piece_count = 0
            while time < step_end:
                piece_count += 1
                if piece_count > 3:
                    raise FloatingPointError("contact event subdivision did not advance")
                h = step_end-time
                x_start, j_start, t_start = x, exposure, time
                event_kind, root_residual = None, None
                if x == 0 and force > 0 and active_episode is None:
                    episode_counter += 1
                    active_episode = episode_counter
                    events.append({"time": time, "kind": "ON", "episode_id": active_episode,
                                   "root_residual": 0.0, "direction": 1})
                branch = "contact" if x > 0 or (x == 0 and force > 0) else "gap"
                if branch == "gap":
                    velocity = mu*force
                    crossing = -x/velocity if x < 0 and velocity > 0 else math.inf
                    if crossing <= h:
                        h = crossing
                        raw_x = x + velocity*h
                        root_scale = max(abs(x), abs(force/k), np.finfo(float).tiny)
                        if abs(raw_x) > 256*_EPS*root_scale:
                            raise FloatingPointError("gap root residual exceeds roundoff bound")
                        x = 0.0
                        root_residual, event_kind = raw_x, "ON"
                        episode_counter += 1
                        active_episode = episode_counter
                    else:
                        x = x + velocity*h
                    increment = 0.0
                    dissipation = mu*force*force*h
                else:
                    trial_x, increment, dissipation = _contact_rk4(x, h, force, k, mu, area_factor)
                    if force < 0 and trial_x <= 0:
                        xtol = 8*_EPS*max(abs(time), abs(time+h), h, np.finfo(float).tiny)
                        h = brentq(lambda tau: _contact_rk4(x_start, tau, force, k, mu, area_factor)[0],
                                   0.0, h, xtol=xtol, rtol=8*_EPS)
                        trial_x, increment, dissipation = _contact_rk4(x_start, h, force, k, mu, area_factor)
                        root_scale = max(abs(x_start), abs(force/k), np.finfo(float).tiny)
                        if abs(trial_x) > 256*_EPS*root_scale:
                            raise FloatingPointError("contact root residual exceeds roundoff bound")
                        root_residual, event_kind, x = trial_x, "OFF", 0.0
                    else:
                        if trial_x < 0:
                            raise FloatingPointError("non-tensile contact trial became negative")
                        x = trial_x
                if h <= 0 or time+h <= time:
                    raise FloatingPointError("contact root cannot be localized at floating precision")
                raw_increment = increment
                increment_scale = area_factor*max(abs(x_start), abs(x), abs(force/k))*h
                if increment < -256*_EPS*max(increment_scale, np.finfo(float).tiny):
                    raise FloatingPointError("negative area exposure increment")
                increment = max(increment, 0.0)
                exposure += increment
                time = step_end if h == step_end-t_start else t_start+h
                event_episode = active_episode
                if branch == "contact" and increment > 0 and active_episode is not None:
                    positive_area_episodes.add(active_episode)
                if event_kind:
                    events.append({"time": time, "kind": event_kind, "episode_id": event_episode,
                                   "root_residual": root_residual,
                                   "direction": 1 if event_kind == "ON" else -1})
                    if event_kind == "OFF":
                        active_episode = None
                energy_start, energy_end = _energy(x_start, force, k), _energy(x, force, k)
                substeps.append({
                    "start": t_start, "end": time, "force": force, "branch": branch,
                    "x_start": x_start, "x_end": x, "J_start": j_start, "J_end": exposure,
                    "raw_exposure_increment": raw_increment, "exposure_increment": increment,
                    "event": event_kind, "root_residual": root_residual,
                    "episode_id": event_episode,
                    "energy_start": energy_start, "energy_end": energy_end,
                    "dissipation_integral": dissipation,
                    "energy_balance_residual": energy_end-energy_start+dissipation,
                })
                states.append(state(force))

    for event in events:
        event["zero_duration"] = event["episode_id"] not in positive_area_episodes
    mass_scale = max(abs(amount0), np.finfo(float).tiny)
    diagnostics = {
        "n_substeps": len(substeps), "n_events": len(events),
        "n_contact_episodes": len(positive_area_episodes),
        "n_episode_identifiers": episode_counter,
        "max_relative_amount_error": max(abs(s["amount"]-amount0)/mass_scale for s in states),
        "minimum_concentration": min(min(s["concentrations"]) for s in states),
        "minimum_raw_exposure_increment": min(s["raw_exposure_increment"] for s in substeps),
        "gap_exposure_increment": sum(s["exposure_increment"] for s in substeps if s["branch"] == "gap"),
        "max_root_residual": max((abs(e["root_residual"]) for e in events), default=0.0),
        "max_abs_energy_balance_residual": max(abs(s["energy_balance_residual"]) for s in substeps),
        "max_energy_increase_on_constant_force_piece": max(0.0, max(s["energy_end"]-s["energy_start"] for s in substeps)),
        "declared_uncertainty_used_in_trajectory": 0.0,
        "numerical_error_bound_certified": False,
    }
    return {
        "protocol": protocol(),
        "parameters": {"k": k, "mu": mu, "radii": radii, "volumes": volumes,
                       "initial_x": float(parameters["initial_x"]), "P": permeability,
                       "initial_concentrations": initial},
        "segments": clean_segments, "dt": dt, "effective_radius": radius,
        "initial_amount": amount0, "states": states, "events": events,
        "substeps": substeps, "force_changes": changes, "diagnostics": diagnostics,
    }


def sample_trajectory(result, times):
    """Evaluate the same smooth-branch numerical flow at requested clocks.

    Reporting clocks do not alter the accepted mechanics steps.  Partial
    contact intervals use RK4 from the stored substep start; partial gap
    intervals use their exact linear flow.  Stored event endpoints alone
    certify an exact TRANSITION.  No time-distance tolerance snaps nearby
    observations onto an event, and no linear interpolation of x/J is used.
    """
    if not isinstance(result, dict) or result.get("protocol", {}).get("profile_id") != PROFILE_ID:
        raise ValueError("a matching contact dynamics result is required")
    if not isinstance(times, (list, tuple, np.ndarray)):
        raise ValueError("times must be a sequence")
    pieces = result["substeps"]
    if not pieces:
        raise ValueError("trajectory has no accepted substeps")
    parameters = result["parameters"]
    k, mu, permeability = parameters["k"], parameters["mu"], parameters["P"]
    volumes = parameters["volumes"]
    total_volume = sum(volumes)
    initial = parameters["initial_concentrations"]
    contrast0 = initial[0]-initial[1]
    inverse_volume_sum = 1/volumes[0] + 1/volumes[1]
    radius = result["effective_radius"]
    endpoints = [piece["end"] for piece in pieces]
    event_by_time = {event["time"]: event for event in result["events"]}
    output = []
    for requested in times:
        t = _number(requested, "sample time", nonnegative=True)
        if t > endpoints[-1]:
            raise ValueError("sample time exceeds trajectory end")
        piece = pieces[bisect_left(endpoints, t)]
        if t == piece["end"]:
            x, exposure = piece["x_end"], piece["J_end"]
        elif t == piece["start"]:
            x, exposure = piece["x_start"], piece["J_start"]
        elif piece["branch"] == "gap":
            x = piece["x_start"] + mu*piece["force"]*(t-piece["start"])
            exposure = piece["J_start"]
        else:
            x, increment, _ = _contact_rk4(piece["x_start"], t-piece["start"],
                                           piece["force"], k, mu, math.pi*radius)
            if x < 0:
                raise FloatingPointError("partial contact flow became negative before stored root")
            exposure = piece["J_start"] + increment
        event = event_by_time.get(t)
        if event:
            # Exact equality to an already verified event, never proximity.
            x = 0.0
        contact = classify_contact(x, radius)
        if x > 0:
            episode = piece["episode_id"]
        elif event and event["kind"] == "ON":
            episode = event["episode_id"]
        else:
            episode = None
        force = result["segments"][-1]["force"]
        for segment in result["segments"]:
            if t < segment["end"]:
                force = segment["force"]
                break
        contrast_loss = -math.expm1(-permeability*exposure*inverse_volume_sum)
        c1 = initial[0] - volumes[1]/total_volume*contrast0*contrast_loss
        c2 = initial[1] + volumes[0]/total_volume*contrast0*contrast_loss
        output.append({
            "time": t, "x": x, "J": exposure, "area": contact["area"],
            "conductance": conductance_from_contact(contact, permeability),
            "status": contact["status"], "episode_id": episode,
            "concentrations": [c1, c2], "amount": volumes[0]*c1+volumes[1]*c2,
            "force": force, "gap": max(-x, 0.0), "indentation": max(x, 0.0),
            "reaction": k*max(x, 0.0), "energy": _energy(x, force, k),
        })
    return output


class CapDoublet:
    """Volume-conserving equal-cell spherical-cap doublet reference.

    Each cell is a spherical cap closed by the same flat circular interface.
    Only its radius ``a`` moves: this is energy-gradient mechanics restricted
    to an analytic cap family, not a free-surface or vertex mechanics solver.
    ``gamma_contact`` is the effective tension of the shared interface and is
    counted once. ``volume`` is the volume of ONE cell. There is no contact
    nucleation law; integrations must begin with a strictly positive radius.
    """

    def __init__(self, volume=4 * math.pi / 3, gamma_medium=1.0,
                 gamma_contact=1.2, mobility=0.05):
        self.volume = _number(volume, "volume", positive=True)
        self.gamma_medium = _number(gamma_medium, "gamma_medium", positive=True)
        self.gamma_contact = _number(gamma_contact, "gamma_contact", positive=True)
        self.mobility = _number(mobility, "mobility", positive=True)
        self.alpha = self.gamma_contact / (2 * self.gamma_medium)
        if not 0 < self.alpha < 1:
            raise ValueError("a finite stable doublet requires 0 < gamma_contact/(2*gamma_medium) < 1")

    def height(self, a):
        """Positive solution of h**3 + 3*a**2*h = 6*volume/pi.

        The hyperbolic expression avoids subtracting nearly equal cube roots.
        Its logarithmic evaluation also avoids an intermediate ``a**-3``.
        Zero is an analytic tangent-sphere limit, not an evolving contact.
        """
        a = _number(a, "a", nonnegative=True)
        if a == 0:
            return (6 * self.volume / math.pi) ** (1 / 3)
        log_argument = math.log(3 * self.volume / math.pi) - 3 * math.log(a)
        inverse_sinh = (log_argument + math.log(2)
                        if log_argument > 350 else math.asinh(math.exp(log_argument)))
        t = inverse_sinh / 3
        if t == 0:
            raise FloatingPointError("cap height cannot be represented for this radius")
        h = math.exp(math.log(a) + t + math.log(-math.expm1(-2 * t)))
        if not math.isfinite(h) or h <= 0:
            raise FloatingPointError("cap height must be representably positive")
        return h

    def geometry(self, a):
        """Analytic readout; free_area is the area of ONE exposed cap."""
        a = _number(a, "a", nonnegative=True)
        h = self.height(a)
        square_sum = a*a + h*h
        if not math.isfinite(square_sum):
            raise FloatingPointError("nonfinite cap geometry")
        contact_area = math.pi * a*a
        free_area = math.pi * square_sum
        radius = square_sum / (2 * h)
        derivative = 2 * math.pi * a * (
            self.gamma_contact + 2 * self.gamma_medium * (a*a - h*h) / square_sum)
        # Equivalent to 2*acos((h*h-a*a)/(h*h+a*a)), without acos roundoff.
        angle = 4 * math.atan2(a, h)
        return {
            "a": a, "h": h, "R": radius, "volume": self.volume,
            "computed_volume": math.pi * h * (h*h + 3*a*a) / 6,
            "free_area": free_area, "total_free_area": 2 * free_area,
            "contact_area": contact_area,
            "energy": 2*self.gamma_medium*free_area + self.gamma_contact*contact_area,
            "dE_da": derivative, "force": -derivative,
            "external_angle": angle, "theta_external": angle,
        }

    def energy(self, a):
        return self.geometry(a)["energy"]

    def energy_derivative(self, a):
        return self.geometry(a)["dE_da"]

    def rhs(self, state):
        """Return [a_dot, integrated-area rate, dissipated-energy rate]."""
        state = np.asarray(state, dtype=float)
        if state.shape != (3,) or not np.all(np.isfinite(state)):
            raise ValueError("state must contain finite a, J and D")
        if state[0] <= 0:
            raise ValueError("positive contact radius required; contact nucleation is unsupported")
        geometry = self.geometry(float(state[0]))
        gradient = geometry["dE_da"]
        return np.array([-self.mobility*gradient, geometry["contact_area"],
                         self.mobility*gradient*gradient])

    def equilibrium(self):
        """Force-balanced cap geometry at the model's prescribed tension ratio."""
        ratio = math.sqrt((1 + self.alpha) / (1 - self.alpha))
        a = (6*self.volume / (math.pi*(ratio**3 + 3*ratio))) ** (1/3)
        return self.geometry(a)

    def integrate(self, initial_a, dt, duration=60.0, sample_interval=0.25):
        """One unclipped RK4 trajectory, retaining every accepted state.

        Reporting clocks must be integer multiples of dt and never restart
        the flow. Every internal stage and accepted radius must stay positive;
        a violating step raises instead of clipping or silently retrying.
        """
        initial_a = _number(initial_a, "initial_a", positive=True)
        dt = _number(dt, "dt", positive=True)
        duration = _number(duration, "duration", positive=True)
        sample_interval = _number(sample_interval, "sample_interval", positive=True)

        def integer_steps(interval, name):
            value = interval/dt
            nearest = round(value)
            if nearest < 1 or abs(value-nearest) > 64*_EPS*max(1, abs(value)):
                raise ValueError(f"{name} must be a positive integer multiple of dt")
            return nearest

        n_steps = integer_steps(duration, "duration")
        sample_steps = integer_steps(sample_interval, "sample_interval")
        if n_steps % sample_steps:
            raise ValueError("duration must be an integer multiple of sample_interval")
        internal_times = np.arange(n_steps + 1, dtype=float)*dt
        internal_states = np.empty((n_steps + 1, 3), dtype=float)
        internal_states[0] = [initial_a, 0, 0]
        energies = np.empty(n_steps + 1, dtype=float)
        energies[0] = self.energy(initial_a)
        minimum_stage_radius = initial_a
        for i in range(n_steps):
            state = internal_states[i]
            k1 = self.rhs(state)
            s2 = state + dt*k1/2
            k2 = self.rhs(s2)
            s3 = state + dt*k2/2
            k3 = self.rhs(s3)
            s4 = state + dt*k3
            k4 = self.rhs(s4)
            accepted = state + dt*(k1 + 2*k2 + 2*k3 + k4)/6
            # Validate the accepted point by the same rule as the RK stages.
            self.rhs(accepted)
            minimum_stage_radius = min(minimum_stage_radius, s2[0], s3[0], s4[0], accepted[0])
            internal_states[i+1] = accepted
            energies[i+1] = self.energy(float(accepted[0]))
            if energies[i+1]-energies[i] > 128*_EPS*max(1, abs(energies[i])):
                raise FloatingPointError("accepted RK4 step increased cap energy; refine dt")
        sample_indices = np.arange(0, n_steps+1, sample_steps, dtype=int)
        sampled_times = internal_times[sample_indices]
        sampled_states = internal_states[sample_indices]
        residual = energies - energies[0] + internal_states[:, 2]
        return {
            "internal_times": internal_times, "internal_states": internal_states,
            "internal_energies": energies, "sample_indices": sample_indices,
            "times": sampled_times, "states": sampled_states,
            "common_times": sampled_times, "common_states": sampled_states,
            "dt": dt, "duration": duration, "sample_interval": sample_interval,
            "diagnostics": {
                "accepted_steps": n_steps, "minimum_stage_radius": float(minimum_stage_radius),
                "max_energy_increase": float(max(0, np.max(np.diff(energies)))),
                "max_abs_energy_balance_residual": float(np.max(np.abs(residual))),
                "radius_clipping_count": 0, "step_retries": 0,
            },
        }

    def closed_meshes(self, a, polar_rings=24, azimuth_segments=64):
        """Closed triangular upper/lower caps with one exact shared disk.

        Meshes are geometry readouts, never inputs to the analytic dynamics.
        Polar rings can extend beyond a hemisphere and retain the overhang.
        Both cell meshes use the same rim coordinates; lower winding reverses
        the upper winding after reflection to keep both normals outward.
        """
        a = _number(a, "a", positive=True)
        for value, name, minimum in ((polar_rings, "polar_rings", 2),
                                     (azimuth_segments, "azimuth_segments", 3)):
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
                raise ValueError(f"{name} must be an integer >= {minimum}")
        g = self.geometry(a)
        h, radius = g["h"], g["R"]
        beta = 2*math.atan2(h, a)
        angles = 2*math.pi*np.arange(azimuth_segments)/azimuth_segments
        cosines, sines = np.cos(angles), np.sin(angles)
        vertices = [[0.0, 0.0, h]]
        for ring in range(1, polar_rings+1):
            if ring == polar_rings:
                rr, zz = a, 0.0
            else:
                psi = beta*ring/polar_rings
                rr, zz = radius*math.sin(psi), h-radius+radius*math.cos(psi)
            vertices.extend(np.column_stack((rr*cosines, rr*sines,
                                             np.full(azimuth_segments, zz))).tolist())
        disk_center = len(vertices)
        vertices.append([0.0, 0.0, 0.0])
        faces = []
        for j in range(azimuth_segments):
            jn = (j+1) % azimuth_segments
            faces.append([0, 1+j, 1+jn])
        for ring in range(polar_rings-1):
            inner, outer = 1+ring*azimuth_segments, 1+(ring+1)*azimuth_segments
            for j in range(azimuth_segments):
                jn = (j+1) % azimuth_segments
                faces.extend(([inner+j, outer+j, outer+jn],
                              [inner+j, outer+jn, inner+jn]))
        rim_start = 1+(polar_rings-1)*azimuth_segments
        for j in range(azimuth_segments):
            faces.append([disk_center, rim_start+(j+1) % azimuth_segments, rim_start+j])
        upper_vertices, upper_faces = np.asarray(vertices), np.asarray(faces, dtype=int)
        lower_vertices = upper_vertices.copy()
        lower_vertices[:, 2] *= -1
        lower_faces = upper_faces[:, ::-1].copy()
        patch_vertices = np.vstack(([0, 0, 0], upper_vertices[rim_start:disk_center]))
        patch_upper = np.asarray([[0, 1+(j+1) % azimuth_segments, 1+j]
                                  for j in range(azimuth_segments)], dtype=int)
        return {
            "cells": [{"vertices": upper_vertices, "faces": upper_faces},
                      {"vertices": lower_vertices, "faces": lower_faces}],
            "shared_patch": {"vertices": patch_vertices, "upper_faces": patch_upper,
                             "lower_faces": patch_upper[:, ::-1].copy()},
            "rim_indices": np.arange(rim_start, disk_center), "geometry": g,
        }

    mesh = closed_meshes
