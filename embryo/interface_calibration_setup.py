"""Volume-matched isolated cells for a controlled interface-width calibration.

Keep planar surface tension gamma*epsilon*sqrt(2)/6 constant and scale the
whole native mechanical force by mobility m=epsilon_0/epsilon. Thus m*epsilon
and gamma*epsilon are fixed, preserving the leading sharp-interface pressure
and curvature time scales. This is a design control, not a claim that these
finite-width fields have reached the sharp-interface limit.

``Config.dt`` is the update coefficient m*physical_dt. Use this module's
``advance`` so reported time advances by physical_dt, not Config.dt. The
reference force, coefficients, carry arithmetic and mechanical_step itself
remain unchanged.
"""
from dataclasses import asdict
import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from .compaction_benchmark import energy_parts
from .development_reference import ReferenceDevelopment
from .mechanical_calibration_setup import axial_contour_geometry
from .model import Config, occupancy


SCHEMA = "isolated-interface-calibration-setup-v1"
REFERENCE_WIDTH = .085
REFERENCE_SURFACE_TENSION = 1.
PLANAR_PROFILE_INTEGRAL = math.sqrt(2) / 6
VOLUME_RELATIVE_TOLERANCE = 1e-9


class _IsolatedReferenceDevelopment(ReferenceDevelopment):
    def _cycle(self):
        return np.inf


def _positive(spec, name, default=None):
    value = spec.get(name, default)
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be finite and positive")
    try:
        result = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{name} must be finite and positive") from error
    if not np.isfinite(result) or result <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return result


def _declared(spec, name, expected):
    if name in spec:
        value = _positive(spec, name)
        if not math.isclose(value, expected, rel_tol=1e-12, abs_tol=0.):
            raise ValueError(f"Interface calibration requires {name}={expected}")


def make_case(spec):
    """Prepare an isolated cell without chemistry, polarity or random draws.

    Required keys are ``radius``, ``interface_width`` and physical ``dt``.
    Gamma and whole-force mobility both equal .085/interface_width. Optional
    explicit declarations of either must agree with that prospective control.
    The target occupancy volume is solved on the actual cell-centered grid.
    """
    if not isinstance(spec, dict):
        raise ValueError("A case specification dictionary is required")
    if spec.get("kind", "single") != "single" or spec.get("preparation", "isolated") != "isolated":
        raise ValueError("Interface calibration prepares isolated single cells only")
    width = _positive(spec, "interface_width")
    radius = _positive(spec, "radius")
    physical_dt = _positive(spec, "dt")
    extent = _positive(spec, "extent", 1.12)
    if radius >= extent:
        raise ValueError("Equivalent radius must fit inside the domain")
    _declared(spec, "reference_width", REFERENCE_WIDTH)
    _declared(spec, "reference_surface_tension", REFERENCE_SURFACE_TENSION)
    gamma = REFERENCE_SURFACE_TENSION * REFERENCE_WIDTH / width
    mobility = REFERENCE_WIDTH / width
    _declared(spec, "surface_tension", gamma)
    _declared(spec, "mobility", mobility)
    _declared(spec, "interface_mobility", mobility)
    grid = spec.get("grid", 120)
    seed = spec.get("seed", 120306)
    for name, value in (("grid", grid), ("seed", seed)):
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
            raise ValueError(f"{name} must be an integer")
    fixed = dict(adhesion=4., repulsion=3., volume_stiffness=12., feedback=False,
                 signaling=False, differentiation=False, polarity_enabled=False,
                 polarity_tension=0., fate_tension=0., fate_adhesion=0.,
                 signal_partition_noise=0.)
    for name, expected in fixed.items():
        if name in spec and spec[name] != expected:
            raise ValueError(f"Isolated calibration fixes {name}={expected}")
    config = Config(grid=int(grid), extent=extent, dt=mobility * physical_dt,
                    interface_width=width, surface_tension=gamma,
                    seed=int(seed), max_cells=1, **fixed)
    config.validate()
    sim = _IsolatedReferenceDevelopment(config)
    distance = np.sqrt(np.sum(sim.xyz ** 2, axis=0))
    wanted = 4 * np.pi * radius ** 3 / 3

    def volume(level):
        phase = expit(np.sqrt(2) * (level - distance) / width)
        return float(occupancy(phase).sum() * sim.dx ** 3)

    low, high = -16 * width, radius
    if volume(low) >= wanted or volume(high) <= wanted:
        raise ValueError("Requested occupancy volume cannot be bracketed")
    contour = float(brentq(lambda value: volume(value) - wanted,
                          low, high, xtol=1e-12))
    if contour <= 0:
        raise ValueError("Requested cell has no positive phi=.5 contour radius")
    effective = expit(np.sqrt(2) * (contour - distance) / width)[None]
    sim.phi = effective.astype(np.float32)
    sim.phase_carry = effective - sim.phi.astype(float)
    effective = sim.phi.astype(float) + sim.phase_carry
    initialized_volume = float(occupancy(effective).sum() * sim.dx ** 3)
    volume_error = abs(initialized_volume / wanted - 1)
    if volume_error > VOLUME_RELATIVE_TOLERANCE:
        raise ValueError("Initialized occupancy volume exceeds the registered tolerance")
    geometry = axial_contour_geometry(effective, sim.dx, extent)
    if not geometry["resolved"]:
        raise ValueError(geometry["reason"])
    sim.target = np.array([wanted])
    sim.initial_volume = wanted
    sim.ids = np.array([0])
    sim.parents = np.array([-1])
    sim.next_id = 1
    sim.activator = np.ones(1)
    sim.inhibitor = np.ones(1)
    sim.chemical_correction = np.zeros((2, 1))
    sim.fate = np.zeros(1)
    sim.polarity = np.zeros((1, 3))
    sim.due = np.array([np.inf])
    sim.last_contact = np.zeros((1, 1))
    sim.last_exposure = np.ones(1)
    sim.lineage = [dict(id=0, parent=-1, birth=0., division=None)]
    sim.physical_dt = physical_dt
    sim.interface_mobility = mobility
    sim.interface_scaled_time = 0.
    sigma = gamma * width * PLANAR_PROFILE_INTEGRAL
    reference_sigma = REFERENCE_SURFACE_TENSION * REFERENCE_WIDTH * PLANAR_PROFILE_INTEGRAL
    declared_end = _positive(spec, "end") if "end" in spec else None
    setup = dict(schema=SCHEMA, kind="single", preparation="isolated",
        equivalent_radius=radius, interface_width=width, epsilon_over_radius=width / radius,
        reference_width=REFERENCE_WIDTH, reference_surface_tension=REFERENCE_SURFACE_TENSION,
        surface_tension=gamma, mobility=mobility, physical_dt=physical_dt,
        mechanical_dt=config.dt,
        mechanical_update="Unchanged native mechanical_step with Config.dt=mobility*physical_dt",
        clock="Reported time advances by physical_dt; use interface_calibration_setup.advance",
        scaled_time=dict(expression="mobility * surface_tension * physical_time",
            rate=mobility * gamma, initial=0., declared_end_time=declared_end,
            declared_end_value=None if declared_end is None else mobility * gamma * declared_end),
        planar_sigma=sigma, reference_planar_sigma=reference_sigma,
        planar_sigma_relative_error=abs(sigma / reference_sigma - 1),
        planar_sigma_formula="surface_tension * interface_width * sqrt(2) / 6",
        planar_profile_integral=PLANAR_PROFILE_INTEGRAL,
        initial_contour_radius=contour, centers=[[0., 0., 0.]],
        initial_center_separation=None, initial_isocontour_gap=None,
        axial_contour_geometry=geometry, no_random_draws=True,
        requested_target_volume=wanted, initialized_volumes=[initialized_volume],
        initialized_volume_relative_error=volume_error,
        initial_energy=energy_parts(effective, sim.target, config),
        tolerances=dict(volume_relative=VOLUME_RELATIVE_TOLERANCE, root_absolute=1e-12,
                        coefficient_relative=1e-12), mechanical_config=asdict(config))
    sim.compaction_setup = setup
    sim.interface_calibration_setup = setup
    return sim


def advance(sim):
    """Apply the native update coefficient and advance the physical clock once."""
    physical_dt = getattr(sim, "physical_dt", None)
    mobility = getattr(sim, "interface_mobility", None)
    if (physical_dt is None or mobility is None or
            not np.isfinite([physical_dt, mobility]).all() or min(physical_dt, mobility) <= 0 or
            not math.isclose(sim.config.dt, mobility * physical_dt, rel_tol=1e-14, abs_tol=0.)):
        raise ValueError("A consistently prepared interface-calibration state is required")
    sim.mechanical_step()
    sim.step_number += 1
    sim.time = sim.step_number * physical_dt
    sim.interface_scaled_time = mobility * sim.config.surface_tension * sim.time
    if not np.isfinite(sim.phi).all() or not np.isfinite(sim.phase_carry).all():
        raise FloatingPointError("Nonfinite interface-calibration phase/carry")
