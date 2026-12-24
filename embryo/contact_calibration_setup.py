"""Thin-interface passive contact calibration with declared pair coefficients.

The preparation solves each discrete occupancy volume and the actual axial
phi=.5 gap. Gamma=2 and whole-force mobility=2 preserve gamma*epsilon and
mobility*epsilon relative to the .085, gamma=mobility=1 reference. Only the
declared pair adhesion and repulsion vary. No experimental contact-angle law
or fitted coefficient relation is imposed.

Config.dt is mobility*physical_dt. Use this module's advance, which calls the
unchanged reference mechanical_step and advances the physical clock separately.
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


SCHEMA = "thin-passive-contact-calibration-setup-v1"
REFERENCE_WIDTH = .085
INTERFACE_WIDTH = .0425
SURFACE_TENSION = REFERENCE_WIDTH / INTERFACE_WIDTH
MOBILITY = REFERENCE_WIDTH / INTERFACE_WIDTH
OVERLAP_FRACTION = .25
VOLUME_RELATIVE_TOLERANCE = 1e-9
GAP_ABSOLUTE_TOLERANCE = 1e-10


class _ContactReferenceDevelopment(ReferenceDevelopment):
    def _cycle(self):
        return np.inf


def _number(spec, name, default=None, *, positive=True):
    value = spec.get(name, default)
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be finite and {'positive' if positive else 'nonnegative'}")
    try:
        value = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"Invalid {name}") from error
    if not np.isfinite(value) or (value <= 0 if positive else value < 0):
        raise ValueError(f"{name} must be finite and {'positive' if positive else 'nonnegative'}")
    return value


def _fixed(spec, name, expected):
    if name in spec and not math.isclose(_number(spec, name), expected, rel_tol=1e-12, abs_tol=0.):
        raise ValueError(f"Thin contact calibration fixes {name}={expected}")


def make_case(spec):
    """Prepare a passive isolated control, tangent doublet or overlapping doublet.

    Doublet adhesion and repulsion may be any finite nonnegative values; the
    prospective protocol, rather than this constructor, bounds its parameter
    panel. Isolated controls retain adhesion=4 and repulsion=3. Overlap is the
    measured axial gap -.25*occupancy_equivalent_radius, not an analytic-radius
    assumption. Every preparation consumes zero random draws.
    """
    if not isinstance(spec, dict):
        raise ValueError("A case specification dictionary is required")
    kind = spec.get("kind", "doublet")
    if kind not in ("single", "doublet"):
        raise ValueError("kind must be single or doublet")
    preparation = spec.get("preparation", "isolated" if kind == "single" else "tangent")
    if preparation not in (("isolated",) if kind == "single" else ("tangent", "overlap")):
        raise ValueError("Invalid passive contact preparation")
    for name, value in (("reference_width", REFERENCE_WIDTH), ("reference_surface_tension", 1.),
                        ("interface_width", INTERFACE_WIDTH), ("surface_tension", SURFACE_TENSION),
                        ("mobility", MOBILITY), ("interface_mobility", MOBILITY)):
        _fixed(spec, name, value)
    if "overlap_fraction" in spec:
        if preparation != "overlap":
            raise ValueError("overlap_fraction is only valid for an overlap preparation")
        _fixed(spec, "overlap_fraction", OVERLAP_FRACTION)
    radius = _number(spec, "radius", .2)
    extent = _number(spec, "extent", 1.12)
    physical_dt = _number(spec, "dt")
    adhesion = _number(spec, "adhesion", 4., positive=False)
    repulsion = _number(spec, "repulsion", 3., positive=False)
    if kind == "single" and (adhesion != 4. or repulsion != 3.):
        raise ValueError("Isolated controls require adhesion=4 and repulsion=3")
    if radius >= extent:
        raise ValueError("Equivalent radius must fit inside the domain")
    grid, seed = spec.get("grid", 120), spec.get("seed", 120306)
    for name, value in (("grid", grid), ("seed", seed)):
        if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
            raise ValueError(f"{name} must be an integer")
    fixed = dict(volume_stiffness=12., feedback=False, signaling=False, differentiation=False,
                 polarity_enabled=False, polarity_tension=0., fate_tension=0.,
                 fate_adhesion=0., signal_partition_noise=0.)
    for name, expected in fixed.items():
        if name in spec and spec[name] != expected:
            raise ValueError(f"Passive contact calibration fixes {name}={expected}")
    count = 1 if kind == "single" else 2
    config = Config(grid=int(grid), extent=extent, dt=MOBILITY * physical_dt,
                    interface_width=INTERFACE_WIDTH, surface_tension=SURFACE_TENSION,
                    adhesion=adhesion, repulsion=repulsion, max_cells=count,
                    seed=int(seed), **fixed)
    config.validate()
    sim = _ContactReferenceDevelopment(config)
    wanted = 4 * np.pi * radius ** 3 / 3

    def matched_field(separation):
        center = np.array([-separation / 2, 0., 0.])
        distance = np.sqrt(np.sum((sim.xyz - center[:, None, None, None]) ** 2, axis=0))
        def volume(level):
            phase = expit(np.sqrt(2) * (level - distance) / INTERFACE_WIDTH)
            return float(occupancy(phase).sum() * sim.dx ** 3)
        lo, hi = -16 * INTERFACE_WIDTH, radius
        if volume(lo) >= wanted or volume(hi) <= wanted:
            raise ValueError("Requested occupancy volume cannot be bracketed")
        level = float(brentq(lambda value: volume(value) - wanted, lo, hi, xtol=1e-12))
        if level <= 0:
            raise ValueError("Requested cell has no positive phi=.5 contour radius")
        return expit(np.sqrt(2) * (level - distance) / INTERFACE_WIDTH), level

    target_gap = None
    if kind == "single":
        separation = 0.
    else:
        target_gap = 0. if preparation == "tangent" else -OVERLAP_FRACTION * radius
        def error(separation):
            phase, _ = matched_field(separation)
            geometry = axial_contour_geometry(np.stack((phase, phase[::-1])), sim.dx, extent)
            if not geometry["resolved"]:
                raise ValueError(geometry["reason"])
            return geometry["gap"] - target_gap
        if error(0.) >= 0 or error(2 * radius) <= 0:
            raise ValueError("Requested actual contact gap cannot be bracketed")
        separation = float(brentq(error, 0., 2 * radius, xtol=1e-12))
    phase, level = matched_field(separation)
    effective = phase[None] if count == 1 else np.stack((phase, phase[::-1]))
    sim.phi = effective.astype(np.float32)
    sim.phase_carry = effective - sim.phi.astype(float)
    effective = sim.phi.astype(float) + sim.phase_carry
    volumes = occupancy(effective).sum(axis=(1, 2, 3)) * sim.dx ** 3
    volume_error = float(np.max(abs(volumes / wanted - 1)))
    geometry = axial_contour_geometry(effective, sim.dx, extent)
    if volume_error > VOLUME_RELATIVE_TOLERANCE:
        raise ValueError("Initialized cell volumes exceed the registered tolerance")
    if not geometry["resolved"]:
        raise ValueError(geometry["reason"])
    if target_gap is not None and abs(geometry["gap"] - target_gap) > GAP_ABSOLUTE_TOLERANCE:
        raise ValueError("Initialized actual gap exceeds the registered tolerance")
    sim.target = np.full(count, wanted)
    sim.initial_volume = float(sim.target.sum())
    sim.ids = np.arange(count)
    sim.parents = np.full(count, -1)
    sim.next_id = count
    sim.activator = np.ones(count)
    sim.inhibitor = np.ones(count)
    sim.chemical_correction = np.zeros((2, count))
    sim.fate = np.zeros(count)
    sim.polarity = np.zeros((count, 3))
    sim.due = np.full(count, np.inf)
    sim.last_contact = np.zeros((count, count))
    sim.last_exposure = np.ones(count)
    sim.lineage = [dict(id=i, parent=-1, birth=0., division=None) for i in range(count)]
    sim.physical_dt = physical_dt
    sim.interface_mobility = MOBILITY
    sim.interface_scaled_time = 0.
    sigma = SURFACE_TENSION * INTERFACE_WIDTH * math.sqrt(2) / 6
    reference_sigma = REFERENCE_WIDTH * math.sqrt(2) / 6
    centers = [[0., 0., 0.]] if count == 1 else [[-separation / 2, 0., 0.], [separation / 2, 0., 0.]]
    setup = dict(schema=SCHEMA, kind=kind, preparation=preparation,
        equivalent_radius=radius, interface_width=INTERFACE_WIDTH,
        epsilon_over_radius=INTERFACE_WIDTH / radius, reference_width=REFERENCE_WIDTH,
        reference_surface_tension=1., surface_tension=SURFACE_TENSION,
        adhesion=adhesion, repulsion=repulsion, volume_stiffness=config.volume_stiffness,
        mobility=MOBILITY, physical_dt=physical_dt, mechanical_dt=config.dt,
        mechanical_update="Unchanged native mechanical_step with Config.dt=mobility*physical_dt",
        clock="Reported time advances by physical_dt; use contact_calibration_setup.advance",
        scaled_time=dict(expression="mobility * surface_tension * physical_time",
                         rate=MOBILITY * SURFACE_TENSION, initial=0.),
        planar_sigma=sigma, reference_planar_sigma=reference_sigma,
        planar_sigma_relative_error=abs(sigma / reference_sigma - 1),
        planar_sigma_formula="surface_tension * interface_width * sqrt(2) / 6",
        initial_contour_radius=level, centers=centers,
        initial_center_separation=None if count == 1 else separation,
        initial_isocontour_gap=geometry["gap"], initial_measured_isocontour_gap=geometry["gap"],
        initial_analytic_isocontour_gap=None if count == 1 else separation - 2 * level,
        requested_isocontour_gap=target_gap,
        overlap_fraction=OVERLAP_FRACTION if preparation == "overlap" else None,
        interpolation_method=geometry["interpolation"], axial_contour_geometry=geometry,
        requested_target_volume=wanted, initialized_volumes=volumes.tolist(),
        initialized_volume_relative_error=volume_error, no_random_draws=True,
        initial_energy=energy_parts(effective, sim.target, config),
        tolerances=dict(volume_relative=VOLUME_RELATIVE_TOLERANCE,
                        gap_absolute=GAP_ABSOLUTE_TOLERANCE, root_absolute=1e-12),
        mechanical_config=asdict(config))
    sim.compaction_setup = setup
    sim.contact_calibration_setup = setup
    return sim


def advance(sim):
    """Advance unchanged mechanics once and increment the declared physical clock."""
    dt, mobility = getattr(sim, "physical_dt", None), getattr(sim, "interface_mobility", None)
    if (dt is None or mobility != MOBILITY or not np.isfinite(dt) or dt <= 0 or
            not math.isclose(sim.config.dt, mobility * dt, rel_tol=1e-14, abs_tol=0.)):
        raise ValueError("A consistently prepared thin-contact state is required")
    sim.mechanical_step()
    sim.step_number += 1
    sim.time = sim.step_number * dt
    sim.interface_scaled_time = mobility * sim.config.surface_tension * sim.time
    if not np.isfinite(sim.phi).all() or not np.isfinite(sim.phase_carry).all():
        raise FloatingPointError("Nonfinite contact-calibration phase/carry")
