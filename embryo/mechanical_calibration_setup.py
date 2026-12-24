"""Deterministic passive single cells and doublets with measured initial gaps.

This additive preparation layer leaves the reference mechanical update unchanged.
The radius specifies occupancy volume; the phi=.5 contour is measured after
interpolation on the actual grid and is not identified with that radius.
"""

from dataclasses import asdict

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit

from .development_reference import ReferenceDevelopment
from .model import Config, occupancy


SCHEMA = "passive-mechanical-calibration-setup-v1"
VOLUME_RELATIVE_TOLERANCE = 1e-9
GAP_ABSOLUTE_TOLERANCE = 1e-10
INTERPOLATION = "linear interpolation to y=z=0, then piecewise-linear x crossings"


class _PassiveReferenceDevelopment(ReferenceDevelopment):
    """Disable the constructor's division-clock draw as well as later division."""

    def _cycle(self):
        return np.inf


def _at_zero(array, axis, coordinate):
    close = np.flatnonzero(abs(coordinate) <= 8 * np.finfo(float).eps *
                           max(1., abs(coordinate[0]), abs(coordinate[-1])))
    if len(close):
        return np.take(array, int(close[0]), axis=axis)
    middle = int(np.searchsorted(coordinate, 0.))
    if middle == 0 or middle == len(coordinate):
        raise ValueError("Grid must straddle the axis")
    weight = -coordinate[middle - 1] / (coordinate[middle] - coordinate[middle - 1])
    return ((1 - weight) * np.take(array, middle - 1, axis=axis) +
            weight * np.take(array, middle, axis=axis))


def axial_contour_geometry(field, dx, extent):
    """Return actual axial phi=.5 crossings and the signed doublet gap.

    A positive gap means separation; a negative gap means overlap. The two
    transverse coordinates are linearly interpolated to zero before finding
    piecewise-linear crossings along x, including on even, cell-centered grids.
    Missing, boundary-truncated or multiply connected axial cores are unresolved.
    ``crossings`` retains input cell order; ``cell_order`` records left-to-right
    contour-midpoint order. No physical contact angle is inferred.
    """
    p = np.asarray(field, dtype=float)
    if p.ndim == 3:
        p = p[None]
    if (p.ndim != 4 or len(p) not in (1, 2) or
            len(set(p.shape[1:])) != 1 or p.shape[1] < 3 or
            not np.isfinite(p).all()):
        raise ValueError("One or two finite matching cubic fields required")
    if (not np.isfinite([dx, extent]).all() or min(dx, extent) <= 0 or
            not np.isclose(p.shape[1] * dx, 2 * extent, rtol=1e-12, atol=1e-14)):
        raise ValueError("Positive matching spacing and extent required")
    coordinate = (np.arange(p.shape[1]) + .5) * dx - extent
    line = _at_zero(_at_zero(p, 3, coordinate), 2, coordinate)
    base = dict(resolved=False, gap=None, reason=None, axis=0,
                interpolation=INTERPOLATION, crossings=[], cell_order=[],
                center_separation=None)
    crossings = []
    for values in line:
        above = np.flatnonzero(values >= .5)
        if not len(above) or float(values.max()) <= .5:
            return dict(base, crossings=crossings, reason="No resolved axial phi=.5 core")
        if above[0] == 0 or above[-1] == len(values) - 1:
            return dict(base, crossings=crossings, reason="Axial phi=.5 core touches the boundary")
        if np.any(np.diff(above) != 1):
            return dict(base, crossings=crossings, reason="Multiple axial phi=.5 cores")
        first, last = int(above[0]), int(above[-1])
        left = float(np.interp(.5, values[first - 1:first + 1],
                               coordinate[first - 1:first + 1]))
        right = float(np.interp(.5, values[last:last + 2][::-1],
                                coordinate[last:last + 2][::-1]))
        if right <= left:
            return dict(base, crossings=crossings, reason="Unresolved axial contour width")
        crossings.append([left, right])
    midpoints = np.mean(crossings, axis=1)
    order = np.argsort(midpoints, kind="stable").tolist()
    gap, separation = None, None
    if len(crossings) == 2:
        left, right = order
        separation = float(midpoints[right] - midpoints[left])
        if separation <= 0:
            # Coincident cells are useful while bracketing the requested gap.
            separation = 0.
        gap = float(crossings[right][0] - crossings[left][1])
    return dict(base, resolved=True, gap=gap, crossings=crossings,
                cell_order=order, center_separation=separation)


def _positive(spec, name, default=None):
    value = spec[name] if name in spec else default
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"{name} must be finite and positive")
    try:
        result = float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{name} must be finite and positive") from error
    if not np.isfinite(result) or result <= 0:
        raise ValueError(f"{name} must be finite and positive")
    return result


def make_case(spec):
    """Prepare a passive case compatible with ``compaction_benchmark.advance``.

    ``kind`` is ``single`` or ``doublet``. A single has ``preparation=isolated``.
    Doublet preparations are ``separated`` (centers separated by 2R, matching the
    historical preparation), ``tangent`` (measured gap zero), and ``overlap``
    (measured gap ``-overlap_fraction*R``, default fraction .25). Both volume and
    interpolated gap are solved before the first mechanical step. No random
    numbers are drawn, and material coefficients are fixed at the baseline.
    """
    if not isinstance(spec, dict):
        raise ValueError("A case specification dictionary is required")
    kind = spec.get("kind")
    if kind not in ("single", "doublet"):
        raise ValueError("kind must be single or doublet")
    preparation = spec.get("preparation", "isolated" if kind == "single" else "separated")
    allowed = ("isolated",) if kind == "single" else ("separated", "tangent", "overlap")
    if preparation not in allowed:
        raise ValueError(f"Invalid {kind} preparation")
    fixed = dict(interface_width=.085, surface_tension=1., adhesion=4.,
                 repulsion=3., volume_stiffness=12., feedback=False,
                 signaling=False, differentiation=False, polarity_enabled=False,
                 polarity_tension=0., fate_tension=0., fate_adhesion=0.,
                 signal_partition_noise=0.)
    for name, value in fixed.items():
        if name in spec and spec[name] != value:
            raise ValueError(f"Passive calibration fixes {name}={value}")
    grid = spec.get("grid", 120)
    if isinstance(grid, (bool, np.bool_)) or not isinstance(grid, (int, np.integer)):
        raise ValueError("grid must be an integer")
    radius = _positive(spec, "radius")
    extent = _positive(spec, "extent", 2.24)
    dt = _positive(spec, "dt")
    if radius >= extent:
        raise ValueError("Equivalent radius must fit inside the domain")
    fraction = _positive(spec, "overlap_fraction", .25)
    if fraction >= 1:
        raise ValueError("overlap_fraction must be less than one")
    if "overlap_fraction" in spec and preparation != "overlap":
        raise ValueError("overlap_fraction is only valid for overlap preparation")
    seed = spec.get("seed", 120306)
    if isinstance(seed, (bool, np.bool_)) or not isinstance(seed, (int, np.integer)):
        raise ValueError("seed must be an integer")
    count = 1 if kind == "single" else 2
    config = Config(grid=int(grid), extent=extent, dt=dt, seed=int(seed),
                    max_cells=count, **fixed)
    config.validate()
    sim = _PassiveReferenceDevelopment(config)
    wanted = 4 * np.pi * radius ** 3 / 3

    def field_at(center, level):
        distance = np.sqrt(np.sum((sim.xyz - center[:, None, None, None]) ** 2, axis=0))
        return expit(np.sqrt(2) * (level - distance) / config.interface_width)

    def volume_matched_field(separation):
        center = np.array([-separation / 2, 0., 0.])
        distance = np.sqrt(np.sum((sim.xyz - center[:, None, None, None]) ** 2, axis=0))
        def volume(level):
            p = expit(np.sqrt(2) * (level - distance) / config.interface_width)
            return float(occupancy(p).sum() * sim.dx ** 3)
        low, high = -16 * config.interface_width, radius
        if volume(low) >= wanted or volume(high) <= wanted:
            raise ValueError("Requested occupancy volume cannot be bracketed in the domain")
        level = float(brentq(lambda value: volume(value) - wanted,
                             low, high, xtol=1e-12))
        if level <= 0:
            raise ValueError("Requested cell has no positive phi=.5 contour radius")
        p = expit(np.sqrt(2) * (level - distance) / config.interface_width)
        return p, level

    target_gap = None
    if kind == "single":
        separation = 0.
    elif preparation == "separated":
        separation = 2 * radius
    else:
        target_gap = 0. if preparation == "tangent" else -fraction * radius
        def gap_error(separation):
            p, _ = volume_matched_field(separation)
            geometry = axial_contour_geometry(np.stack((p, p[::-1])), sim.dx, extent)
            if not geometry["resolved"]:
                raise ValueError(geometry["reason"])
            return geometry["gap"] - target_gap
        if gap_error(0.) >= 0 or gap_error(2 * radius) <= 0:
            raise ValueError("Requested interpolated gap cannot be bracketed")
        separation = float(brentq(gap_error, 0., 2 * radius, xtol=1e-12))
    first, level = volume_matched_field(separation)
    if kind == "single":
        centers = np.zeros((1, 3))
        fields = first[None]
    else:
        centers = np.array([[-separation / 2, 0., 0.], [separation / 2, 0., 0.]])
        # Preserve the historical separated case exactly; controlled contact
        # preparations use an exact reflection to avoid roundoff asymmetry.
        second = (field_at(centers[1], level) if preparation == "separated" else first[::-1])
        fields = np.stack((first, second))
    visible = fields.astype(np.float32)
    sim.phi = visible
    sim.phase_carry = fields - visible.astype(float)
    effective = sim.phi.astype(float) + sim.phase_carry
    volumes = occupancy(effective).sum(axis=(1, 2, 3)) * sim.dx ** 3
    volume_error = float(np.max(abs(volumes / wanted - 1)))
    geometry = axial_contour_geometry(effective, sim.dx, extent)
    if volume_error > VOLUME_RELATIVE_TOLERANCE:
        raise ValueError("Initialized cell volume exceeds the registered tolerance")
    if not geometry["resolved"]:
        raise ValueError(geometry["reason"])
    if target_gap is not None and abs(geometry["gap"] - target_gap) > GAP_ABSOLUTE_TOLERANCE:
        raise ValueError("Initialized interpolated gap exceeds the registered tolerance")
    if preparation == "separated" and geometry["gap"] <= 0:
        raise ValueError("Nominal-equivalent separated cells have no resolved positive gap")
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
    analytic_gap = None if count == 1 else separation - 2 * level
    setup = dict(schema=SCHEMA, kind=kind, preparation=preparation,
                 equivalent_radius=radius, initial_contour_radius=level,
                 centers=centers.tolist(), no_random_draws=True,
                 initial_center_separation=None if count == 1 else separation,
                 initial_isocontour_gap=geometry["gap"],
                 initial_measured_isocontour_gap=geometry["gap"],
                 initial_analytic_isocontour_gap=analytic_gap,
                 requested_isocontour_gap=target_gap,
                 overlap_fraction=fraction if preparation == "overlap" else None,
                 requested_target_volume=wanted,
                 initialized_volume_relative_error=volume_error,
                 initialized_volumes=volumes.tolist(), axial_contour_geometry=geometry,
                 interpolation_method=INTERPOLATION,
                 tolerances=dict(volume_relative=VOLUME_RELATIVE_TOLERANCE,
                                 gap_absolute=GAP_ABSOLUTE_TOLERANCE,
                                 root_absolute=1e-12),
                 mechanical_config=asdict(config))
    sim.compaction_setup = setup
    sim.mechanical_calibration_setup = setup
    return sim
