"""Read-only geometry and force diagnostics for baseline mechanical calibration.

The dynamics remain :class:`ReferenceDevelopment`.  Its force is evaluated on
the visible float32 field, using mixed arithmetic, while carry accumulates the
update.  Here the independent float64 reference is evaluated separately on the
visible and carry-reconstructed fields.  Neither is labelled an exact residual
of that mixed-arithmetic update.  A small residual and small late drift are a
candidate-equilibrium screen, not proof of an equilibrium or a contact angle.
"""
import numpy as np
from scipy.ndimage import label

from .compaction_benchmark import doublet_geometry, energy_parts
from .mechanics_float64_reference import rhs
from .model import occupancy


INTERFACE_MASK = (.05, .95)


def _force_summary(force, field, dx):
    """Unnormalised force norms and L2 dissipation, with an explicit mask.

    The global RMS includes the empty box; interface RMS avoids interpreting
    that dilution as convergence.  ``integral force^2 dV`` is the dissipation
    of the baseline discrete energy along its independent float64 gradient
    flow, rather than the observed energy change of a native finite step.
    """
    f = np.asarray(force, dtype=float)
    mask = (field >= INTERFACE_MASK[0]) & (field <= INTERFACE_MASK[1])
    squares = f * f
    interface_count = int(mask.sum())
    per_cell = []
    for index in range(len(f)):
        selected = mask[index]
        per_cell.append(dict(max_abs=float(abs(f[index]).max()),
            rms=float(np.sqrt(squares[index].mean())),
            interface_voxels=int(selected.sum()),
            interface_rms=(float(np.sqrt(squares[index][selected].mean()))
                           if selected.any() else None),
            discrete_directional_dissipation=float(squares[index].sum() * dx ** 3)))
    return dict(max_abs=float(abs(f).max()), rms=float(np.sqrt(squares.mean())),
        interface_mask=list(INTERFACE_MASK), interface_voxels=interface_count,
        interface_rms=(float(np.sqrt(squares[mask].mean())) if interface_count else None),
        discrete_directional_dissipation=float(squares.sum() * dx ** 3),
        per_cell=per_cell,
        interpretation="Independent float64 baseline force; not the exact mixed-arithmetic update residual")


def force_diagnostics(effective, visible, target, config):
    """Recompute baseline force independently on both representations.

    Neutral activator and zero polarity explicitly select the constant baseline
    material coefficients.  Reject feedback coefficients that would make this
    a misleading diagnostic of the simulation that was actually run.
    """
    effective = np.asarray(effective, dtype=float)
    visible = np.asarray(visible, dtype=float)
    if effective.shape != visible.shape or effective.ndim != 4:
        raise ValueError("Matching cell phase fields required")
    if not np.isfinite(effective).all() or not np.isfinite(visible).all():
        raise ValueError("Finite phase fields required")
    if config.polarity_tension != 0:
        raise ValueError("Mechanical calibration requires zero polarity tension")
    count = len(effective)
    activator, polarity = np.ones(count), np.zeros((count, 3))
    effective_force = rhs(effective, activator, polarity, target, config)
    visible_force = rhs(visible, activator, polarity, target, config)
    dx = 2 * config.extent / config.grid
    difference = effective_force - visible_force
    return dict(force_effective=_force_summary(effective_force, effective, dx),
        force_visible=_force_summary(visible_force, visible, dx),
        force_effective_visible_discrepancy=dict(
            max_abs=float(abs(difference).max()),
            rms=float(np.sqrt(np.mean(difference * difference))),
            field_max_abs=float(abs(effective - visible).max())),
        force_evaluation="Independent float64 baseline RHS on effective and visible fields separately")


def observe(sim):
    """Observe one isolated cell or an x-aligned doublet, without advancing it.

    Legacy compaction keys are retained.  Missing isolated-cell distances and
    unavailable contour measurements are JSON null, never infinity or NaN.
    """
    from .mechanical_calibration_setup import axial_contour_geometry

    visible = np.asarray(sim.phi, dtype=float)
    p = visible + np.asarray(sim.phase_carry, dtype=float)
    if p.ndim != 4 or len(p) not in (1, 2) or not np.isfinite(p).all():
        raise ValueError("One or two finite cubic cell fields required")
    h = occupancy(p)
    volume = h.sum(axis=(1, 2, 3)) * sim.dx ** 3
    if np.any(volume <= 0) or not np.isfinite(volume).all():
        raise ValueError("Positive finite occupancy volumes required")
    center = np.einsum("nijk,dijk->nd", h, sim.xyz) * sim.dx ** 3 / volume[:, None]
    radius = np.cbrt(3 * volume / (4 * np.pi))
    if len(p) == 2:
        separation = float(np.linalg.norm(center[1] - center[0]))
        nearest = [separation, separation]
        relative_nearest = (separation / (2 * radius)).tolist()
    else:
        nearest, relative_nearest = [None], [None]
    shell = p * (1 - p)
    contact = (shell.reshape(len(p), -1) @ shell.reshape(len(p), -1).T) * sim.dx ** 3
    np.fill_diagonal(contact, 0.)
    union = h.sum(axis=0)
    boundary = max(float(np.take(union, index, axis=axis).max())
                   for axis in range(3) for index in (0, -1))
    row = dict(time=float(sim.time), volumes=volume.tolist(), centers=center.tolist(),
        target=np.asarray(sim.target, dtype=float).tolist(),
        max_volume_error=float(np.max(abs(volume / sim.target - 1))),
        peak_phi=p.reshape(len(p), -1).max(axis=1).tolist(),
        min_phi=p.reshape(len(p), -1).min(axis=1).tolist(),
        raw_phi_min=float(p.min()), raw_phi_max=float(p.max()),
        sum_phi_max=float(p.sum(axis=0).max()), occupancy_sum_max=float(union.max()),
        min_radius_voxels=float(np.min(radius / sim.dx)),
        epsilon_over_radius=(sim.config.interface_width / radius).tolist(),
        nearest_center_distance=nearest,
        nearest_distance_over_equivalent_diameter=relative_nearest,
        boundary_occupancy=boundary, clipped_fraction=float(sim.clipped_fraction),
        components=[int(label(cell >= .5)[1]) for cell in p],
        core_voxels=[int(np.sum(cell >= .5)) for cell in p],
        shell_overlap=contact.tolist(), energy=energy_parts(p, sim.target, sim.config),
        visible_effective_volume_relative=float(np.max(abs(
            occupancy(visible).sum(axis=(1, 2, 3)) * sim.dx ** 3 / volume - 1))),
        axial_contour_geometry=axial_contour_geometry(p, sim.dx, sim.config.extent))
    if len(p) == 2:
        row["doublet_geometry"] = doublet_geometry(p, sim.dx, sim.config.extent)
        row["contact_geometry"] = dict(
            occupancy_overlap_volume=float(np.minimum(h[0], h[1]).sum() * sim.dx ** 3),
            phi05_overlap_volume=float(np.sum((p[0] >= .5) & (p[1] >= .5)) * sim.dx ** 3),
            interface_crest=float(np.minimum(p[0], p[1]).max()))
    else:
        row["doublet_geometry"] = dict(resolved=False, angle_degrees=None,
            reason="An isolated cell has no doublet contact angle")
        row["contact_geometry"] = dict(occupancy_overlap_volume=None,
            phi05_overlap_volume=None, interface_crest=None)
    row.update(force_diagnostics(p, visible, sim.target, sim.config))
    return row


def stationarity(history, interval=.075, window=.3, relative_limit=.01,
                 force_limit=1e-4, limit=None):
    """Conservative finite-window screen combining drift and independent force.

    A candidate satisfies the declared drift threshold and the maximum force
    threshold on *both* representations, with resolved connected cores and a
    nonempty interface mask.  This is not an asymptotic equilibrium proof.
    """
    if limit is not None:
        relative_limit = limit  # Compatibility with the prior compaction API.
    if (not history or not np.isfinite([interval, window, relative_limit, force_limit]).all()
            or min(interval, window, relative_limit, force_limit) <= 0):
        raise ValueError("History and positive finite stationarity limits required")
    end = float(history[-1]["time"])
    rows = [r for r in history if r["time"] >= end - window - 1e-12]
    base = dict(assessed=False, stationary=False, candidate_equilibrium=False,
        late_observables_stable=False, force_small=False, equilibrium_established=False,
        relative_limit=float(relative_limit), force_limit=float(force_limit),
        interpretation="Finite-window drift plus independent force screen; no equilibrium proof")
    if len(rows) < 3 or rows[-1]["time"] - rows[0]["time"] < window - interval - 1e-10:
        return dict(base, reason="Insufficient late observation window")
    changes = {}
    for key in ("volumes", "peak_phi", "nearest_center_distance"):
        if all(all(x is None for x in r[key]) for r in rows):
            continue
        values = np.asarray([r[key] for r in rows], dtype=float)
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite late observables")
        changes[key] = float(np.max(np.ptp(values, axis=0) / np.maximum(abs(values[-1]), 1e-12)))
    energy = np.array([r["energy"]["total"] for r in rows], dtype=float)
    if not np.isfinite(energy).all():
        raise ValueError("Nonfinite late energies")
    changes["energy"] = float(np.ptp(energy) / max(abs(energy[-1]), 1e-12))
    drift_small = max(changes.values()) <= relative_limit
    force_values = np.array([r[k]["max_abs"] for r in rows
                             for k in ("force_effective", "force_visible")], dtype=float)
    if not np.isfinite(force_values).all() or np.any(force_values < 0):
        raise ValueError("Finite nonnegative late force norms required")
    maximum_force = float(force_values.max())
    force_small = bool(maximum_force <= force_limit)
    valid_masks = all(r[k]["interface_voxels"] > 0 for r in rows
                      for k in ("force_effective", "force_visible"))
    connected_cores = all(r["components"] == [1] * len(r["components"]) for r in rows)
    candidate = bool(drift_small and force_small and valid_masks and connected_cores)
    reasons = []
    if not drift_small:
        reasons.append("Late observables still changing")
    if not force_small:
        reasons.append("Independent baseline force exceeds declared screen")
    if not valid_masks or not connected_cores:
        reasons.append("Interface mask or connected core is unresolved")
    return dict(base, assessed=True, stationary=candidate, candidate_equilibrium=candidate,
        late_observables_stable=bool(drift_small), force_small=force_small,
        interface_masks_resolved=valid_masks, connected_cores=connected_cores,
        relative_ranges=changes, maximum_force=float(maximum_force),
        window=[float(rows[0]["time"]), end], reason="; ".join(reasons) if reasons else None)
