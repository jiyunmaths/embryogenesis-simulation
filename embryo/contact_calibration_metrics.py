"""Instantaneous geometry and force attribution for passive contact calibration.

The reference mechanics and its carry arithmetic are unchanged.  Force terms
and their induced occupancy-centroid rates are independent float64 *instantaneous
RHS predictions*, evaluated on effective and visible fields separately.  They
are not an exact attribution of a native finite-step displacement or long-run
causal effects.  No force arrays are stored in the observation JSON.
"""
import numpy as np
from scipy.ndimage import label, laplace
from scipy.special import expit

from .mechanical_calibration_metrics import observe as baseline_observe
from .mechanical_calibration_metrics import stationarity as baseline_stationarity
from .mechanics_float64_reference import rhs


TERMS = ("gradient", "potential", "volume", "repulsion", "adhesion")


def force_components(field, target, config):
    """Independent negative gradients of the discrete baseline energy parts.

    Repulsion uses the actual pair energy R/2 sum_(i<j) phi_i² phi_j²;
    adhesion uses -A sum_(i<j) q(phi_i)q(phi_j).  The Laplacian uses nearest
    ghosts, equivalent to zero normal flux on the cell-centered grid.
    """
    p = np.asarray(field, dtype=float)
    target = np.asarray(target, dtype=float)
    if (p.ndim != 4 or len(p) not in (1, 2) or len(set(p.shape[1:])) != 1 or
            p.shape[1] != config.grid or not np.isfinite(p).all()):
        raise ValueError("One or two finite cubic phase fields matching config required")
    if target.shape != (len(p),) or not np.isfinite(target).all() or np.any(target <= 0):
        raise ValueError("Positive finite per-cell targets required")
    if config.polarity_tension != 0 or config.fate_tension != 0 or config.fate_adhesion != 0:
        raise ValueError("Constant baseline material coefficients required")
    dx = 2*config.extent/config.grid
    h = p*p*(3-2*p)
    hp = 6*p*(1-p)
    dq = 2*p-6*p*p+4*p*p*p
    q = p*p*(1-p)**2
    square = p*p
    volume = h.sum(axis=(1, 2, 3))*dx**3
    gradient = np.stack([config.surface_tension*config.interface_width**2*
                         laplace(cell, mode="nearest")/dx**2 for cell in p])
    potential = -config.surface_tension*dq
    pressure = config.volume_stiffness*(target-volume)/target
    volume_force = pressure[:, None, None, None]*hp
    repulsion = -config.repulsion*p*(square.sum(axis=0)[None]-square)
    adhesion = config.adhesion*dq*(q.sum(axis=0)[None]-q)
    return dict(gradient=gradient, potential=potential, volume=volume_force,
                repulsion=repulsion, adhesion=adhesion)


def _geometry(field, dx, extent):
    h = field*field*(3-2*field)
    volume = h.sum(axis=(1, 2, 3))*dx**3
    if np.any(volume <= 0) or not np.isfinite(volume).all():
        raise ValueError("Positive finite occupancy volumes required")
    coordinate = (np.arange(field.shape[1])+.5)*dx-extent
    center = np.column_stack([np.sum(h.sum(axis=tuple(j for j in (1, 2, 3)
        if j != axis))*coordinate, axis=1)*dx**3/volume for axis in (1, 2, 3)])
    return volume, center, coordinate


def motion_prediction(field, force, dx, extent, mobility):
    """Differentiate occupancy volumes and centroids along mobility*force."""
    p, f = np.asarray(field, dtype=float), np.asarray(force, dtype=float)
    if (p.shape != f.shape or p.ndim != 4 or not np.isfinite(p).all() or
            not np.isfinite(f).all() or not np.isfinite(mobility) or mobility <= 0):
        raise ValueError("Matching finite fields and positive mobility required")
    volume, center, coordinate = _geometry(p, dx, extent)
    return _motion_from_geometry(f, 6*p*(1-p), volume, center, coordinate, dx, mobility)


def _motion_from_geometry(force, hprime, volume, center, coordinate, dx, mobility):
    """Reuse representation-specific geometry for each additive force term."""
    weighted = hprime*force
    volume_rate = mobility*weighted.sum(axis=(1, 2, 3))*dx**3
    first_moment_rate = np.column_stack([np.sum(weighted.sum(axis=tuple(j for j in (1, 2, 3)
        if j != axis))*coordinate, axis=1)*mobility*dx**3 for axis in (1, 2, 3)])
    centroid_rate = (first_moment_rate-center*volume_rate[:, None])/volume[:, None]
    separation_rate, reason = None, "An isolated cell has no doublet separation rate"
    if len(force) == 2:
        displacement = center[1]-center[0]
        distance = float(np.linalg.norm(displacement))
        if distance > 1e-12:
            separation_rate = float(np.dot(displacement/distance, centroid_rate[1]-centroid_rate[0]))
            reason = None
        else:
            reason = "Coincident occupancy centroids have no resolved separation direction"
    return dict(physical_volume_rates=volume_rate.tolist(),
        physical_centroid_rates=centroid_rate.tolist(),
        physical_separation_rate=separation_rate, separation_rate_reason=reason)


def _term_summary(field, force, reference_total, dx, extent, mobility, geometry=None, hprime=None):
    f = np.asarray(force, dtype=float)
    if geometry is None:
        summary = motion_prediction(field, f, dx, extent, mobility)
    else:
        summary = _motion_from_geometry(f, hprime, *geometry, dx, mobility)
    per_cell_max = np.max(abs(f), axis=(1, 2, 3))
    squares = f*f
    per_cell_rms = np.sqrt(np.mean(squares, axis=(1, 2, 3)))
    rms = float(np.sqrt(np.mean(per_cell_rms**2)))
    square_integral = float(np.sum(squares)*dx**3)
    summary.update(native_rhs_max_abs=float(per_cell_max.max()),
        native_rhs_rms=rms,
        native_rhs_max_abs_per_cell=per_cell_max.tolist(),
        native_rhs_rms_per_cell=per_cell_rms.tolist(),
        physical_rhs_max_abs=float(mobility*per_cell_max.max()),
        physical_rhs_rms=float(mobility*rms),
        squared_rhs_integral=float(mobility**2*square_integral),
        energy_decay_contribution=float(mobility*np.sum(reference_total*f)*dx**3))
    return summary


def force_decomposition(field, target, config, mobility):
    """Summarize additive instantaneous rates, validating their total RHS."""
    p = np.asarray(field, dtype=float)
    if not np.isfinite(mobility) or mobility <= 0:
        raise ValueError("Positive finite physical mobility required")
    dx = 2*config.extent/config.grid
    components = force_components(p, target, config)
    summed = np.zeros_like(p)
    for value in components.values():
        summed += value
    reference = rhs(p, np.ones(len(p)), np.zeros((len(p), 3)), target, config)
    discrepancy = float(abs(summed-reference).max())
    tolerance = 1e-11*max(1., float(abs(reference).max()))
    if not np.isfinite(discrepancy) or discrepancy > tolerance:
        raise FloatingPointError("Independent force decomposition disagrees with reference RHS")
    geometry = _geometry(p, dx, config.extent)
    hprime = 6*p*(1-p)
    terms = {name:_term_summary(p, value, reference, dx, config.extent, mobility, geometry, hprime)
             for name, value in components.items()}
    total = _term_summary(p, summed, reference, dx, config.extent, mobility, geometry, hprime)
    actual = _term_summary(p, reference, reference, dx, config.extent, mobility, geometry, hprime)
    volume_sum = np.sum([t["physical_volume_rates"] for t in terms.values()], axis=0)
    centroid_sum = np.sum([t["physical_centroid_rates"] for t in terms.values()], axis=0)
    separation_values = [t["physical_separation_rate"] for t in terms.values()]
    separation_error = (None if actual["physical_separation_rate"] is None else
        float(abs(sum(separation_values)-actual["physical_separation_rate"])))
    return dict(terms=terms, sum=total, reference_total=actual,
        sum_reference_max_abs=discrepancy, sum_reference_tolerance=tolerance,
        sum_matches_reference=True,
        volume_rate_sum_error=float(abs(volume_sum-np.asarray(actual["physical_volume_rates"])).max()),
        centroid_rate_sum_error=float(abs(centroid_sum-np.asarray(actual["physical_centroid_rates"])).max()),
        separation_rate_sum_error=separation_error,
        energy_decay_sum_error=float(abs(sum(t["energy_decay_contribution"] for t in terms.values())-
                                              actual["energy_decay_contribution"])),
        interpretation=("Independent instantaneous-RHS predictions on the stated representation; "
            "not exact native finite-step motion or long-run causal effects. "
            "Per-term energy-decay contributions can be negative and sum to total decay."))


def observe(sim):
    """Observe the unchanged native state with physical-time contact diagnostics."""
    row = baseline_observe(sim)
    c = sim.config
    mobility = float(sim.interface_mobility)
    if not np.isfinite(mobility) or mobility <= 0:
        raise ValueError("A positive physical mobility is required")
    for suffix in ("effective", "visible"):
        raw = row["force_"+suffix]
        row["physical_rhs_"+suffix] = dict(max_abs=mobility*raw["max_abs"],
            rms=mobility*raw["rms"], interface_voxels=raw["interface_voxels"],
            interface_rms=None if raw["interface_rms"] is None else mobility*raw["interface_rms"],
            squared_rhs_integral=mobility**2*raw["discrete_directional_dissipation"],
            energy_decay_rate=mobility*raw["discrete_directional_dissipation"])
    row["force_dynamic_max"] = row["physical_rhs_effective"]["max_abs"]
    row["physical_dt"], row["mechanical_dt"], row["mobility"] = float(sim.physical_dt), float(c.dt), mobility
    row["adhesion"], row["repulsion"] = float(c.adhesion), float(c.repulsion)
    row["interface_voxels"] = float(c.interface_width/sim.dx)
    row["continuum_sigma"] = float(c.surface_tension*c.interface_width*np.sqrt(2)/6)
    coordinate = (np.arange(c.grid)+.5)*sim.dx-c.extent
    planar = expit(-np.sqrt(2)*coordinate/c.interface_width)
    row["discrete_planar_sigma"] = float(c.surface_tension*(
        (planar**2*(1-planar)**2).sum()*sim.dx+
        .5*c.interface_width**2*(np.diff(planar)**2).sum()/sim.dx))
    row["bulk_scaled_time"] = float(mobility*c.surface_tension*sim.time)
    visible = np.asarray(sim.phi, dtype=float)
    effective = visible+np.asarray(sim.phase_carry, dtype=float)
    centers = np.asarray(row["centers"])
    # Use each cell's occupancy-equivalent target radius about its own centroid.
    radius = np.cbrt(3*np.asarray(sim.target)/(4*np.pi))
    means, core_volumes, core_components = [], [], []
    for index, field in enumerate(effective):
        squared_distance = sum((sim.xyz[axis]-centers[index, axis])**2 for axis in range(3))
        inner = squared_distance <= (.5*radius[index])**2
        means.append(float(field[inner].mean()) if inner.any() else None)
        core = field >= .9
        core_volumes.append(float(np.count_nonzero(core)*sim.dx**3))
        core_components.append(int(label(core)[1]))
    row["inner_half_radius_phase_mean"] = means
    row["high_core_volume"] = core_volumes
    row["high_core_fraction_of_target"] = (np.asarray(core_volumes)/sim.target).tolist()
    row["high_core_components"] = core_components
    row["high_core_overlap_volume"] = (float(np.sum((effective[0] >= .9)&(effective[1] >= .9))*
        sim.dx**3) if len(effective) == 2 else None)
    # Sequential representations avoid retaining two five-term field bundles.
    row["force_decomposition_effective"] = force_decomposition(effective, sim.target, c, mobility)
    row["force_decomposition_visible"] = force_decomposition(visible, sim.target, c, mobility)
    return row


def stationarity(history, **kwargs):
    """Apply the unchanged late-window screen to both physical RHS fields."""
    rows = [dict(row, force_effective=row["physical_rhs_effective"],
                 force_visible=row["physical_rhs_visible"]) for row in history]
    result = baseline_stationarity(rows, **kwargs)
    result["force_evaluation"] = "Physical instantaneous RHS mobility*f on effective and visible fields"
    result["maximum_native_gradient_endpoint"] = max(history[-1]["force_effective"]["max_abs"],
                                                      history[-1]["force_visible"]["max_abs"])
    return result
