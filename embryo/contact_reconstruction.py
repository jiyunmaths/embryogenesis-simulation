"""Conditional inversion of a two-cell product-logistic measurement profile.

This additive benchmark candidate is not a production contact estimator.  It
assumes an axisymmetric cylindrical tissue profile and parallel logistic cell
profiles with known interface width.  Agreement with fields from that same
profile family establishes numerical inversion only, not contact identification
for arbitrary evolving phase fields or extracellular ligand transport.

The public API receives fields, sampled axes and epsilon, never fixture labels,
true radii, true gaps or reference faces.  All gates and sampling choices are
fixed below; there is one deterministic optimizer start and no threshold sweep.
"""

from __future__ import annotations

import hashlib
import json

import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit


PROFILE_ID = "product-logistic-cylinder-v1"
SAMPLING_SEED = 20261109
TRAIN_COUNT = 4096
HOLDOUT_COUNT = 8192
SUPPORT_THRESHOLD = 0.01
RMS_TOLERANCE = 1e-7
MAX_TOLERANCE = 1e-6
SINGULAR_VALUE_RATIO_MIN = 1e-8
SIMPLEX_TOLERANCE = 1e-10
GAP_NUMERICAL_TOLERANCE_OVER_EPSILON = 1e-4
MAX_NFEV = 200
OPTIMIZER_TOLERANCE = 1e-11
FULL_SUPPORT_CHUNK = 65536


def protocol():
    """Return the fixed candidate specification for a prospective manifest."""
    return dict(
        profile_id=PROFILE_ID,
        known_metadata=["sampled axes", "epsilon"],
        input_phases=["cell_1", "cell_2", "medium"],
        sampling_seed=SAMPLING_SEED,
        train_count=TRAIN_COUNT,
        holdout_count=HOLDOUT_COUNT,
        disjoint_samples=True,
        support="cell_1 + cell_2 > 0.01",
        support_threshold=SUPPORT_THRESHOLD,
        rms_tolerance=RMS_TOLERANCE,
        maximum_tolerance=MAX_TOLERANCE,
        residual_gates=["heldout", "full_support"],
        scaled_jacobian_singular_value_ratio_min=SINGULAR_VALUE_RATIO_MIN,
        simplex_tolerance=SIMPLEX_TOLERANCE,
        gap_numerical_tolerance_over_epsilon=GAP_NUMERICAL_TOLERANCE_OVER_EPSILON,
        optimizer="scipy.optimize.least_squares(method='trf', jac='2-point')",
        max_nfev=MAX_NFEV,
        ftol=OPTIMIZER_TOLERANCE,
        xtol=OPTIMIZER_TOLERANCE,
        gtol=OPTIMIZER_TOLERANCE,
        starts=1,
        initial_gap_over_epsilon=1.0,
        normal_chart_bounds=[-3.0, 3.0],
        radius_bounds="[2*dx, 0.9*minimum sampled-axis span]",
        gap_bounds="[0, 8*epsilon]",
        center_bounds="sampled-axis endpoints",
        parameter_scale="[epsilon, epsilon, epsilon, 1, 1, 0.2, epsilon]",
        disk_margin_grid_spacings=2.0,
        minimum_support_count=TRAIN_COUNT + HOLDOUT_COUNT,
        input_spacing="uniform, equal across three strictly increasing axes",
        full_support_chunk=FULL_SUPPORT_CHUNK,
        uncertainty_scope=(
            "gap tolerance is a numerical decision convention for a noiseless "
            "specified profile, not biological resolution or a confidence interval"
        ),
    )


def _digest(array):
    return hashlib.sha256(np.ascontiguousarray(array).tobytes()).hexdigest()


def _points(indices, axes, shape):
    ijk = np.unravel_index(indices, shape)
    return np.column_stack([axes[j][ijk[j]] for j in range(3)])


def _normal(parameters, n0, basis):
    vector = n0 + parameters[3] * basis[0] + parameters[4] * basis[1]
    return vector / np.linalg.norm(vector)


def _predict(parameters, points, epsilon, n0, basis):
    normal = _normal(parameters, n0, basis)
    relative = points - parameters[:3]
    axial = relative @ normal
    transverse_squared = np.einsum("ij,ij->i", relative, relative) - axial**2
    radial = np.sqrt(np.maximum(0.0, transverse_squared))
    coefficient = np.sqrt(2.0) / epsilon
    tissue = expit(coefficient * (parameters[5] - radial))
    gap = parameters[6]
    return np.column_stack([
        tissue * expit(coefficient * (axial - gap / 2.0)),
        tissue * expit(coefficient * (-axial - gap / 2.0)),
    ])


def _metrics(residual):
    return dict(rms=float(np.sqrt(np.mean(residual**2))), maximum=float(np.max(np.abs(residual))))


def _unresolved(reason, report):
    return dict(
        status="UNRESOLVED", area=None, conductance_over_P=None,
        reason=reason, **report,
    )


def direct_conductance(result, permeability):
    """Return P times resolved membrane-contact area; never impute uncertainty.

    A zero permeability is allowed, but does not make an unresolved contact
    measurement resolved.  This helper says nothing about extracellular routes.
    """
    if not isinstance(result, dict) or result.get("status") not in ("CONTACT", "GAP"):
        raise ValueError("direct conductance requires a resolved CONTACT or GAP")
    try:
        area = float(result["area"])
        coefficient = float(permeability)
    except (KeyError, TypeError, ValueError, OverflowError) as error:
        raise ValueError("finite area and permeability required") from error
    if not np.isfinite(area) or area < 0:
        raise ValueError("resolved area must be finite and nonnegative")
    if not np.isfinite(coefficient) or coefficient < 0:
        raise ValueError("permeability must be finite and nonnegative")
    if result["status"] == "CONTACT" and area <= 0:
        raise ValueError("CONTACT requires strictly positive area")
    if result["status"] == "GAP" and area != 0:
        raise ValueError("GAP requires exactly zero membrane-contact area")
    conductance = coefficient * area
    if not np.isfinite(conductance):
        raise ValueError("direct conductance overflowed")
    return conductance


def reconstruct(fields, axes, epsilon):
    """Fit one fixed profile and return CONTACT, GAP or UNRESOLVED.

    ``fields`` must contain three finite simplex phases; ``axes`` are three
    uniformly sampled physical coordinate vectors with the same spacing.  A
    resolved GAP means zero *direct membrane-contact* area under this profile
    convention.  It does not imply zero extracellular chemical exchange.
    """
    report = dict(profile_id=PROFILE_ID, protocol=protocol())
    try:
        p = np.asarray(fields, dtype=np.float64)
        coordinates = [np.asarray(a, dtype=np.float64) for a in axes]
        eps = float(epsilon)
    except (TypeError, ValueError, OverflowError) as error:
        return _unresolved("invalid numeric inputs: " + str(error), report)
    if len(coordinates) != 3 or not np.isfinite(eps) or eps <= 0:
        return _unresolved("three sampled axes and positive finite epsilon required", report)
    if any(a.ndim != 1 or len(a) < 2 or not np.isfinite(a).all() for a in coordinates):
        return _unresolved("finite one-dimensional axes with at least two samples required", report)
    spacings = [np.diff(a) for a in coordinates]
    if any(np.any(d <= 0) for d in spacings):
        return _unresolved("sampled axes must be strictly increasing", report)
    dx = float(spacings[0][0])
    if any(not np.allclose(d, dx, rtol=1e-10, atol=1e-12) for d in spacings):
        return _unresolved("equal uniform axis spacing required", report)
    shape = tuple(len(a) for a in coordinates)
    if p.shape != (3,) + shape:
        return _unresolved("expected three phase fields matching the axes", report)
    if not np.isfinite(p).all():
        return _unresolved("phase fields must be finite", report)
    minimum, maximum = float(p.min()), float(p.max())
    simplex_error = float(np.max(np.abs(p.sum(axis=0) - 1.0)))
    report["input_checks"] = dict(minimum=minimum, maximum=maximum, simplex_error=simplex_error)
    if minimum < -SIMPLEX_TOLERANCE or maximum > 1.0 + SIMPLEX_TOLERANCE or simplex_error > SIMPLEX_TOLERANCE:
        return _unresolved("finite simplex gate failed", report)

    # Stable fingerprints permit a separate reader to reproduce sample selection.
    fingerprint = hashlib.sha256()
    fingerprint.update(json.dumps(dict(shape=p.shape, epsilon=eps), sort_keys=True).encode())
    for a in coordinates:
        fingerprint.update(np.ascontiguousarray(a, dtype="<f8").tobytes())
    fingerprint.update(np.ascontiguousarray(p, dtype="<f8").tobytes())
    report["input_fingerprint_sha256"] = fingerprint.hexdigest()
    report["spacing"] = dx
    support = np.flatnonzero((p[0] + p[1]).ravel() > SUPPORT_THRESHOLD)
    report["support_count"] = int(len(support))
    if len(support) < TRAIN_COUNT + HOLDOUT_COUNT:
        return _unresolved("insufficient support for fixed disjoint training and holdout samples", report)
    rng = np.random.default_rng(SAMPLING_SEED)
    selected = rng.choice(support, size=TRAIN_COUNT + HOLDOUT_COUNT, replace=False)
    train_indices, holdout_indices = selected[:TRAIN_COUNT], selected[TRAIN_COUNT:]
    report["sampling"] = dict(
        seed=SAMPLING_SEED,
        support_indices_sha256=_digest(support.astype("<i8")),
        train_indices_sha256=_digest(train_indices.astype("<i8")),
        holdout_indices_sha256=_digest(holdout_indices.astype("<i8")),
        train_count=TRAIN_COUNT, holdout_count=HOLDOUT_COUNT, disjoint=True,
    )
    train_points = _points(train_indices, coordinates, shape)
    holdout_points = _points(holdout_indices, coordinates, shape)
    flat = p[:2].reshape(2, -1)
    observed_train = flat[:, train_indices].T
    observed_holdout = flat[:, holdout_indices].T

    def weighted_center(weights):
        total = float(weights.sum())
        if total <= 0:
            return None
        center = []
        for j, a in enumerate(coordinates):
            marginal = weights.sum(axis=tuple(k for k in range(3) if k != j))
            center.append(float(marginal @ a / total))
        return np.array(center)

    center_1, center_2 = weighted_center(p[0]), weighted_center(p[1])
    center = weighted_center(p[0] * p[1])
    if center_1 is None or center_2 is None or center is None:
        return _unresolved("both cell phases and their profile overlap must have positive weight", report)
    separation = center_1 - center_2
    length = float(np.linalg.norm(separation))
    if length <= 1e-12 * max(dx, eps):
        return _unresolved("cell centroids do not define an initial normal", report)
    n0 = separation / length
    reference = np.eye(3)[int(np.argmin(np.abs(n0)))]
    e1 = np.cross(n0, reference)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n0, e1)
    basis = np.array([e1, e2])
    tissue_weight = observed_train.sum(axis=1)
    relative = train_points - center
    radial_squared = np.maximum(0.0, np.einsum("ij,ij->i", relative, relative) - (relative @ n0)**2)
    initial_radius = float(np.sqrt(2.0 * np.average(radial_squared, weights=tissue_weight)))
    lower = np.r_[[a[0] for a in coordinates], [-3.0, -3.0, 2.0 * dx, 0.0]]
    upper = np.r_[[a[-1] for a in coordinates], [3.0, 3.0, 0.9 * min(a[-1] - a[0] for a in coordinates), 8.0 * eps]]
    if np.any(lower >= upper):
        return _unresolved("sampled domain cannot support the fixed parameter bounds", report)
    initial = np.r_[center, 0.0, 0.0, initial_radius, eps]
    initial = np.minimum(np.maximum(initial, np.nextafter(lower, upper)), np.nextafter(upper, lower))
    scale = np.array([eps, eps, eps, 1.0, 1.0, 0.2, eps])
    report["initialization"] = dict(
        normal=n0.tolist(), normal_basis=basis.tolist(), parameters=initial.tolist(),
        bounds_lower=lower.tolist(), bounds_upper=upper.tolist(), parameter_scale=scale.tolist(),
        parameter_order=["center_x", "center_y", "center_z", "normal_u", "normal_v", "radius", "gap"],
    )

    def residual(parameters):
        return (_predict(parameters, train_points, eps, n0, basis) - observed_train).ravel()

    try:
        fit = least_squares(
            residual, initial, bounds=(lower, upper), method="trf", jac="2-point",
            x_scale=scale, max_nfev=MAX_NFEV,
            ftol=OPTIMIZER_TOLERANCE, xtol=OPTIMIZER_TOLERANCE, gtol=OPTIMIZER_TOLERANCE,
        )
    except (ValueError, FloatingPointError, np.linalg.LinAlgError) as error:
        return _unresolved("optimizer exception: " + str(error), report)
    parameters = fit.x
    normal = _normal(parameters, n0, basis)
    singular = np.linalg.svd(fit.jac * scale[None, :], compute_uv=False)
    singular_ratio = float(singular[-1] / singular[0]) if len(singular) == 7 and singular[0] > 0 else 0.0
    report["fit"] = dict(
        optimizer_success=bool(fit.success), optimizer_status=int(fit.status),
        message=str(fit.message), nfev=int(fit.nfev), njev=int(fit.njev) if fit.njev is not None else None,
        cost=float(fit.cost), optimality=float(fit.optimality), parameters=parameters.tolist(),
        active_mask=fit.active_mask.tolist(), scaled_jacobian_singular_values=singular.tolist(),
        scaled_jacobian_singular_value_ratio=singular_ratio,
        center=parameters[:3].tolist(), normal=normal.tolist(),
        radius=float(parameters[5]), gap=float(parameters[6]), gap_over_epsilon=float(parameters[6] / eps),
    )
    report["training"] = _metrics(fit.fun)
    report["heldout"] = _metrics(_predict(parameters, holdout_points, eps, n0, basis) - observed_holdout)
    sum_squared, support_maximum, count = 0.0, 0.0, 0
    for start in range(0, len(support), FULL_SUPPORT_CHUNK):
        indices = support[start:start + FULL_SUPPORT_CHUNK]
        difference = _predict(parameters, _points(indices, coordinates, shape), eps, n0, basis) - flat[:, indices].T
        sum_squared += float(np.sum(difference**2))
        support_maximum = max(support_maximum, float(np.max(np.abs(difference))))
        count += difference.size
    report["full_support"] = dict(rms=float(np.sqrt(sum_squared / count)), maximum=support_maximum, count=count)
    disk_extent = parameters[5] * np.sqrt(np.maximum(0.0, 1.0 - normal**2))
    low_clearance = parameters[:3] - disk_extent - np.array([a[0] for a in coordinates])
    high_clearance = np.array([a[-1] for a in coordinates]) - parameters[:3] - disk_extent
    disk_margin = float(min(low_clearance.min(), high_clearance.min()))
    report["disk"] = dict(minimum_box_margin=disk_margin, required_box_margin=2.0 * dx)
    gates = dict(
        optimizer_success=bool(fit.success),
        scaled_jacobian_rank=bool(singular_ratio >= SINGULAR_VALUE_RATIO_MIN),
        heldout_residual=bool(report["heldout"]["rms"] <= RMS_TOLERANCE and report["heldout"]["maximum"] <= MAX_TOLERANCE),
        full_support_residual=bool(report["full_support"]["rms"] <= RMS_TOLERANCE and report["full_support"]["maximum"] <= MAX_TOLERANCE),
        disk_inside_domain=bool(disk_margin >= 2.0 * dx),
    )
    report["gates"] = gates
    if not all(gates.values()):
        return _unresolved("; ".join(name for name, passed in gates.items() if not passed), report)
    status = "CONTACT" if parameters[6] <= GAP_NUMERICAL_TOLERANCE_OVER_EPSILON * eps else "GAP"
    area = float(np.pi * parameters[5]**2) if status == "CONTACT" else 0.0
    return dict(status=status, area=area, conductance_over_P=area, reason="all fixed profile gates passed", **report)
