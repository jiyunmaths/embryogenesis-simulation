"""Cheap rigid-planar contact potentials; no three-dimensional evolution.

Two prescribed opposing logistic interfaces are translated, not relaxed. Their
interaction energy per area is integrated in one dimension.  These curves
explain the coefficient controls and the distinction between binding and
intersecting phase=.5 contours. They do not predict a relaxed contact angle,
cell shape, biological adhesion, or a three-dimensional steady state.
"""
from __future__ import annotations

from functools import lru_cache
import math

import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit


SCHEMA = "rigid-planar-contact-potential-v1"
QUADRATURE = dict(epsabs=1e-12, epsrel=1e-11, limit=200, norm="max")


def _finite(value, name, *, positive=False, nonnegative=False):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f"Finite {name} required")
    value = float(value)
    if (not np.isfinite(value) or (positive and value <= 0) or
            (nonnegative and value < 0)):
        raise ValueError(f"Finite {'positive ' if positive else 'nonnegative ' if nonnegative else ''}{name} required")
    return value


@lru_cache(maxsize=4096)
def _basis(gap, width):
    """Unit-coefficient energy and separation derivatives on z=x/l.

    The returned terms already include dx=l*dz for energy. Derivatives include
    the cancelling 1/l from differentiating each profile with respect to gap.
    A 32-unit tail beyond both interfaces makes omitted overlap negligible.
    """
    length = width/math.sqrt(2)
    separation = gap/length
    bound = abs(separation)/2+32.
    def integrand(z):
        p = float(expit(-z-separation/2))
        r = float(expit(z-separation/2))
        product = p*p*r*r
        shells = product*(1-p)**2*(1-r)**2
        return np.array([.5*length*product, -length*shells,
                         -.5*product*(2-p-r), 2*shells*(1-p-r)])
    points = sorted(set((-separation/2, 0., separation/2)))
    value, _ = quad_vec(integrand, -bound, bound, points=points, **QUADRATURE)
    return tuple(float(v) for v in value)


def pair_state(gap, interface_width, adhesion, repulsion):
    """Return interaction energy/area, its derivative and outward force/area.

    E_pair = integral [(repulsion/2)*phi1^2*phi2^2 - adhesion*q1*q2] dx.
    Positive force=-dE/dd increases the separation; negative force attracts.
    The separated reference is E_pair(d=infinity)=0.
    """
    gap = _finite(gap, "gap")
    width = _finite(interface_width, "interface_width", positive=True)
    adhesion = _finite(adhesion, "adhesion", nonnegative=True)
    repulsion = _finite(repulsion, "repulsion", nonnegative=True)
    rep_energy, adh_energy, rep_derivative, adh_derivative = _basis(gap, width)
    energy = repulsion*rep_energy+adhesion*adh_energy
    derivative = repulsion*rep_derivative+adhesion*adh_derivative
    return dict(gap=gap, energy_per_area=energy, derivative_per_area=derivative,
                separating_force_per_area=-derivative,
                repulsion_energy_per_area=repulsion*rep_energy,
                adhesion_energy_per_area=adhesion*adh_energy)


def zero_gap_identities(interface_width, adhesion, repulsion):
    """Exact complementary-profile identities, independent of quadrature."""
    width = _finite(interface_width, "interface_width", positive=True)
    adhesion = _finite(adhesion, "adhesion", nonnegative=True)
    repulsion = _finite(repulsion, "repulsion", nonnegative=True)
    return dict(energy_per_area=width/math.sqrt(2)*(repulsion/12-adhesion/140),
                derivative_per_area=-repulsion/12,
                separating_force_per_area=repulsion/12)


def _branch(record, width, gamma, gaps, bounds):
    adhesion = _finite(record["adhesion"], "adhesion", nonnegative=True)
    repulsion = _finite(record["repulsion"], "repulsion", nonnegative=True)
    sigma = gamma*width*math.sqrt(2)/6
    def state(gap):
        return pair_state(float(gap), width, adhesion, repulsion)
    def energy(gap):
        return state(gap)["energy_per_area"]
    def derivative(gap):
        return state(gap)["derivative_per_area"]
    states = [state(gap) for gap in gaps]
    roots = []
    for left, right, a, b in zip(gaps[:-1], gaps[1:], states[:-1], states[1:]):
        da, db = a["derivative_per_area"], b["derivative_per_area"]
        if da*db < 0:
            roots.append(float(brentq(derivative, float(left), float(right),
                                     xtol=1e-13, rtol=1e-12)))
        elif da == 0 and bounds[0] < left < bounds[1]:
            roots.append(float(left))
    extrema = []
    for point in sorted(set(roots)):
        delta = max(width*1e-5, (bounds[1]-bounds[0])*1e-8)
        before, after = derivative(point-delta), derivative(point+delta)
        kind = "minimum" if before < 0 < after else "maximum" if before > 0 > after else "flat"
        extrema.append(dict(state(point), kind=kind, stationary=True))
    optimized = minimize_scalar(energy, bounds=bounds, method="bounded",
                                options=dict(xatol=1e-12, maxiter=200))
    choices = [(bounds[0], "lower_boundary"), (bounds[1], "upper_boundary")]
    choices += [(r["gap"], "bracketed_extremum") for r in extrema]
    if optimized.success:
        choices.append((float(optimized.x), "bounded_search"))
    best_gap, source = min(choices, key=lambda item: energy(item[0]))
    minimum = state(best_gap)
    boundary = source in ("lower_boundary", "upper_boundary")
    near_root = any(abs(best_gap-point) <= 1e-6*width for point in roots)
    minimum.update(source=source, boundary_minimum=boundary,
        stationary=bool(not boundary and near_root), gap_over_width=best_gap/width,
        has_attractive_well=minimum["energy_per_area"] < 0.,
        well_depth_below_zero=max(0., -minimum["energy_per_area"]),
        depth_relative_to_two_free_surfaces=max(0., -minimum["energy_per_area"])/(2*sigma),
        separated_reference_energy_per_area=0.,
        interpretation=("Minimum over the declared gap interval for rigid profiles. "
                        "A boundary minimum is not a stationary bound state."))
    numerical_zero = state(0.)
    analytic_zero = zero_gap_identities(width, adhesion, repulsion)
    return dict(key=record["key"], adhesion=adhesion, repulsion=repulsion,
        curve={name:[s[name] for s in states] for name in states[0]},
        zero_gap=dict(numerical=numerical_zero, analytic=analytic_zero,
            energy_absolute_error=abs(numerical_zero["energy_per_area"]-analytic_zero["energy_per_area"]),
            derivative_absolute_error=abs(numerical_zero["derivative_per_area"]-analytic_zero["derivative_per_area"])),
        extrema=extrema, minimum=minimum,
        bounded_optimizer=dict(success=bool(optimized.success), evaluations=int(optimized.nfev),
                               gap=float(optimized.x), energy_per_area=float(optimized.fun)))


def evaluate_panel(config):
    """Return JSON-compatible diagnostics for registered coefficient branches.

    Config requires ``branches`` records with key/adhesion/repulsion, a positive
    ``interface_width``, ``surface_tension`` and ``radius``. Optional
    ``static_gap_range`` is [minimum, maximum] in physical model length and
    defaults to [-radius, 2*radius]. ``static_samples`` defaults to 121.
    No files are read or written and no mechanical trajectories are integrated.
    """
    width = _finite(config["interface_width"], "interface_width", positive=True)
    gamma = _finite(config["surface_tension"], "surface_tension", positive=True)
    radius = _finite(config["radius"], "radius", positive=True)
    bounds = tuple(_finite(v, "gap bound") for v in config.get("static_gap_range", (-radius, 2*radius)))
    if len(bounds) != 2 or not bounds[0] < 0 < bounds[1]:
        raise ValueError("Gap interval must have two ordered finite bounds straddling zero")
    samples = config.get("static_samples", 121)
    if isinstance(samples, (bool, np.bool_)) or not isinstance(samples, (int, np.integer)) or samples < 21:
        raise ValueError("At least 21 integer static samples required")
    records = config["branches"]
    if not isinstance(records, list) or not records or len({r["key"] for r in records}) != len(records):
        raise ValueError("Nonempty uniquely keyed branch records required")
    gaps = np.unique(np.r_[np.linspace(*bounds, int(samples)), 0.])
    branches = {record["key"]:_branch(record, width, gamma, gaps, bounds) for record in records}
    return dict(schema=SCHEMA, interface_width=width, surface_tension=gamma,
        radius=radius, logistic_length=width/math.sqrt(2), gap_range=list(bounds),
        continuum_free_surface_sigma=gamma*width*math.sqrt(2)/6,
        quadrature=dict(method="adaptive vector quadrature on z=x/(epsilon/sqrt(2))",
            tail_margin=32., **QUADRATURE),
        definitions=dict(phi1="expit(-(x+gap/2)/(epsilon/sqrt(2)))",
            phi2="expit((x-gap/2)/(epsilon/sqrt(2)))", q="phi^2*(1-phi)^2",
            energy="integral [(repulsion/2)*phi1^2*phi2^2-adhesion*q(phi1)*q(phi2)] dx",
            force="-d(energy_per_area)/d(gap); positive means increasing separation"),
        units=dict(gap="model_length", energy_per_area="model_energy/model_length^2",
            derivative_per_area="model_energy/model_length^3",
            separating_force_per_area="model_energy/model_length^3"),
        separated_reference_energy_per_area=0., branches=branches,
        interpretation=("Prescribed rigid planar profiles only. Surface and volume self-energies "
            "are invariant under this translation and omitted. A negative potential well at "
            "positive gap can support diffuse binding without phase=.5 contour intersection. "
            "These curves do not predict relaxed 3D shapes, contact angles or biological adhesion."))
