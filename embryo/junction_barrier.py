"""Experimental four-phase overlap penalty; no production or baseline mutation."""
import numpy as np
from . import interface_contact_reference as reference


def prefactor(sigma, delta, strength):
    s = reference.validate_tensions(sigma)
    if s.shape != (4, 4):
        raise ValueError('This candidate is defined for exactly four phases')
    if not np.isfinite([delta, strength]).all() or delta <= 0 or strength < 0:
        raise ValueError('Positive length and nonnegative finite strength required')
    return 3 * strength * float(np.mean(s[np.triu_indices(4, 1)])) / delta


def correction(u, sigma, dx, delta, strength):
    u = np.asarray(u, dtype=float)
    if u.ndim < 2 or u.shape[0] != 4 or not np.isfinite(u).all():
        raise ValueError('Finite four-phase field required')
    if not np.isfinite(dx) or dx <= 0:
        raise ValueError('Positive finite grid spacing required')
    # Unconstrained derivatives are intentionally available for verification.
    scale = prefactor(sigma, delta, strength)
    force = np.empty_like(u)
    for i in range(4):
        force[i] = scale * np.prod(np.delete(u, i, axis=0), axis=0)
    energy = scale * float(np.sum(np.prod(u, axis=0))) * dx ** (u.ndim - 1)
    return energy, force


def energy_force(u, sigma, dx, delta, strength):
    added, derivative = correction(u, sigma, dx, delta, strength)
    energy, force = reference.energy_force(u, sigma, dx, delta)
    return energy + added, force + derivative


def insertion_polynomial(u, q, eta, sigma, dx, delta, strength):
    if np.any(u[3] != 0):
        raise ValueError('Unseeded four-phase field required')
    return (prefactor(sigma, delta, strength) * dx ** (u.ndim - 1)
            * float(np.sum(eta * q * (1 - eta * q) ** 3 * np.prod(u[:3], axis=0))))


def local_response(u, force):
    """Directional slope density and infinitesimal extra-phase growth coefficient."""
    if np.any(u[3] != 0):
        raise ValueError('Unseeded four-phase field required')
    slope = force[3] - np.sum(u[:3] * force[:3], axis=0)
    growth = np.zeros_like(slope)
    for i in range(3):
        if np.any(u[i] >= 1):
            raise ValueError('Pure-vertex mobility limit is singular')
        growth += u[i] / (1 - u[i]) * (force[i] - force[3])
    return slope, growth
