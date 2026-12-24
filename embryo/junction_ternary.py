"""Experimental ternary-overlap correction, separate from production mechanics."""
from itertools import combinations
import numpy as np
from . import interface_contact_reference as reference
from .junction_barrier import prefactor, local_response


def correction(u, sigma, dx, delta, strength):
    u = np.asarray(u, dtype=float)
    if u.ndim < 2 or u.shape[0] != 4 or not np.isfinite(u).all():
        raise ValueError('Finite four-phase field required')
    if not np.isfinite(dx) or dx <= 0:
        raise ValueError('Positive finite spacing required')
    scale = prefactor(sigma, delta, strength)
    density = np.zeros(u.shape[1:]); force = np.zeros_like(u)
    for i, j, k in combinations(range(4), 3):
        density += u[i]*u[j]*u[k]
        force[i] += u[j]*u[k]
        force[j] += u[i]*u[k]
        force[k] += u[i]*u[j]
    return scale * float(density.sum()) * dx**(u.ndim-1), scale * force


def energy_force(u, sigma, dx, delta, strength):
    added, derivative = correction(u, sigma, dx, delta, strength)
    energy, force = reference.energy_force(u, sigma, dx, delta)
    return energy+added, force+derivative


def insertion_polynomial(u, q, eta, sigma, dx, delta, strength):
    """Total added energy at a proportionally perturbed unseeded state."""
    if np.any(u[3] != 0):
        raise ValueError('Unseeded four-phase field required')
    a, b, c = u[:3]; r = eta*q
    density = (1-r)**3*a*b*c + r*(1-r)**2*(a*b+a*c+b*c)
    return prefactor(sigma,delta,strength) * float(density.sum()) * dx**(u.ndim-1)


def added_slope_density(u, sigma, delta, strength):
    if np.any(u[3] != 0):
        raise ValueError('Unseeded four-phase field required')
    a,b,c = u[:3]
    return prefactor(sigma,delta,strength)*(a*b+a*c+b*c-3*a*b*c)
