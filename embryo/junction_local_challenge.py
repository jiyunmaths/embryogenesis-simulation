"""Additive diagnostics for the pinned alpha=1 material; no production integration."""
import numpy as np
from . import interface_contact_reference as base
from . import junction_ternary_stable as stable
from . import junction_ternary as ternary


def decompose(u, sigma, dx, delta):
    c, dc = base.coefficient(u, sigma)
    g, dg = stable.potential(u)
    potential = 3 / delta * (dc * g + c * dg)
    coefficient_force = np.zeros_like(u)
    flux_force = np.zeros_like(u)
    gradient_energy = 0.
    for axis in range(1, u.ndim):
        left = [slice(None)] * u.ndim
        right = left.copy()
        left[axis], right[axis] = slice(None, -1), slice(1, None)
        left, right = tuple(left), tuple(right)
        diff = u[right] - u[left]
        cm, dcm = base.coefficient(.5 * (u[left] + u[right]), sigma)
        square = np.sum(diff**2, axis=0) / dx**2
        gradient_energy += float(np.sum(1.5 * delta * cm * square))
        common = .75 * delta * dcm * square
        flux = 3 * delta * cm * diff / dx**2
        coefficient_force[left] += common
        coefficient_force[right] += common
        flux_force[left] -= flux
        flux_force[right] += flux
    added_energy, added_force = ternary.correction(u, sigma, dx, delta, 1.)
    volume = dx**(u.ndim - 1)
    energies = dict(potential=float(np.sum(3 / delta * c * g)) * volume,
                    gradient=gradient_energy * volume, correction=added_energy)
    forces = dict(potential=potential, gradient_coefficient=coefficient_force,
                  gradient_flux=flux_force, correction=added_force)
    return energies, forces


def insert(u, index, amplitude):
    if u.ndim != 3 or len(u) != 4 or np.any(u[3] != 0):
        raise ValueError('Unseeded four-phase 2D field required')
    if not np.isfinite(amplitude) or not 0 <= amplitude < 1:
        raise ValueError('Insertion amplitude outside [0,1)')
    if len(index) != 2 or any(i < 0 or i >= n for i, n in zip(index, u.shape[1:])):
        raise ValueError('Insertion index outside grid')
    v = u.copy()
    v[(slice(0, 3),) + tuple(index)] *= 1 - amplitude
    v[(3,) + tuple(index)] = amplitude
    return v


def local_slope(u, force, index):
    idx = (slice(None),) + tuple(index)
    q, f = u[idx], force[idx]
    return float(f[3] - q[:3] @ f[:3])


def local_growth(u, force, index):
    idx = (slice(None),) + tuple(index)
    q, f = u[idx], force[idx]
    if np.any(q[:3] >= 1):
        raise ValueError('Growth coefficient singular at pure vertex')
    return float(np.sum(q[:3] / (1-q[:3]) * (f[:3] - f[3])))


def relative_difference(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return float(np.max(abs(a-b) / np.maximum(np.maximum(abs(a), abs(b)), 1e-12)))


def response_class(gains):
    gains = np.asarray(gains)
    return dict(recorded_growth=bool(gains.max() > 1.01),
                final='growth' if gains[-1] > 1.01 else 'decay' if gains[-1] < .99 else 'unresolved')
