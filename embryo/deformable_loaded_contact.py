"""Fixed-bond force-loaded doublet; no separation or contact discovery."""
import numpy as np
from scipy.sparse.linalg import splu


def load_shape(cells, size):
    """Gradient of difference between means of exclusive surface-node z positions."""
    a, b = (np.unique(cell) for cell in cells)
    only_a, only_b = np.setdiff1d(a, b), np.setdiff1d(b, a)
    if not len(only_a) or not len(only_b):
        raise ValueError('both shells require exclusive nodes')
    gradient = np.zeros((size, 3))
    gradient[only_a, 2] = 1. / len(only_a)
    gradient[only_b, 2] = -1. / len(only_b)
    return gradient


def load(t, horizon, enabled):
    if not enabled:
        return 0.
    if not 0 <= t <= horizon:
        raise ValueError('outside prescribed load schedule')
    return 4 * min(t / horizon, 1 - t / horizon)


def flow(model, x, applied_gradient, force):
    """Project gradient of E-Fq with the full consistent drag metric."""
    energy, grad = model.energy_gradient(x)
    volumes, vg = model.volumes_and_gradients(x)
    matrix = model.metric_matrix(x)
    lu = splu(matrix)
    driving = grad - force * applied_gradient
    inv_drive = lu.solve(driving)
    inv_vg = np.asarray([lu.solve(g) for g in vg])
    gram = np.einsum('kij,lij->kl', vg, inv_vg)
    multipliers = np.linalg.solve(gram, np.einsum('kij,ij->k', vg, inv_drive))
    residual = driving - np.einsum('k,kij->ij', multipliers, vg)
    velocity = -model.mobility * lu.solve(residual)
    mv = matrix @ velocity
    return dict(energy=energy, gradient=grad, volume_gradients=vg, volumes=volumes,
                multipliers=multipliers, velocity=velocity,
                dissipation=float(np.sum(velocity * mv) / model.mobility),
                kkt=float(np.max(abs(residual + mv / model.mobility))),
                tangent=float(np.max(abs(np.einsum('kij,ij->k', vg, velocity)))))


def exchange(amounts, volumes, integrated_area):
    """Exact two-cell exchange with area-integrated conductance 0.2 A(t)."""
    m = np.asarray(amounts, dtype=float).copy()
    v = np.asarray(volumes, dtype=float)
    if min(v) <= 0 or integrated_area < 0:
        raise ValueError('invalid compartment volumes or interface area')
    total = m[0] + m[1]
    difference = (m[0] / v[0] - m[1] / v[1]) * np.exp(-.2 * integrated_area * (1 / v[0] + 1 / v[1]))
    m[0] = (total + v[1] * difference) / (1 + v[1] / v[0])
    m[1] = total - m[0]
    return m
