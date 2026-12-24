"""Conservative ligand exchange on a declared fixed-length, unit-area ring.

Capacities equal widths because the cross-section is one. This is an idealized
one-dimensional compartment model, with no inferred cell contacts or medium.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import expm


def _arrays(capacities, edge_conductances=None):
    v = np.asarray(capacities, dtype=float)
    if v.ndim != 1 or len(v) < 3 or not np.isfinite(v).all() or (v <= 0).any():
        raise ValueError('At least three positive finite ring capacities required')
    if edge_conductances is None:
        return v
    g = np.asarray(edge_conductances, dtype=float)
    if g.shape != v.shape or not np.isfinite(g).all() or (g < 0).any():
        raise ValueError('One nonnegative finite conductance per cyclic face required')
    return v, g


def ring_geometry(capacities, diffusivity=.0825):
    """Return geometry and Δ=−M⁻¹K; edge i joins i to (i+1) modulo n."""
    v = _arrays(capacities)
    if not np.isfinite(diffusivity) or diffusivity < 0:
        raise ValueError('Nonnegative finite diffusivity required')
    n = len(v)
    distances = (v + np.roll(v, -1)) / 2
    g = diffusivity / distances
    K = np.zeros((n, n))
    i, j = np.arange(n), (np.arange(n)+1) % n
    K[i, j] = -g
    K[j, i] = -g
    K[i, i] = g + np.roll(g, 1)
    laplacian = -K / v[:, None]
    symmetric = K / np.sqrt(v[:, None]*v[None, :])
    return dict(widths=v.copy(), centers=np.cumsum(v)-v/2,
                face_distances=distances, edge_conductances=g,
                K=K, laplacian=laplacian, length=float(v.sum()), area=1.,
                transport_eigenvalues=-np.linalg.eigvalsh(symmetric)[::-1])


def conservative_flow(F, capacities, edge_conductances):
    """Concentration rate from paired face fluxes, without a degree divisor.

    Geometry is validated once by ring_geometry before stepping. A positive
    face value is an influx into i from i+1; each face is counted with opposite
    signs in its two adjacent amount balances.
    """
    F, v, g = np.asarray(F), np.asarray(capacities), np.asarray(edge_conductances)
    if F.ndim < 1 or F.shape[-1] != len(v) or g.shape != v.shape:
        raise ValueError('Concentration and ring geometry dimensions differ')
    face = g * (np.roll(F, -1, axis=-1) - F)
    return (face - np.roll(face, 1, axis=-1)) / v


def cfl_number(capacities, edge_conductances, dt, decay=.0825):
    """Largest explicit Euler loss fraction, including ligand degradation."""
    v, g = _arrays(capacities, edge_conductances)
    if not np.isfinite([dt, decay]).all() or dt <= 0 or decay < 0:
        raise ValueError('Positive timestep and nonnegative decay required')
    return float(np.max(dt*(decay+(g+np.roll(g, 1))/v)))


def geometry_receipt(capacities, diffusivity, timesteps, decay):
    """Serializable pre-outcome matrices, distances and positivity bounds."""
    geometry = ring_geometry(capacities, diffusivity)
    result = {key: value.tolist() if isinstance(value, np.ndarray) else value
              for key, value in geometry.items()}
    v, g, K, L = (geometry[key] for key in
                   ['widths', 'edge_conductances', 'K', 'laplacian'])
    result['cfl_numbers'] = [cfl_number(v, g, dt, decay) for dt in timesteps]
    result['row_sum_error'] = float(abs(L.sum(1)).max())
    result['mass_weighted_column_sum_error'] = float(abs(v@L).max())
    result['K_symmetry_error'] = float(abs(K-K.T).max())
    result['weighted_symmetry_error'] = float(abs(v[:, None]*L-(v[:, None]*L).T).max())
    return result


def manufactured_convergence(diffusivity=.0825, length=16., time=2., sizes=(16, 32, 64, 128)):
    """Pure linear diffusion audit; no regulatory trajectories or fitted scales.

    Start with exact sinusoidal cell averages. The continuum heat equation on
    a periodic interval gives their exact later averages. Matrix exponentials
    avoid conflating spatial and temporal errors in this manufactured check.
    Alternating widths test global convergence on the declared .45/.55 mesh
    family; this does not assert pointwise second order at abrupt width changes.
    """
    rows = []
    wave = 2*np.pi/length
    for kind in ['uniform', 'alternating']:
        errors, budgets, minima = [], [], []
        for n in sizes:
            if n % 2:
                raise ValueError('Even manufactured mesh sizes required')
            widths = np.full(n, length/n) if kind == 'uniform' else np.tile([.45, .55], n//2)*(2*length/n)
            geometry = ring_geometry(widths, diffusivity)
            faces = np.r_[0., np.cumsum(widths)]
            means = (np.cos(wave*faces[:-1])-np.cos(wave*faces[1:]))/(wave*widths)
            initial = 1 + .2*means
            exact = 1 + .2*np.exp(-diffusivity*wave**2*time)*means
            solved = expm(time*geometry['laplacian'])@initial
            errors.append(float(np.sqrt(np.sum(widths*(solved-exact)**2)/length)))
            budgets.append(float(abs(widths@solved-widths@initial)))
            minima.append(float(solved.min()))
        orders = np.log2(np.asarray(errors[:-1])/errors[1:])
        rows.append(dict(mesh=kind, sizes=list(sizes), errors=errors,
                         orders=orders.tolist(),
                         strict_all_pairs_second_order=bool((orders >= 1.8).all()),
                         last_two_pairs_second_order=bool((orders[-2:] >= 1.8).all()),
                         mass_errors=budgets, minimum_concentrations=minima))
    return rows
