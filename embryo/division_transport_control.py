"""A conservative daughter graph that preserves mother-scale ligand exchange.

This is an algebraic control, not a contact geometry. Cross-mother conductance
is distributed over the four daughter pairs by their capacity fractions. The
physical ring's within-mother conductance is retained.
"""
from __future__ import annotations

import numpy as np

from embryo.growing_local_transport import ring_geometry


def _fractions(fractions):
    f = np.asarray(fractions, dtype=float)
    if (f.shape != (2,) or not np.isfinite(f).all() or (f <= 0).any()
            or abs(f.sum() - 1) > 1e-15):
        raise ValueError('Two positive daughter fractions must sum to one')
    return f


def parent_rate_geometry(mothers, fractions=(.45, .55), diffusivity=.0825):
    """Return full symmetric conductances, conservative Laplacian and maps.

    Parent compartments have unit capacity and unit center distance. This
    restricted control does not apply to arbitrary deformed mother geometries.
    """
    f = _fractions(fractions)
    if not isinstance(mothers, (int, np.integer)) or mothers < 3:
        raise ValueError('At least three unit-capacity mothers required')
    if not np.isfinite(diffusivity) or diffusivity < 0:
        raise ValueError('Finite nonnegative diffusivity required')
    parent = ring_geometry(np.ones(mothers), diffusivity)
    parent_G = -parent['K'].copy()
    np.fill_diagonal(parent_G, 0.)
    G = np.kron(parent_G, np.outer(f, f))
    internal = 2 * diffusivity
    i = 2 * np.arange(mothers)
    G[i, i + 1] = internal
    G[i + 1, i] = internal
    V = np.tile(f, mothers)
    K = np.diag(G.sum(1)) - G
    L = -K / V[:, None]
    P = np.repeat(np.eye(mothers), 2, axis=0)
    R = np.zeros((mothers, 2 * mothers))
    R[np.arange(mothers), i] = f[0]
    R[np.arange(mothers), i + 1] = f[1]
    symmetric = K / np.sqrt(V[:, None] * V[None, :])
    return dict(widths=V, conductance=G, K=K, laplacian=L,
                copy_lift=P, family_average=R,
                parent_laplacian=parent['laplacian'],
                intramother_conductance=internal,
                parent_face_conductance=float(diffusivity),
                sibling_decay_rate=float(2 * diffusivity + internal / np.prod(f)),
                loss_rate=np.diag(K) / V,
                transport_eigenvalues=-np.linalg.eigvalsh(symmetric)[::-1],
                scope='Algebraic mother-rate control; no inferred contact geometry.')


def parent_rate_flow(F, capacities, fractions=(.45, .55), diffusivity=.0825):
    """Fast concentration RHS equal to F @ Δ.T for the declared control.

    Geometry/fractions are validated before stepping. There is no averaging of
    the chemical reaction terms: only ligand transport uses family means.
    """
    F, V = np.asarray(F), np.asarray(capacities)
    if len(V) % 2 or F.shape[-1] != len(V):
        raise ValueError('Interleaved daughter concentrations and capacities required')
    paired = F.reshape(F.shape[:-1] + (len(V) // 2, 2))
    f = np.asarray(fractions)
    mean = np.sum(paired * f, axis=-1)
    neighbor = np.roll(mean, -1, axis=-1) + np.roll(mean, 1, axis=-1)
    external = diffusivity * (neighbor[..., None] - 2 * paired)
    internal = (2 * diffusivity) * (paired[..., ::-1] - paired) / f
    return (external + internal).reshape(F.shape)


def control_cfl(geometry, dt, decay=.0825):
    if not np.isfinite([dt, decay]).all() or dt <= 0 or decay < 0:
        raise ValueError('Positive timestep and nonnegative decay required')
    return float(np.max(dt * (decay + geometry['loss_rate'])))
