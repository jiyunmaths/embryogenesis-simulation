"""Physical and algebraic qualification of the non-geometric transport control."""
import numpy as np
import pytest
from numpy.testing import assert_allclose

from embryo.division_transport_control import (
    parent_rate_geometry, parent_rate_flow, control_cfl,
)


@pytest.mark.parametrize('fractions', [(0.45, 0.55), (0.5, 0.5), (0.2, 0.8)])
def test_independent_edge_flux_assembly_and_general_family_closure(fractions):
    n, D = 5, .0825
    f = np.asarray(fractions)
    geometry = parent_rate_geometry(n, f, D)
    V = np.tile(f, n)
    G = np.zeros((2*n, 2*n))
    for i in range(n):
        j = (i + 1) % n
        for a in range(2):
            for b in range(2):
                G[2*i+a, 2*j+b] = G[2*j+b, 2*i+a] = f[a]*f[b]*D
        G[2*i, 2*i+1] = G[2*i+1, 2*i] = 2*D
    assert_allclose(geometry['conductance'], G, rtol=0, atol=0)
    K, L = geometry['K'], geometry['laplacian']
    roundoff = 32 * np.finfo(float).eps * max(1., np.linalg.norm(L, np.inf))
    P, R, parent = (geometry[k] for k in
                     ['copy_lift', 'family_average', 'parent_laplacian'])
    assert_allclose(K, K.T, rtol=0, atol=0)
    assert_allclose(V @ L, 0, atol=roundoff)
    assert_allclose(L.sum(1), 0, atol=roundoff)
    assert_allclose(R @ P, np.eye(n), atol=1e-16)
    assert_allclose(L @ P, P @ parent, atol=2e-16)
    assert_allclose(R @ L, parent @ R, atol=2e-16)
    F = np.random.default_rng(581).uniform(.01, .9, size=(3, 2*n))
    flow = parent_rate_flow(F, V, f, D)
    independent = np.zeros_like(F)
    for i in range(2*n):
        for j in range(i+1, 2*n):
            amount_flux = G[i, j] * (F[:, j] - F[:, i])
            independent[:, i] += amount_flux / V[i]
            independent[:, j] -= amount_flux / V[j]
    assert_allclose(flow, independent, atol=3e-16, rtol=1e-14)
    assert_allclose(flow, F @ L.T, atol=3e-16, rtol=1e-14)
    assert_allclose(flow @ R.T, (F @ R.T) @ parent.T, atol=1e-16)


def test_full_spectrum_contains_parent_modes_and_prescribed_sibling_modes():
    g = parent_rate_geometry(16)
    P, R, parent = (g[k] for k in
                     ['copy_lift', 'family_average', 'parent_laplacian'])
    eta = g['sibling_decay_rate']
    assert_allclose(g['laplacian'], P@parent@R-eta*(np.eye(32)-P@R), atol=2e-16)
    expected = np.sort(np.r_[np.linalg.eigvalsh(parent), np.full(16, -eta)])
    assert_allclose(np.sort(g['transport_eigenvalues']), expected, atol=2e-15)
    assert eta == pytest.approx(.8316666666666666)


def test_explicit_positive_update_conserves_amount_and_dissipates_variance():
    g = parent_rate_geometry(16)
    V = g['widths']
    dt = .95 / max(g['loss_rate'])
    rng = np.random.default_rng(1019)
    F = rng.uniform(0, 2, size=(4, 32))
    F[0] = 0
    F[0, 0] = 2
    flow = parent_rate_flow(F, V)
    after = F + dt*flow
    assert (after >= 0).all()
    assert_allclose(after @ V, F @ V, atol=4e-15)
    mean = (F @ V) / V.sum()
    assert (np.sum(V*(after-mean[:, None])**2, 1)
            <= np.sum(V*(F-mean[:, None])**2, 1)+1e-14).all()
    assert control_cfl(g, .00125) < 1
    assert control_cfl(g, 2 / max(g['loss_rate'])) > 1


@pytest.mark.parametrize('fractions', [(0, 1), (.4, .5), (-.1, 1.1), (float('nan'), .5)])
def test_invalid_capacity_partitions_are_rejected(fractions):
    with pytest.raises(ValueError):
        parent_rate_geometry(16, fractions)
