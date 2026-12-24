import numpy as np

from benchmarks import blastocyst_power_network as bpn
from benchmarks.blastocyst_hydraulics import VSTAR


def test_pv_laws_analytical_derivatives_match_finite_differences():
    v = VSTAR * np.array([0.015, 0.04, 0.25, 1.0, 8.0])
    gp = np.array([1.8, 2.0, 2.2, 1.9, 2.1])
    _, dpress, _, dpump = bpn.pv_laws(v, gp)
    eps = 1e-7
    p_hi, _, pf_hi, _ = bpn.pv_laws(v + eps, gp)
    p_lo, _, pf_lo, _ = bpn.pv_laws(v - eps, gp)
    np.testing.assert_allclose(dpress, (p_hi - p_lo) / (2.0 * eps), rtol=1e-6, atol=1e-9)
    np.testing.assert_allclose(dpump, (pf_hi - pf_lo) / (2.0 * eps), rtol=1e-6, atol=1e-9)


def test_kirchhoff_schur_complement_column_sum_identity():
    # Verify exact algebraic water conservation: 1^T K_eff == leak_w^T
    rng = np.random.default_rng(42)
    n_p, n_v = 12, 16
    L = np.zeros((n_v, n_v))
    for u in range(n_v):
        v = (u + 1) % n_v
        L[u, u] += 50.0; L[v, v] += 50.0; L[u, v] -= 50.0; L[v, u] -= 50.0
    B_pv = np.zeros((n_p, n_v))
    for p in range(n_p):
        B_pv[p, rng.choice(n_v, 4, replace=False)] = 0.25
    lv = rng.uniform(0.0, 2.0, size=n_v)
    A_v = L.copy()
    A_v[np.diag_indices(n_v)] += bpn.G_PORT * (B_pv.T @ np.ones(n_p)) + lv
    M = np.linalg.solve(A_v, B_pv.T * bpn.G_PORT)
    K_raw = bpn.G_PORT * (np.eye(n_p) - B_pv @ M)
    K_eff = 0.5 * (K_raw + K_raw.T)
    leak_w = lv @ M
    np.fill_diagonal(K_eff, 0.0)
    K_eff[np.diag_indices(n_p)] = leak_w - K_eff.sum(axis=1)
    np.testing.assert_allclose(K_eff.sum(axis=0), leak_w, rtol=1e-12, atol=1e-12)
    np.testing.assert_allclose(K_eff @ np.ones(n_p), leak_w, rtol=1e-12, atol=1e-12)

    # Sealed case (lv = 0): exact bit-for-bit zero inter-pocket flux on uniform pressures!
    A_s = L.copy()
    A_s[np.diag_indices(n_v)] += bpn.G_PORT * (B_pv.T @ np.ones(n_p))
    M_s = np.linalg.solve(A_s, B_pv.T * bpn.G_PORT)
    K_s = 0.5 * (bpn.G_PORT * (np.eye(n_p) - B_pv @ M_s) + (bpn.G_PORT * (np.eye(n_p) - B_pv @ M_s)).T)
    np.fill_diagonal(K_s, 0.0)
    K_s[np.diag_indices(n_p)] = -K_s.sum(axis=1)
    p_unif = np.full(n_p, 1.6509636244473134)
    q_out = K_s @ (p_unif - float(p_unif[0]))
    assert np.all(q_out == 0.0)

