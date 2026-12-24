import hashlib
import json

import numpy as np

from benchmarks import blastocyst_moving_lumen_icm as bml
from benchmarks.blastocyst_power_network import ENV_NORMALS, occupancy_axis_ratio, stream_phase_moments
from embryo.extracellular_amount import AmountRegulatoryNetwork
from embryo.reporting import write_json


def test_commitment_requires_the_same_cells_to_keep_their_labels():
    times = np.array([0.0, 0.5, 1.0, 1.5])
    labels = np.array([
        [1, -1, 1, -1, 0],
        [-1, -1, 1, -1, 0],
        [1, -1, 1, 0, 0],
        [1, -1, 1, -1, 0],
    ])
    assert bml.persistent_commitment(times, labels) == (1.5, [1.0, 0.0, 0.0, 1.5, None])
    labels[-1, 3] = 0
    assert bml.persistent_commitment(times, labels) == (None, [1.0, 0.0, 0.0, None, None])


def test_all_censored_commitments_are_reportable(tmp_path):
    result = bml.commitment_aggregate([None, None])
    assert result == dict(n_histories=2, n_reached_commitment=0, n_right_censored=2, mean_t_commit=None)
    assert bml.commitment_aggregate([None, 0.0, 10.0])['mean_t_commit'] == 5.0
    output = tmp_path / 'summary.json'
    write_json(output, result)
    assert '"mean_t_commit": null' in output.read_text()


def _seven_compartment_fixture():
    cell_sites = 0.45 * np.array([
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ])
    lumen_site = np.array([[0.18, 0.12, -0.09]])
    sites = np.vstack((cell_sites, lumen_site))
    center0 = np.zeros(3)
    env_offsets = np.full(len(ENV_NORMALS), 0.85)
    shares = np.r_[np.full(6, 0.82 / 6.0), 0.18]
    return sites, shares, center0, env_offsets


def test_streaming_phase_moments_matches_dense_in_memory_computation(tmp_path):
    rng = np.random.default_rng(7)
    n_cells, ngrid, ext = 4, 16, 2.0
    dx = 2.0 * ext / ngrid
    coords1d = -ext + (np.arange(ngrid) + 0.5) * dx
    X, Y, Z = np.meshgrid(coords1d, coords1d, coords1d, indexing='ij')

    phi = rng.uniform(0.0, 0.6, size=(n_cells, ngrid, ngrid, ngrid)).astype(np.float32)
    carry = rng.normal(0.0, 1e-4, size=(n_cells, ngrid, ngrid, ngrid)).astype(np.float64)
    ph = phi.astype(np.float64) + carry
    occ = ph * ph * (3.0 - 2.0 * ph)
    vols_ref = occ.sum(axis=(1, 2, 3)) * (dx ** 3)
    sites_ref = np.column_stack([(occ * A).sum(axis=(1, 2, 3)) * (dx ** 3) / vols_ref for A in (X, Y, Z)])
    ar_ref = occupancy_axis_ratio(occ.sum(axis=0), X, Y, Z)
    sha_ref = hashlib.sha256(phi.tobytes()).hexdigest()

    ckpt = tmp_path / 'synthetic_latest.npz'
    np.savez(
        ckpt,
        ids=np.arange(10, 10 + n_cells),
        metadata=json.dumps({'time': 24.0, 'config': {'seed': 1, 'grid': ngrid, 'extent': ext}}),
        reg_v=vols_ref,
        reg_g=np.zeros((n_cells, n_cells)),
        reg_metadata=json.dumps({'config': {'eta': 0.1, 'theta': 0.5}}),
        reg_q=0.1 * vols_ref,
        reg_u=0.05 * vols_ref,
        reg_initial_ligand=np.full(n_cells, 0.9),
        phi=phi,
        phase_carry=carry,
    )

    st = stream_phase_moments(ckpt)
    assert st['phi_sha'] == sha_ref
    np.testing.assert_allclose(st['vols'], vols_ref, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(st['sites'], sites_ref, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(st['ext_axis_ratio'], ar_ref, rtol=1e-14, atol=1e-14)


def test_adjoint_site_gradient_matches_unpruned_full_newton_finite_differences():
    sites, shares, center0, env_offsets = _seven_compartment_fixture()
    geom = bml.constrain_compartments(sites, shares, center0, ENV_NORMALS, env_offsets, tol=1e-12)
    assert geom is not None
    assert geom['rel_vol_err'] < 1e-11
    assert geom['recip_err'] < 1e-13

    icm_idx = np.array([0, 2, 4])
    rho = np.array([0.75, -0.80, 0.25])
    T_mat = bml.build_tension_matrix(6, icm_idx, rho)
    W_vec = np.r_[np.full(6, bml.WALL_CELL), bml.WALL_CAV]

    grad_adj = bml.adjoint_site_gradient(sites, geom, ENV_NORMALS, T_mat, W_vec, eps=1e-6)

    fd_eps = 2e-5
    grad_fd = np.zeros_like(sites)
    for i in range(len(sites)):
        for ax in range(3):
            ds = np.zeros_like(sites)
            ds[i, ax] = fd_eps
            gp = bml.constrain_compartments(sites + ds, shares, center0, ENV_NORMALS, env_offsets, geom['weights'], tol=1e-12)
            gm = bml.constrain_compartments(sites - ds, shares, center0, ENV_NORMALS, env_offsets, geom['weights'], tol=1e-12)
            ep = bml.interfacial_energy(gp, T_mat, W_vec)
            em = bml.interfacial_energy(gm, T_mat, W_vec)
            grad_fd[i, ax] = (ep - em) / (2.0 * fd_eps)

    np.testing.assert_allclose(grad_adj, grad_fd, rtol=2e-4, atol=1e-6)

    s_next, g_next, dE = bml.relax_step(sites, geom, shares, center0, ENV_NORMALS, env_offsets, T_mat, W_vec)
    assert dE > 0.0
    assert g_next['rel_vol_err'] < 1e-10
    assert not np.allclose(s_next, sites)


def test_augmented_luminal_dilution_jacobian_and_exact_mass_balance():
    n_icm = 4
    vols = np.array([0.85, 0.92, 1.05, 0.98])
    g_cc = np.array([
        [0.0, 0.18, 0.12, 0.0],
        [0.18, 0.0, 0.15, 0.10],
        [0.12, 0.15, 0.0, 0.20],
        [0.0, 0.10, 0.20, 0.0],
    ])
    sec = 0.10 * vols
    up = 0.05 * vols

    def make_net(v_cav: float, theta_lum: float):
        caps = np.r_[0.1 * vols, 0.1 * v_cav]
        g_ext = np.zeros((n_icm + 1, n_icm + 1))
        g_ext[:n_icm, :n_icm] = g_cc
        g_lum = np.array([0.14, 0.11, 0.0, 0.09])
        g_ext[:n_icm, n_icm] = g_ext[n_icm, :n_icm] = g_lum
        b_dec = np.r_[np.full(n_icm, 0.5), theta_lum]
        return AmountRegulatoryNetwork(vols, caps, g_ext, np.arange(n_icm), sec, up, b_dec, 0.45)

    net1 = make_net(0.40, theta_lum=0.0)
    c0 = np.r_[np.array([1.8, 2.4, 2.1, 1.9]), np.array([0.6, 0.4, 0.5, 0.55]), np.full(n_icm, 0.9), 0.15]
    a0 = net1.amounts(c0)
    y_aug0 = np.r_[a0, 0.0, 0.0, 0.0]

    J_ana = bml.augmented_jacobian(net1, y_aug0)
    eps = 1e-7
    J_fd = np.zeros_like(J_ana)
    for k in range(len(y_aug0)):
        dy = np.zeros_like(y_aug0)
        dy[k] = eps
        J_fd[:, k] = (bml.augmented_rhs(net1, y_aug0 + dy) - bml.augmented_rhs(net1, y_aug0 - dy)) / (2.0 * eps)
    np.testing.assert_allclose(J_ana, J_fd, rtol=1e-6, atol=1e-8)

    _, ys1 = bml.integrate_epoch(net1, y_aug0, 0.0, 3.0, np.array([0.0, 1.5, 3.0]), 'Radau', 1e-10, 1e-12)
    y_mid = ys1[:, -1].copy()
    dim = 2 * net1.n + net1.m
    c_before = net1.concentrations(y_mid[:dim])

    net2 = make_net(1.20, theta_lum=0.5)
    c_after = net2.concentrations(y_mid[:dim])
    np.testing.assert_allclose(c_after[-1], c_before[-1] / 3.0, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(net2.amounts(c_after), y_mid[:dim], rtol=1e-14, atol=1e-14)

    _, ys2 = bml.integrate_epoch(net2, y_mid, 3.0, 3.0, np.array([0.0, 1.5, 3.0]), 'Radau', 1e-10, 1e-12)
    y_end = ys2[:, -1]
    q0_tot = float(a0[2 * n_icm : dim].sum())
    q_end_tot = float(y_end[2 * n_icm : dim].sum())
    lhs = q_end_tot - q0_tot
    rhs = float(y_end[dim] - y_end[dim + 1] - y_end[dim + 2])
    np.testing.assert_allclose(lhs, rhs, rtol=1e-11, atol=1e-11)
