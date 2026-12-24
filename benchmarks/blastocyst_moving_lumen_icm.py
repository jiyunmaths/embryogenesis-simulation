"""Moving-seed 64-cell blastocoel inflation and three-objective ICM N/G/F coupling."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gc
import hashlib
import json
from pathlib import Path
import shutil
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection

from benchmarks.blastocyst_power_network import ENV_NORMALS, M_ENV, stream_phase_moments
from embryo.extracellular_amount import AmountRegulatoryNetwork
from embryo.power_partition import _diagonal_matrix, polygon_area
from embryo.reporting import write_json

PROTOCOL = Path(__file__).resolve().parents[1] / 'docs/blastocyst_moving_lumen_icm_protocol.md'
STAGE4A_SUMMARY = Path(
    '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/'
    'blastocyst-power-network-v3/summary.json'
)
HORIZON = 36.0
N_EPOCHS = 6
EPOCH_DT = HORIZON / N_EPOCHS
SAMPLE_TIMES_PER_EPOCH = np.round(np.arange(0.0, EPOCH_DT + 1e-12, 0.5), 10)
INTACT_FRACS = (0.02, 0.06, 0.12, 0.17, 0.21, 0.25)
REDUCED_FRACS = (0.01, 0.03, 0.06, 0.085, 0.105, 0.125)
THRESHOLDS = ((0.15, 0.85), (0.20, 0.80), (0.25, 0.75))
COMMITMENT_FRACTION = 0.80
LUMEN_WALL_FRACTION_TOL = 1e-8
CLOCKS = {
    'coarse': ('Radau', 1e-7, 1e-9),
    'fine': ('Radau', 1e-9, 1e-11),
}
BDF_CLOCK = ('BDF', 1e-9, 1e-11)

GAMMA_CC0 = 0.70
GAMMA_CAV0 = 0.85
WALL_CELL = 1.00
WALL_CAV = 1.80
C_LUM = 0.35
C_ADH = 0.20
STEP_DT = 0.08
PRUNE_SLACK = 8e-3

ARMS = (
    'no_cavity',
    'reduced_inflation',
    'hydraulics_insulating',
    'luminal_reservoir',
    'luminal_sink',
    'two_way_wetting',
    'two_way_shuffled',
)

_LP_OBJ = np.array([0.0, 0.0, 0.0, -1.0])
_LP_BOUNDS = [(None, None), (None, None), (None, None), (0.0, 10.0)]


def default_history_checkpoints(data_root: Path) -> dict[str, Path]:
    base_h = data_root / 'fresh-spatial-cue-inheritance-v1'
    out = {f'h130{k}': base_h / f'h130{k}/latest.npz' for k in range(1, 7)}
    out['h1307'] = data_root / 'zygote-to-tissue-v2/zero/latest.npz'
    return out


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def polyhedron_moments(verts: np.ndarray, simplices: np.ndarray):
    tris = verts[simplices]
    vc = verts.mean(axis=0)
    d1 = tris[:, 0] - vc
    d2 = tris[:, 1] - vc
    d3 = tris[:, 2] - vc
    tet_v = np.abs(np.einsum('ij,ij->i', d1, np.cross(d2, d3))) / 6.0
    vol = float(tet_v.sum())
    tet_c = 0.25 * (vc[None, :] + tris[:, 0] + tris[:, 1] + tris[:, 2])
    ctr = (tet_v[:, None] * tet_c).sum(axis=0) / max(vol, 1e-30)
    tet_verts = np.stack((np.broadcast_to(vc, tris[:, 0].shape), tris[:, 0], tris[:, 1], tris[:, 2]), axis=1)
    rel_v = tet_verts - tet_c[:, None, :]
    tet_cov = 0.05 * np.einsum('tva,tvb->tab', rel_v, rel_v)
    shift = tet_c - ctr[None, :]
    cov = np.einsum('t,tab->ab', tet_v, tet_cov + np.einsum('ta,tb->tab', shift, shift)) / max(vol, 1e-30)
    return vol, ctr, cov


def cov_axis_ratio(cov: np.ndarray) -> float:
    evals = np.linalg.eigvalsh(0.5 * (cov + cov.T))
    return float(np.sqrt(max(evals[-1], 1e-18) / max(evals[0], 1e-18)))


def fast_power_cell(
    i: int,
    sites: np.ndarray,
    weights: np.ndarray,
    env_normals: np.ndarray,
    env_offsets: np.ndarray,
    keep_others: np.ndarray | None = None,
    keep_env: np.ndarray | None = None,
    interior_hint: np.ndarray | None = None,
    prune_slack: float = PRUNE_SLACK,
    compute_moments: bool = False,
):
    n = len(sites)
    m_env = len(env_normals)
    if keep_others is None:
        others = np.empty(n - 1, dtype=int)
        others[:i] = np.arange(i)
        others[i:] = np.arange(i + 1, n)
    else:
        others = keep_others
    env_idx = np.arange(m_env, dtype=int) if keep_env is None else keep_env

    if len(others):
        raw_n = 2.0 * (sites[others] - sites[i])
        lens = np.linalg.norm(raw_n, axis=1)
        if np.min(lens) < 1e-8:
            return None
        u_n = raw_n / lens[:, None]
        offs = (np.sum(sites[others] ** 2, axis=1) - sites[i] @ sites[i] - weights[others] + weights[i]) / lens
    else:
        u_n = np.zeros((0, 3))
        offs = np.zeros(0)

    A_n = np.vstack((u_n, env_normals[env_idx])) if len(env_idx) else u_n
    b_o = np.r_[offs, env_offsets[env_idx]] if len(env_idx) else offs
    labels = np.r_[others, np.full(len(env_idx), -1, dtype=int)]

    pt = sites[i] if interior_hint is None else interior_hint
    if np.min(b_o - A_n @ pt) <= 1e-8:
        pt = sites[i]
        if np.min(b_o - A_n @ pt) <= 1e-8:
            res = linprog(
                _LP_OBJ,
                A_ub=np.column_stack((A_n, np.ones(len(b_o)))),
                b_ub=b_o,
                bounds=_LP_BOUNDS,
                method='highs',
            )
            if not res.success or res.x[3] <= 1e-10:
                return None
            pt = res.x[:3]

    try:
        hs = HalfspaceIntersection(np.column_stack((A_n, -b_o)), pt)
        verts = hs.intersections
        hull = ConvexHull(verts)
    except Exception:
        return None
    if hull.volume <= 0.0:
        return None

    tris = verts[hull.simplices]
    tri_areas = 0.5 * np.linalg.norm(np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0]), axis=1)
    tri_ctrs = tris.mean(axis=1)
    plane_err = np.abs(tri_ctrs @ A_n.T - b_o[None, :]) + 0.1 * (1.0 - hull.equations[:, :3] @ A_n.T)
    match = np.argmin(plane_err, axis=1)
    counts = np.bincount(labels[match] + 1, weights=tri_areas, minlength=n + 1)
    w_area = float(counts[0])
    s_areas = counts[1:]

    if keep_others is None:
        slacks = (b_o[None, :] - verts @ A_n.T).min(axis=0)
        near_o = others[slacks[: len(others)] <= prune_slack]
        near_e = env_idx[slacks[len(others) :] <= prune_slack]
    else:
        near_o, near_e = keep_others, env_idx

    out = dict(
        vol=float(hull.volume),
        s_areas=s_areas,
        w_area=w_area,
        near_o=near_o,
        near_e=near_e,
        hint=verts.mean(axis=0),
    )
    if compute_moments:
        vol, vol_ctr, cov = polyhedron_moments(verts, hull.simplices)
        out['vol_ctr'] = vol_ctr
        out['cov'] = cov
        out['moment_vol'] = vol
    return out


def constrain_compartments(
    sites: np.ndarray,
    target_shares: np.ndarray,
    center0: np.ndarray,
    env_normals: np.ndarray,
    env_offsets: np.ndarray,
    w_init: np.ndarray | None = None,
    tol: float = 1e-10,
):
    n = len(sites)
    shares = np.asarray(target_shares, dtype=float)
    shares = shares / shares.sum()
    env_hs = HalfspaceIntersection(np.column_stack((env_normals, -env_offsets)), center0)
    env_hull = ConvexHull(env_hs.intersections)
    _, _, env_cov = polyhedron_moments(env_hs.intersections, env_hull.simplices)
    v_env_act = float(env_hull.volume)
    targets = v_env_act * shares

    w = np.zeros(n) if w_init is None else np.asarray(w_init, dtype=float).copy()
    w -= w[-1]
    cs = [fast_power_cell(i, sites, w, env_normals, env_offsets, compute_moments=False) for i in range(n)]
    if any(c is None for c in cs):
        w = np.zeros(n)
        cs = [fast_power_cell(i, sites, w, env_normals, env_offsets, compute_moments=False) for i in range(n)]
        if any(c is None for c in cs):
            return None

    dists = np.linalg.norm(sites[:, None] - sites[None, :], axis=2)
    dists[np.diag_indices(n)] = 1.0
    inv_2d = 0.5 / dists
    inv_2d[np.diag_indices(n)] = 0.0

    for _ in range(30):
        vols = np.array([c['vol'] for c in cs])
        side = np.array([c['s_areas'] for c in cs])
        areas = 0.5 * (side + side.T)
        res_v = vols - targets
        rel_err = float(np.max(np.abs(res_v) / targets))
        if rel_err < tol:
            break
        cond = areas * inv_2d
        jac = (_diagonal_matrix(cond.sum(axis=1)) - cond)[:-1, :-1]
        try:
            delta = np.r_[np.linalg.solve(jac, -res_v[:-1]), 0.0]
        except np.linalg.LinAlgError:
            return None
        for bt in range(22):
            cand = w + delta * (0.5 ** bt)
            cs_new = [fast_power_cell(i, sites, cand, env_normals, env_offsets, compute_moments=False) for i in range(n)]
            if all(c is not None for c in cs_new):
                vn = np.array([c['vol'] for c in cs_new])
                if np.linalg.norm(vn - targets) < np.linalg.norm(res_v):
                    w, cs = cand, cs_new
                    break
        else:
            return None
    else:
        return None

    # Compute exact tetrahedral centroids and second-moment tensors once at convergence
    cs_final = [
        fast_power_cell(
            i, sites, w, env_normals, env_offsets,
            interior_hint=cs[i]['hint'], compute_moments=True,
        )
        for i in range(n)
    ]
    vols = np.array([c['vol'] for c in cs_final])
    side = np.array([c['s_areas'] for c in cs_final])
    areas = 0.5 * (side + side.T)
    rel_err = float(np.max(np.abs(vols - targets) / targets))
    recip_err = float(np.max(np.abs(side - side.T)))
    vol_ctrs = np.array([c['vol_ctr'] for c in cs_final])
    covs = np.array([c['cov'] for c in cs_final])

    n_live = n - 1 if n > 1 else n
    v_live = vols[:n_live]
    v_live_sum = float(v_live.sum())
    ctr_live = (v_live[:, None] * vol_ctrs[:n_live]).sum(axis=0) / v_live_sum
    sh_live = vol_ctrs[:n_live] - ctr_live[None, :]
    cov_live = np.einsum('i,iab->ab', v_live, covs[:n_live] + np.einsum('ia,ib->iab', sh_live, sh_live)) / v_live_sum

    return dict(
        volumes=vols,
        targets=targets,
        rel_vol_err=rel_err,
        recip_err=recip_err,
        areas=areas,
        side=side,
        walls=np.array([c['w_area'] for c in cs_final]),
        near_o=[c['near_o'] for c in cs_final],
        near_e=[c['near_e'] for c in cs_final],
        hints=[c['hint'] for c in cs_final],
        vol_ctrs=vol_ctrs,
        weights=w,
        env_offsets=env_offsets,
        v_env=v_env_act,
        r_env=float(np.cbrt(3.0 * v_env_act / (4.0 * np.pi))),
        env_axis_ratio=cov_axis_ratio(env_cov),
        cells_axis_ratio=cov_axis_ratio(cov_live),
    )


def prepare_lightweight_embryo(hname: str, ckpt_path: Path, win_pair: list[int]) -> dict:
    """Stream checkpoint in <180 MB RAM and extract a compact <40 KB payload for workers."""
    st = stream_phase_moments(ckpt_path)
    ids = st['ids'].copy()
    vols = st['vols'].copy()
    sites = st['sites'].copy()
    rv = st['reg_v'].copy()
    rg = st['reg_g'].copy()
    rq = st['reg_q'].copy()
    ru = st['reg_u'].copy()
    f_init = float(st['f_init'])
    reg_cfg = dict(st['reg_meta']['config'])
    phi_sha = str(st['phi_sha'])
    ext_ar = float(st['ext_axis_ratio'])
    del st
    gc.collect()

    n_cells = len(ids)
    center0 = np.average(sites, axis=0, weights=vols)
    dmat = np.linalg.norm(sites[:, None] - sites[None, :], axis=2)
    dmat[np.diag_indices(n_cells)] = np.inf
    r_nn_vols = 0.5 * float(np.median(dmat.min(axis=1))) * np.cbrt(vols / vols.mean())
    env_offsets = center0 @ ENV_NORMALS.T + np.max((sites - center0) @ ENV_NORMALS.T + r_nn_vols[:, None], axis=0)

    gm0 = constrain_compartments(sites, vols / vols.sum(), center0, ENV_NORMALS, env_offsets, tol=1e-10)
    if gm0 is None:
        raise RuntimeError(f'Initial 64-cell partition failed on {ckpt_path}')

    A64_0 = np.where(gm0['areas'] > 1e-6, gm0['areas'], 0.0)
    inner_mask = (gm0['walls'] == 0.0).copy()
    pos_mask = (A64_0 > 1e-4) & (rg > 1e-4)
    g_scale = float(np.median(rg[pos_mask] / A64_0[pos_mask]))

    # Exact polygon centroid of the Stage 4a winning contact pair
    ids_list = list(ids)
    i_w = ids_list.index(int(win_pair[0]))
    j_w = ids_list.index(int(win_pair[1]))
    if i_w > j_w:
        i_w, j_w = j_w, i_w
    others = np.array([k for k in range(n_cells) if k != i_w], dtype=int)
    raw_n = 2.0 * (sites[others] - sites[i_w])
    lens = np.linalg.norm(raw_n, axis=1)
    u_n = raw_n / lens[:, None]
    w0 = gm0['weights']
    offs = (np.sum(sites[others] ** 2, axis=1) - sites[i_w] @ sites[i_w] - w0[others] + w0[i_w]) / lens
    A_n = np.vstack((u_n, ENV_NORMALS))
    b_o = np.r_[offs, env_offsets]
    hs = HalfspaceIntersection(np.column_stack((A_n, -b_o)), gm0['hints'][i_w])
    verts = hs.intersections
    k_j = int(np.flatnonzero(others == j_w)[0])
    idx_v = np.flatnonzero(np.abs(verts @ A_n[k_j] - b_o[k_j]) <= 1e-7)
    _, poly_win = polygon_area(verts[idx_v], A_n[k_j])
    lumen_seed0 = poly_win.mean(axis=0)

    v_env0 = float(gm0['v_env'])
    r_env0 = float(gm0['r_env'])
    r_nn_rv = 0.5 * float(np.median(dmat.min(axis=1))) * np.cbrt(rv / rv.mean())
    base_sup = np.max((sites - center0) @ ENV_NORMALS.T + r_nn_rv[:, None], axis=0)
    del gm0
    gc.collect()

    return dict(
        history=hname,
        checkpoint=str(ckpt_path),
        win_pair=[int(win_pair[0]), int(win_pair[1])],
        phi_sha256=phi_sha,
        ids=ids,
        sites=sites,
        center0=center0,
        v_env=v_env0,
        r_env=r_env0,
        exterior_axis_ratio=ext_ar,
        inner_mask=inner_mask,
        A64_0=A64_0,
        lumen_seed0=lumen_seed0,
        base_sup=base_sup,
        reg_cfg=reg_cfg,
        rv=rv,
        rq=rq,
        ru=ru,
        f_init=f_init,
        g_scale=g_scale,
    )


def interfacial_energy(geom: dict, T_mat: np.ndarray, W_vec: np.ndarray) -> float:
    return 0.5 * float(np.sum(T_mat * geom['areas'])) + float(W_vec @ geom['walls'])


def adjoint_site_gradient(
    sites: np.ndarray,
    geom: dict,
    env_normals: np.ndarray,
    T_mat: np.ndarray,
    W_vec: np.ndarray,
    eps: float = 1e-6,
) -> np.ndarray:
    n = len(sites)
    w0 = geom['weights']
    env_off = geom['env_offsets']

    def local_delta(i_p: int, s_p: np.ndarray, w_p: np.ndarray):
        aff = np.unique(np.r_[i_p, geom['near_o'][i_p]])
        dE = 0.0
        dV = np.zeros(n)
        ns = {}
        for idx_raw in aff:
            idx = int(idx_raw)
            ko = np.unique(np.r_[geom['near_o'][idx], i_p])
            ko = ko[ko != idx]
            ci = fast_power_cell(
                idx, s_p, w_p, env_normals, env_off,
                keep_others=ko, keep_env=geom['near_e'][idx],
                interior_hint=geom['hints'][idx], compute_moments=False,
            )
            if ci is None:
                ci = fast_power_cell(idx, s_p, w_p, env_normals, env_off, compute_moments=False)
            dV[idx] = ci['vol'] - geom['volumes'][idx]
            dE += W_vec[idx] * (ci['w_area'] - geom['walls'][idx])
            ns[idx] = ci['s_areas']
        for p_raw in aff:
            p_i = int(p_raw)
            for q_i in range(n):
                if q_i == p_i or (q_i in ns and p_i > q_i):
                    continue
                da = ns[p_i][q_i] - geom['areas'][p_i, q_i]
                if da != 0.0:
                    dE += T_mat[p_i, q_i] * da
        return dE, dV

    dists = np.linalg.norm(sites[:, None] - sites[None, :], axis=2)
    dists[np.diag_indices(n)] = 1.0
    cond = geom['areas'] / (2.0 * dists)
    cond[np.diag_indices(n)] = 0.0
    J_vw = (_diagonal_matrix(cond.sum(axis=1)) - cond)[:-1, :-1]

    dE_dw = np.zeros(n - 1)
    for i in range(n - 1):
        dw = np.zeros(n)
        dw[i] = eps
        ep, _ = local_delta(i, sites, w0 + dw)
        em, _ = local_delta(i, sites, w0 - dw)
        dE_dw[i] = (ep - em) / (2.0 * eps)
    lam = np.r_[np.linalg.solve(J_vw.T, dE_dw), 0.0]

    grad = np.zeros_like(sites)
    for i in range(n):
        for ax in range(3):
            ds = np.zeros_like(sites)
            ds[i, ax] = eps
            ep, dvp = local_delta(i, sites + ds, w0)
            em, dvm = local_delta(i, sites - ds, w0)
            grad[i, ax] = (ep - em) / (2.0 * eps) - float(lam @ ((dvp - dvm) / (2.0 * eps)))
    return grad


def relax_step(
    sites: np.ndarray,
    geom: dict,
    target_shares: np.ndarray,
    center0: np.ndarray,
    env_normals: np.ndarray,
    env_offsets: np.ndarray,
    T_mat: np.ndarray,
    W_vec: np.ndarray,
    step_dt: float = STEP_DT,
):
    E0 = interfacial_energy(geom, T_mat, W_vec)
    grad = adjoint_site_gradient(sites, geom, env_normals, T_mat, W_vec)
    gnorm2 = float(np.sum(grad * grad))
    if gnorm2 == 0.0:
        return sites, geom, 0.0
    w0 = geom['weights']
    for bt in range(16):
        dt = step_dt * (0.5 ** bt)
        cand_s = sites - dt * grad
        gn = constrain_compartments(cand_s, target_shares, center0, env_normals, env_offsets, w0)
        if gn is not None:
            E1 = interfacial_energy(gn, T_mat, W_vec)
            if E1 <= E0 - 1e-4 * dt * gnorm2:
                return cand_s, gn, float(E0 - E1)
    return sites, geom, 0.0


def build_tension_matrix(n_cells: int, icm_idx: np.ndarray, rho_icm: np.ndarray | None = None) -> np.ndarray:
    T_mat = np.full((n_cells + 1, n_cells + 1), GAMMA_CC0)
    np.fill_diagonal(T_mat, 0.0)
    T_mat[n_cells, :n_cells] = T_mat[:n_cells, n_cells] = GAMMA_CAV0
    if rho_icm is not None:
        for a_k, i_c in enumerate(icm_idx):
            i_c = int(i_c)
            T_mat[i_c, n_cells] = T_mat[n_cells, i_c] = GAMMA_CAV0 * (1.0 + C_LUM * float(rho_icm[a_k]))
            for b_k, j_c in enumerate(icm_idx):
                if a_k != b_k:
                    j_c = int(j_c)
                    T_mat[i_c, j_c] = GAMMA_CC0 * (1.0 - C_ADH * float(rho_icm[a_k] * rho_icm[b_k]))
    return T_mat


def augmented_rhs(net: AmountRegulatoryNetwork, y_aug: np.ndarray) -> np.ndarray:
    dim = 2 * net.n + net.m
    y_amt = y_aug[:dim]
    dy = net.rhs(y_amt)
    N = y_amt[: net.n] / net.volumes
    Q = y_amt[2 * net.n : dim]
    terms = net.signal_terms(N, Q)
    return np.r_[
        dy,
        float(terms['secretion'].sum()),
        float(terms['bulk_loss'].sum()),
        float(terms['uptake_loss'].sum()),
    ]


def augmented_jacobian(net: AmountRegulatoryNetwork, y_aug: np.ndarray) -> np.ndarray:
    dim = 2 * net.n + net.m
    J_core = net.jacobian(y_aug[:dim])
    J_aug = np.zeros((dim + 3, dim + 3))
    J_aug[:dim, :dim] = J_core
    tau = net.parameters['tau_f']
    J_aug[dim, : net.n] = net.secretion / (tau * net.volumes)
    J_aug[dim + 1, 2 * net.n : dim] = net.bulk_decay / tau
    J_aug[dim + 2, 2 * net.n : dim] = (net.receptor.T @ net.uptake) / (tau * net.capacities)
    return J_aug


def integrate_epoch(
    net: AmountRegulatoryNetwork,
    y_aug0: np.ndarray,
    t0: float,
    dt: float,
    sample_offsets: np.ndarray,
    method: str,
    rtol: float,
    atol: float,
):
    t_eval = t0 + sample_offsets
    sol = solve_ivp(
        lambda t, y: augmented_rhs(net, y),
        (t0, t0 + dt),
        y_aug0,
        t_eval=t_eval,
        method=method,
        jac=lambda t, y: augmented_jacobian(net, y),
        rtol=rtol,
        atol=atol,
    )
    if not sol.success or not np.isfinite(sol.y).all():
        raise RuntimeError(f'ODE solve failed ({method}): {sol.message}')
    dim = 2 * net.n + net.m
    if np.any(sol.y[:dim] < -1e-12):
        raise RuntimeError(f'Negative unclipped amount encountered ({method}): min={sol.y[:dim].min()}')
    return sol.t, sol.y


def compute_mechanical_trajectory(
    sites0: np.ndarray,
    rv: np.ndarray,
    center0: np.ndarray,
    base_sup: np.ndarray,
    fracs: tuple[float, ...],
    icm_idx: np.ndarray,
    W_vec: np.ndarray,
):
    s_cur = sites0.copy()
    w_cur = None
    T_unif = build_tension_matrix(64, icm_idx, None)
    states = []
    for k_ep, frac in enumerate(fracs):
        shares = np.r_[rv / rv.sum() * (1.0 - frac), frac]
        scale = (1.0 - frac) ** (-1.0 / 3.0)
        env_off = center0 @ ENV_NORMALS.T + scale * base_sup
        gm = constrain_compartments(s_cur, shares, center0, ENV_NORMALS, env_off, w_cur)
        if gm is None:
            raise RuntimeError(f'Volume constraint failed at epoch {k_ep} (frac={frac})')
        n_steps = 1 if k_ep < 2 else 2
        dE_steps = []
        for _ in range(n_steps):
            s_cur, gm, dE = relax_step(s_cur, gm, shares, center0, ENV_NORMALS, env_off, T_unif, W_vec, STEP_DT)
            dE_steps.append(dE)
        w_cur = gm['weights']
        states.append(dict(epoch=k_ep, frac=frac, sites=s_cur.copy(), geom=gm, dE_steps=dE_steps))
    return states


def persistent_commitment(sample_times, labels):
    """Score cells that retain their final non-intermediate label through the last sample."""
    keeps_final_label = (labels == labels[-1]) & (labels[-1] != 0)
    stable = np.logical_and.accumulate(keeps_final_label[::-1], axis=0)[::-1]
    reached = np.flatnonzero(stable.mean(axis=1) >= COMMITMENT_FRACTION)
    cell_onsets = [
        float(sample_times[np.argmax(column)]) if column.any() else None
        for column in stable.T
    ]
    return (float(sample_times[reached[0]]) if reached.size else None), cell_onsets


def run_coupled_arm(
    arm: str,
    emb: dict,
    reg_cfg: dict,
    rv: np.ndarray,
    rq: np.ndarray,
    ru: np.ndarray,
    f_init: float,
    g_scale: float,
    sites0: np.ndarray,
    base_sup: np.ndarray,
    precomputed_mech: list[dict] | None,
    clock_spec: tuple[str, float, float],
    ep0_intact: dict | None = None,
):
    method, rtol, atol = clock_spec
    icm = np.flatnonzero(emb['inner_mask'])
    n_icm = len(icm)
    v_tot_pf = float(rv.sum())
    center0 = emb['center0']
    W_vec = np.r_[np.full(64, WALL_CELL), WALL_CAV]

    A64_0 = emb['A64_0']
    init_embryo_contacts = int((np.triu(A64_0, 1) > 1e-4).sum())
    init_icm_contacts = int((np.triu(A64_0[np.ix_(icm, icm)], 1) > 1e-4).sum())

    base_net = AmountRegulatoryNetwork(
        rv[icm], reg_cfg['eta'] * rv[icm], np.zeros((n_icm, n_icm)), np.arange(n_icm),
        rq[icm], ru[icm], reg_cfg['theta'], reg_cfg['length_squared'],
        alpha=reg_cfg['alpha'], K=reg_cfg['K'], tau_g=reg_cfg['tau_g'], tau_f=reg_cfg['tau_f'],
    )
    u_eq = base_net.kinetics.uniform()
    n_star = float(u_eq[0])
    use_pool = arm in ('luminal_reservoir', 'luminal_sink')
    theta_lum = 0.0 if arm == 'luminal_reservoir' else float(reg_cfg['theta'])
    perm = np.roll(np.arange(n_icm), 1)

    if arm == 'no_cavity':
        fracs = (0.0,) * N_EPOCHS
    elif arm == 'reduced_inflation':
        fracs = REDUCED_FRACS
    else:
        fracs = INTACT_FRACS

    s_cur = sites0.copy()
    w_cur = None
    y_aug = None
    max_remap_err = 0.0
    max_vol_err = 0.0
    max_recip_err = 0.0
    min_comp_vol = np.inf
    min_dE = 0.0
    mech_epochs = []
    sample_t_all = []
    sample_conc_all = []
    sample_roof_masks = []

    for k_ep, frac in enumerate(fracs):
        if arm == 'no_cavity':
            areas_cc = A64_0[np.ix_(icm, icm)]
            roof_areas = np.zeros(n_icm)
            a_scale = 1.0
            ecc = 0.0
            disp = 0.0
            cells_ar = emb['exterior_axis_ratio']
            env_ar = emb['exterior_axis_ratio']
            cleaved_emb = 0
            cleaved_icm = 0
            gm_cur = None
        else:
            if precomputed_mech is not None:
                st = precomputed_mech[k_ep]
                s_cur = st['sites']
                gm_cur = st['geom']
                dE_steps = st['dE_steps']
            elif k_ep == 0 and ep0_intact is not None:
                s_cur = ep0_intact['sites'].copy()
                gm_cur = ep0_intact['geom']
                w_cur = gm_cur['weights']
                dE_steps = ep0_intact['dE_steps']
            else:
                rho_now = None
                if y_aug is not None:
                    N_now = y_aug[:n_icm] / rv[icm]
                    rho_now = np.tanh(np.log(np.maximum(N_now, 1e-12) / n_star))
                    if arm == 'two_way_shuffled':
                        rho_now = rho_now[perm]
                shares = np.r_[rv / rv.sum() * (1.0 - frac), frac]
                scale = (1.0 - frac) ** (-1.0 / 3.0)
                env_off = center0 @ ENV_NORMALS.T + scale * base_sup
                gm_cur = constrain_compartments(s_cur, shares, center0, ENV_NORMALS, env_off, w_cur)
                if gm_cur is None:
                    raise RuntimeError(f'{arm} constraint failed at epoch {k_ep}')
                T_cur = build_tension_matrix(64, icm, rho_now)
                n_steps = 1 if k_ep < 2 else 2
                dE_steps = []
                for _ in range(n_steps):
                    s_cur, gm_cur, dE = relax_step(s_cur, gm_cur, shares, center0, ENV_NORMALS, env_off, T_cur, W_vec, STEP_DT)
                    dE_steps.append(dE)
                w_cur = gm_cur['weights']

            max_vol_err = max(max_vol_err, gm_cur['rel_vol_err'])
            max_recip_err = max(max_recip_err, gm_cur['recip_err'])
            min_comp_vol = min(min_comp_vol, float(gm_cur['volumes'].min()))
            min_dE = min(min_dE, float(min(dE_steps)))
            a_scale = (emb['v_env'] / gm_cur['v_env']) ** (2.0 / 3.0)
            areas_cc = gm_cur['areas'][np.ix_(icm, icm)]
            roof_areas = gm_cur['areas'][icm, 64]
            ecc = float(np.linalg.norm(gm_cur['vol_ctrs'][64] - center0) / gm_cur['r_env'])
            disp = float(np.mean(np.linalg.norm(s_cur[:64] - sites0[:64], axis=1)))
            cells_ar = gm_cur['cells_axis_ratio']
            env_ar = gm_cur['env_axis_ratio']
            cur_emb_contacts = int((np.triu(gm_cur['areas'][:64, :64], 1) > 1e-4).sum())
            cur_icm_contacts = int((np.triu(areas_cc, 1) > 1e-4).sum())
            cleaved_emb = init_embryo_contacts - cur_emb_contacts
            cleaved_icm = init_icm_contacts - cur_icm_contacts

        g_cc = g_scale * a_scale * areas_cc
        np.fill_diagonal(g_cc, 0.0)
        if use_pool:
            v_cav_pf = v_tot_pf * (frac / (1.0 - frac))
            caps = np.r_[reg_cfg['eta'] * rv[icm], reg_cfg['eta'] * v_cav_pf]
            g_ext = np.zeros((n_icm + 1, n_icm + 1))
            g_ext[:n_icm, :n_icm] = g_cc
            g_lum = g_scale * a_scale * roof_areas
            g_ext[:n_icm, n_icm] = g_ext[n_icm, :n_icm] = g_lum
            b_dec = np.r_[np.full(n_icm, reg_cfg['theta']), theta_lum]
        else:
            caps = reg_cfg['eta'] * rv[icm]
            g_ext = g_cc
            b_dec = reg_cfg['theta']

        net = AmountRegulatoryNetwork(
            rv[icm], caps, g_ext, np.arange(n_icm), rq[icm], ru[icm], b_dec,
            reg_cfg['length_squared'],
            alpha=reg_cfg['alpha'], K=reg_cfg['K'], tau_g=reg_cfg['tau_g'], tau_f=reg_cfg['tau_f'],
        )
        dim = 2 * net.n + net.m
        if y_aug is None:
            c_init = np.r_[np.full(n_icm, u_eq[0]), np.full(n_icm, u_eq[n_icm]), np.full(n_icm, f_init)]
            if use_pool:
                c_init = np.r_[c_init, 0.0]
            a_init = net.amounts(c_init)
            q0_total = float(a_init[2 * n_icm : dim].sum())
            y_aug = np.r_[a_init, 0.0, 0.0, 0.0]
        else:
            before_amt = y_aug[:dim].copy()
            after_amt = net.amounts(net.concentrations(before_amt))
            denom = np.maximum(np.abs(before_amt), 1.0)
            max_remap_err = max(max_remap_err, float(np.max(np.abs(after_amt - before_amt) / denom)))

        ts_ep, ys_ep = integrate_epoch(net, y_aug, k_ep * EPOCH_DT, EPOCH_DT, SAMPLE_TIMES_PER_EPOCH, method, rtol, atol)
        y_aug = ys_ep[:, -1].copy()

        start_idx = 0 if k_ep == 0 else 1
        for col in range(start_idx, ys_ep.shape[1]):
            sample_t_all.append(float(ts_ep[col]))
            sample_conc_all.append(net.concentrations(ys_ep[:dim, col]))
            sample_roof_masks.append((roof_areas > 1e-4).copy())

        wall_area = None if gm_cur is None else float(gm_cur['walls'][64])
        wall_fraction = None if gm_cur is None else wall_area / float(gm_cur['walls'].sum())
        mech_epochs.append(dict(
            epoch=k_ep,
            t_start=k_ep * EPOCH_DT,
            t_end=(k_ep + 1) * EPOCH_DT,
            f_cav=float(frac),
            eccentricity=ecc,
            mean_blastomere_disp=disp,
            cells_axis_ratio=float(cells_ar),
            env_axis_ratio=float(env_ar),
            cleaved_embryo_contacts=int(cleaved_emb),
            cleaved_icm_contacts=int(cleaved_icm),
            icm_on_roof=int((roof_areas > 1e-4).sum()),
            lumen_ctr=None if gm_cur is None else gm_cur['vol_ctrs'][64].tolist(),
            r_env=float(emb['r_env']) if gm_cur is None else float(gm_cur['r_env']),
            lumen_wall_area=wall_area,
            lumen_wall_fraction=wall_fraction,
            lumen_contained=None if wall_fraction is None else wall_fraction <= LUMEN_WALL_FRACTION_TOL,
        ))

    dim = 2 * net.n + net.m
    q_end_total = float(y_aug[2 * n_icm : dim].sum())
    cum_sec, cum_bulk, cum_up = float(y_aug[dim]), float(y_aug[dim + 1]), float(y_aug[dim + 2])
    f_budget_res = abs((q_end_total - q0_total) - (cum_sec - cum_bulk - cum_up)) / max(cum_sec + abs(q0_total), 1.0)

    sample_t = np.array(sample_t_all)
    sample_c = np.array(sample_conc_all)

    labels = base_net.kinetics.classify(sample_c[:, :3 * n_icm], (0.20, 0.80))
    t_commit, cell_commit_times = persistent_commitment(sample_t, labels)

    idx_10 = int(np.argmin(np.abs(sample_t - 10.0)))
    F_10 = sample_c[idx_10, 2 * n_icm : 3 * n_icm]
    rm_10 = sample_roof_masks[idx_10]
    f_diff_10 = float(F_10[rm_10].mean() - F_10[~rm_10].mean()) if (rm_10.any() and (~rm_10).any()) else 0.0
    f_lum_10 = float(sample_c[idx_10, 3 * n_icm]) if use_pool else None

    c_end = sample_c[-1]
    F_end = c_end[2 * n_icm : 3 * n_icm]
    f_cv_end = float(np.std(F_end) / max(np.mean(F_end), 1e-12))
    rm_end = sample_roof_masks[-1]
    f_diff_end = float(F_end[rm_end].mean() - F_end[~rm_end].mean()) if (rm_end.any() and (~rm_end).any()) else 0.0
    f_lum_end = float(c_end[3 * n_icm]) if use_pool else None
    f_lum_traj = sample_c[:, 3 * n_icm].tolist() if use_pool else None

    threshold_counts = {}
    for lo, hi in THRESHOLDS:
        cls_b = base_net.kinetics.classify(c_end[: 3 * n_icm], (lo, hi))
        threshold_counts[f'{lo:.2f}_{hi:.2f}'] = dict(
            N_high=int((cls_b == 1).sum()),
            G_high=int((cls_b == -1).sum()),
            intermediate=int((cls_b == 0).sum()),
        )

    cls_mid = labels[-1]
    if arm == 'no_cavity':
        pre_roof_share = None
        epi_roof_share = None
        sorting_gap = None
        final_lumen_ctr = None
        final_r_env = float(emb['r_env'])
    else:
        roof_a = gm_cur['areas'][icm, 64]
        tot_roof = float(roof_a.sum())
        pre_roof_share = float(roof_a[cls_mid == -1].sum() / tot_roof) if tot_roof > 1e-8 else 0.0
        epi_roof_share = float(roof_a[cls_mid == 1].sum() / tot_roof) if tot_roof > 1e-8 else 0.0
        d_lum = np.linalg.norm(gm_cur['vol_ctrs'][icm] - gm_cur['vol_ctrs'][64], axis=1)
        if (cls_mid == 1).any() and (cls_mid == -1).any():
            sorting_gap = float((d_lum[cls_mid == 1].mean() - d_lum[cls_mid == -1].mean()) / gm_cur['r_env'])
        else:
            sorting_gap = 0.0
        final_lumen_ctr = gm_cur['vol_ctrs'][64].tolist()
        final_r_env = float(gm_cur['r_env'])

    return dict(
        arm=arm,
        clock=method,
        n_icm=n_icm,
        t_seal=None,
        t_inflation_onset=None if arm == 'no_cavity' else 0.0,
        t_commit=t_commit,
        cell_commit_times=cell_commit_times,
        label_trajectory_020_080=labels.tolist(),
        epochs=mech_epochs,
        final_f_cav=float(fracs[-1]),
        onset_eccentricity=None if arm == 'no_cavity' else float(mech_epochs[0]['eccentricity']),
        final_eccentricity=None if arm == 'no_cavity' else float(mech_epochs[-1]['eccentricity']),
        final_cells_axis_ratio=float(mech_epochs[-1]['cells_axis_ratio']),
        final_env_axis_ratio=float(mech_epochs[-1]['env_axis_ratio']),
        final_mean_blastomere_disp=float(mech_epochs[-1]['mean_blastomere_disp']),
        final_cleaved_embryo_contacts=int(mech_epochs[-1]['cleaved_embryo_contacts']),
        final_cleaved_icm_contacts=int(mech_epochs[-1]['cleaved_icm_contacts']),
        final_icm_on_roof=int(mech_epochs[-1]['icm_on_roof']),
        final_lumen_ctr=final_lumen_ctr,
        final_r_env=final_r_env,
        f_roof_minus_deep_t10=f_diff_10,
        f_roof_minus_deep_end=f_diff_end,
        f_icm_cv_end=f_cv_end,
        f_lum_t10=f_lum_10,
        f_lum_end=f_lum_end,
        f_lum_traj=f_lum_traj,
        sample_times=sample_t.tolist(),
        threshold_counts=threshold_counts,
        labels_020_080=cls_mid.astype(int).tolist(),
        final_concentrations=c_end.tolist(),
        pre_roof_area_share=pre_roof_share,
        epi_roof_area_share=epi_roof_share,
        radial_sorting_gap=sorting_gap,
        max_rel_vol_err=0.0 if arm == 'no_cavity' else max_vol_err,
        max_recip_err=0.0 if arm == 'no_cavity' else max_recip_err,
        min_compartment_vol=float(rv.min()) if arm == 'no_cavity' else min_comp_vol,
        min_relax_dE=0.0 if arm == 'no_cavity' else min_dE,
        max_remap_amount_err=max_remap_err,
        f_mass_balance_residual=f_budget_res,
    )


def evaluate_prepared_history(payload: dict) -> dict:
    """Worker entry point: operates strictly on <40 KB compact arrays (<80 MB RSS per worker)."""
    t0 = time.time()
    hname = payload['history']
    win_pair = payload['win_pair']
    reg_cfg = payload['reg_cfg']
    rv = payload['rv']
    rq = payload['rq']
    ru = payload['ru']
    f_init = payload['f_init']
    g_scale = payload['g_scale']
    base_sup = payload['base_sup']
    sites0 = np.vstack((payload['sites'], payload['lumen_seed0'][None, :]))
    icm = np.flatnonzero(payload['inner_mask'])
    W_vec = np.r_[np.full(64, WALL_CELL), WALL_CAV]

    mech_intact = compute_mechanical_trajectory(sites0, rv, payload['center0'], base_sup, INTACT_FRACS, icm, W_vec)
    mech_reduced = compute_mechanical_trajectory(sites0, rv, payload['center0'], base_sup, REDUCED_FRACS, icm, W_vec)

    arm_results = {}
    checks = []
    for arm in ARMS:
        pre_m = None
        if arm in ('hydraulics_insulating', 'luminal_reservoir', 'luminal_sink'):
            pre_m = mech_intact
        elif arm == 'reduced_inflation':
            pre_m = mech_reduced

        res_fine = run_coupled_arm(arm, payload, reg_cfg, rv, rq, ru, f_init, g_scale, sites0, base_sup, pre_m, CLOCKS['fine'], mech_intact[0])
        res_coarse = run_coupled_arm(arm, payload, reg_cfg, rv, rq, ru, f_init, g_scale, sites0, base_sup, pre_m, CLOCKS['coarse'], mech_intact[0])
        cf_conc_diff = float(np.max(np.abs(np.array(res_fine['final_concentrations']) - np.array(res_coarse['final_concentrations']))))
        cf_label_mismatch = int(np.sum(np.array(res_fine['labels_020_080']) != np.array(res_coarse['labels_020_080'])))
        clock_results = {'radau_fine': res_fine, 'radau_coarse': res_coarse}

        bdf_conc_diff = None
        if hname in ('h1301', 'h1307'):
            res_bdf = run_coupled_arm(arm, payload, reg_cfg, rv, rq, ru, f_init, g_scale, sites0, base_sup, pre_m, BDF_CLOCK, mech_intact[0])
            clock_results['bdf'] = res_bdf
            bdf_conc_diff = float(np.max(np.abs(np.array(res_fine['final_concentrations']) - np.array(res_bdf['final_concentrations']))))
            checks.append(dict(
                name=f'{hname}_{arm}_bdf_agreement',
                passed=bool(bdf_conc_diff < 1e-5),
                value=bdf_conc_diff,
                threshold=1e-5,
            ))

        clock_audit = {}
        for clock_name, result in clock_results.items():
            exposed_times = [e['t_start'] for e in result['epochs'] if e['lumen_contained'] is False]
            max_wall_fraction = None if arm == 'no_cavity' else max(e['lumen_wall_fraction'] for e in result['epochs'])
            clock_audit[clock_name] = dict(
                t_commit=result['t_commit'],
                cell_commit_times=result['cell_commit_times'],
                endpoint_label_mismatches=sum(a != b for a, b in zip(
                    result['labels_020_080'], res_fine['labels_020_080'], strict=True,
                )),
                exposed_epoch_starts=exposed_times,
                max_lumen_wall_fraction=max_wall_fraction,
            )
            if max_wall_fraction is not None:
                checks.append(dict(
                    name=f'{hname}_{arm}_{clock_name}_lumen_containment',
                    passed=not exposed_times, value=max_wall_fraction, threshold=LUMEN_WALL_FRACTION_TOL,
                ))
            if clock_name != 'radau_fine':
                audit = clock_audit[clock_name]
                checks.append(dict(
                    name=f'{hname}_{arm}_{clock_name}_commitment_agreement',
                    passed=(audit['t_commit'] == res_fine['t_commit']
                            and audit['cell_commit_times'] == res_fine['cell_commit_times']
                            and audit['endpoint_label_mismatches'] == 0),
                ))

        res_fine['clock_audit'] = clock_audit
        res_fine['coarse_fine_max_conc_diff'] = cf_conc_diff
        res_fine['coarse_fine_label_mismatches'] = cf_label_mismatch
        res_fine['bdf_fine_max_conc_diff'] = bdf_conc_diff
        arm_results[arm] = res_fine

        checks.extend([
            dict(name=f'{hname}_{arm}_vol_err', passed=bool(res_fine['max_rel_vol_err'] < 1e-9), value=res_fine['max_rel_vol_err'], threshold=1e-9),
            dict(name=f'{hname}_{arm}_positive_vols', passed=bool(res_fine['min_compartment_vol'] > 0.0), value=res_fine['min_compartment_vol'], threshold=0.0),
            dict(name=f'{hname}_{arm}_recip_err', passed=bool(res_fine['max_recip_err'] < 1e-11), value=res_fine['max_recip_err'], threshold=1e-11),
            dict(name=f'{hname}_{arm}_monotone_energy', passed=bool(res_fine['min_relax_dE'] >= -1e-12), value=res_fine['min_relax_dE'], threshold=-1e-12),
            dict(name=f'{hname}_{arm}_remap_conservation', passed=bool(res_fine['max_remap_amount_err'] < 1e-13), value=res_fine['max_remap_amount_err'], threshold=1e-13),
            dict(name=f'{hname}_{arm}_f_mass_balance', passed=bool(res_fine['f_mass_balance_residual'] < 1e-7), value=res_fine['f_mass_balance_residual'], threshold=1e-7),
            dict(name=f'{hname}_{arm}_coarse_fine_conc', passed=bool(cf_conc_diff < 1e-4), value=cf_conc_diff, threshold=1e-4),
            dict(name=f'{hname}_{arm}_coarse_fine_labels', passed=bool(cf_label_mismatch == 0), value=cf_label_mismatch, threshold=0),
        ])

        print(f'  {hname} {arm} completed all {len(clock_results)} clock runs', flush=True)

    c_1w = np.array(arm_results['hydraulics_insulating']['final_lumen_ctr'])
    c_2w = np.array(arm_results['two_way_wetting']['final_lumen_ctr'])
    c_sh = np.array(arm_results['two_way_shuffled']['final_lumen_ctr'])
    r_f = arm_results['hydraulics_insulating']['final_r_env']
    steer_2w = float(np.linalg.norm(c_2w - c_1w) / r_f)
    steer_sh = float(np.linalg.norm(c_sh - c_1w) / r_f)

    return dict(
        history=hname,
        checkpoint=payload['checkpoint'],
        phi_sha256=payload['phi_sha256'],
        stage4a_winner_cell_ids=[int(win_pair[0]), int(win_pair[1])],
        n_icm=int(len(icm)),
        icm_cell_ids=[int(payload['ids'][idx]) for idx in icm],
        g_scale=g_scale,
        initial_occupancy_axis_ratio=float(payload['exterior_axis_ratio']),
        two_way_cavity_shift_r_env=steer_2w,
        shuffled_cavity_shift_r_env=steer_sh,
        elapsed_seconds=float(time.time() - t0),
        arms=arm_results,
        checks=checks,
    )


def render_summary_figure(histories: dict, fig_path: Path):
    h_keys = sorted(histories.keys())
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=160)

    # Panel A: Shape — 3D cavity eccentricity across inflation vs exterior axis excess
    ax = axes[0]
    cmap = plt.cm.tab10
    for idx, hk in enumerate(h_keys):
        ep_1w = histories[hk]['arms']['hydraulics_insulating']['epochs']
        ep_2w = histories[hk]['arms']['two_way_wetting']['epochs']
        fs = [e['f_cav'] * 100.0 for e in ep_1w]
        ec1 = [e['eccentricity'] for e in ep_1w]
        ec2 = [e['eccentricity'] for e in ep_2w]
        col = cmap(idx % 10)
        ax.plot(fs, ec1, '-o', color=col, lw=1.8, ms=4.5, label=hk)
        ax.plot(fs, ec2, '--', color=col, lw=1.2, alpha=0.75)
    ar_excess = [histories[hk]['initial_occupancy_axis_ratio'] - 1.0 for hk in h_keys]
    ax.axhspan(min(ar_excess), max(ar_excess), color='#94a3b8', alpha=0.25, label='Exterior AR - 1 band')
    # Exact S-BIAD1193 200909_e1 (tau=1.8) V_cav / (4/3 pi R_cortex^3) vs eccentricity across 3.0-7.5 h
    e1_fracs = [0.76, 1.96, 2.86, 3.94, 5.82, 6.87, 8.41, 11.26, 13.95]
    e1_eccs = [0.769, 0.694, 0.595, 0.464, 0.415, 0.349, 0.311, 0.307, 0.292]
    ax.plot(e1_fracs, e1_eccs, '-*', color='#dc2626', lw=1.6, ms=7.5, zorder=6, label='S-BIAD1193 e1 (3.0-7.5 h)')
    ax.set_xlabel('Lumen volume share of blastocyst (%)')
    ax.set_ylabel('3D displacement / R_env (or AR - 1)')
    ax.set_title('A. Shape: Cavity Eccentricity vs. Exterior AR')
    ax.set_xlim(0.0, 27.0)
    ax.set_ylim(0.0, 0.85)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.2, ncol=2, loc='upper right')

    # Panel B: Signaling — Roof minus deep pericellular F at t = 10 and t = 36
    ax = axes[1]
    sig_arms = ['hydraulics_insulating', 'luminal_reservoir', 'luminal_sink', 'two_way_wetting']
    sig_labels = ['Insulating\n(direct)', 'Luminal pool\n(theta=0)', 'Luminal sink\n(theta=0.5)', 'Two-way\nwetting']
    x = np.arange(len(sig_arms))
    w_b = 0.34
    vals_10 = np.array([[histories[hk]['arms'][a]['f_roof_minus_deep_t10'] for hk in h_keys] for a in sig_arms])
    vals_36 = np.array([[histories[hk]['arms'][a]['f_roof_minus_deep_end'] for hk in h_keys] for a in sig_arms])
    ax.bar(x - w_b / 2, vals_10.mean(axis=1), width=w_b, yerr=vals_10.std(axis=1), capsize=3, color='#2563eb', alpha=0.82, label='t = 10')
    ax.bar(x + w_b / 2, vals_36.mean(axis=1), width=w_b, yerr=vals_36.std(axis=1), capsize=3, color='#f59e0b', alpha=0.82, label='t = 36 (mature)')
    for i_a in range(len(sig_arms)):
        ax.scatter(np.full(len(h_keys), x[i_a] - w_b / 2), vals_10[i_a], color='#1e3a8a', s=18, zorder=5)
        ax.scatter(np.full(len(h_keys), x[i_a] + w_b / 2), vals_36[i_a], color='#78350f', s=18, zorder=5)
    ax.axhline(0.0, color='#334155', lw=1.0, ls='--')
    ax.set_xticks(x)
    ax.set_xticklabels(sig_labels, fontsize=8.5)
    ax.set_ylabel('Mean F_roof - F_deep (dimensionless)')
    ax.set_title('B. Signaling: Roof-to-Core Ligand Gradient')
    ax.grid(True, axis='y', alpha=0.25)
    ax.legend(fontsize=8.2, loc='lower right')

    # Panel C: Identity & Spatial Sorting — Blastocoel-roof PrE (G-high) area share across arms
    ax = axes[2]
    id_arms = ['reduced_inflation', 'hydraulics_insulating', 'luminal_reservoir', 'luminal_sink', 'two_way_wetting', 'two_way_shuffled']
    id_labels = ['Reduced\n(12.5%)', 'Insulating\n(25%)', 'Luminal\n(theta=0)', 'Luminal\n(theta=0.5)', 'Two-way\nwetting', 'Two-way\nshuffled']
    xi = np.arange(len(id_arms))
    roof_mat = np.array([[histories[hk]['arms'][a]['pre_roof_area_share'] * 100.0 for hk in h_keys] for a in id_arms])
    colors_c = ['#64748b', '#0284c7', '#dc2626', '#991b1b', '#16a34a', '#9333ea']
    ax.bar(xi, roof_mat.mean(axis=1), width=0.58, yerr=roof_mat.std(axis=1), capsize=3.5, color=colors_c, alpha=0.80)
    for i_a in range(len(id_arms)):
        jitter = np.linspace(-0.12, 0.12, len(h_keys))
        ax.scatter(xi[i_a] + jitter, roof_mat[i_a], color='#0f172a', s=20, zorder=5)
    ax.axhline(50.0, color='#475569', lw=1.0, ls=':', label='50% unbiased parity')
    ax.set_xticks(xi)
    ax.set_xticklabels(id_labels, fontsize=8.2)
    ax.set_ylabel('G-high (PrE) share of ICM roof area (%)')
    ax.set_ylim(0.0, 105.0)
    ax.set_title('C. Identity: Blastocoel-Roof PrE Enrichment')
    ax.grid(True, axis='y', alpha=0.25)
    ax.legend(fontsize=8.2, loc='upper right')

    fig.tight_layout()
    fig.savefig(fig_path)
    plt.close(fig)


def commitment_aggregate(times):
    observed = [t for t in times if t is not None]
    return dict(
        n_histories=len(times),
        n_reached_commitment=len(observed),
        n_right_censored=len(times) - len(observed),
        mean_t_commit=float(np.mean(observed)) if observed else None,
    )


def run_benchmark(
    out_dir: Path, data_root: Path, stage4a_json: Path, workers: int = 4,
    history_names: list[str] | None = None,
) -> dict:
    if (out_dir / 'summary.json').exists():
        raise FileExistsError(out_dir / 'summary.json')
    ckpts = default_history_checkpoints(data_root)
    if history_names is not None:
        ckpts = {name: ckpts[name] for name in history_names}
    source_hash = sha256_file(Path(__file__))
    out_dir.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(PROTOCOL, out_dir / 'protocol.md')

    with open(stage4a_json) as f:
        s4a = json.load(f)
    s4a_sha = sha256_file(stage4a_json)

    t0 = time.time()
    # Sequential low-memory (<180 MB peak RSS) streaming extraction before spawning workers
    payloads = []
    for idx_h, (hname, cpath) in enumerate(sorted(ckpts.items()), start=1):
        s4_key = 'h1307_zero' if hname == 'h1307' else hname
        win_pair = s4a['whole_embryo'][f'{s4_key}_backbone_sealed_unif_+1']['fine']['winner_cell_ids']
        t_h = time.time()
        payloads.append(prepare_lightweight_embryo(hname, cpath, win_pair))
        print(f'  [stream {idx_h}/{len(ckpts)}] {hname} extracted in {time.time() - t_h:.1f}s', flush=True)
    gc.collect()

    histories = {}
    if workers > 1:
        with ProcessPoolExecutor(max_workers=min(workers, len(payloads))) as ex:
            futs = {ex.submit(evaluate_prepared_history, pl): pl['history'] for pl in payloads}
            for fut in as_completed(futs):
                res = fut.result()
                histories[res['history']] = res
                print(
                    f"  [{len(histories)}/{len(payloads)}] {res['history']} finished in {res['elapsed_seconds']:.1f}s "
                    f"({sum(c['passed'] for c in res['checks'])}/{len(res['checks'])} checks)",
                    flush=True,
                )
    else:
        for pl in payloads:
            res = evaluate_prepared_history(pl)
            histories[res['history']] = res
            print(f"  [{len(histories)}/{len(payloads)}] {res['history']} finished in {res['elapsed_seconds']:.1f}s", flush=True)

    all_checks = [chk for h in sorted(histories) for chk in histories[h]['checks']]
    n_passed = sum(1 for c in all_checks if c['passed'])

    fig_path = out_dir / 'moving_lumen_icm_summary.png'
    render_summary_figure(histories, fig_path)

    cohort_summary = {}
    for arm in ARMS:
        n_hi = [histories[h]['arms'][arm]['threshold_counts']['0.20_0.80']['N_high'] for h in sorted(histories)]
        g_hi = [histories[h]['arms'][arm]['threshold_counts']['0.20_0.80']['G_high'] for h in sorted(histories)]
        inter = [histories[h]['arms'][arm]['threshold_counts']['0.20_0.80']['intermediate'] for h in sorted(histories)]
        t_coms = [histories[h]['arms'][arm]['t_commit'] for h in sorted(histories)]
        entry = dict(
            mean_N_high=float(np.mean(n_hi)),
            mean_G_high=float(np.mean(g_hi)),
            total_intermediates=int(np.sum(inter)),
            **commitment_aggregate(t_coms),
            mean_f_roof_minus_deep_t10=float(np.mean([histories[h]['arms'][arm]['f_roof_minus_deep_t10'] for h in sorted(histories)])),
            mean_f_roof_minus_deep_end=float(np.mean([histories[h]['arms'][arm]['f_roof_minus_deep_end'] for h in sorted(histories)])),
        )
        if arm != 'no_cavity':
            pre_shares = [histories[h]['arms'][arm]['pre_roof_area_share'] for h in sorted(histories)]
            sort_gaps = [histories[h]['arms'][arm]['radial_sorting_gap'] for h in sorted(histories)]
            ecc_on = [histories[h]['arms'][arm]['onset_eccentricity'] for h in sorted(histories)]
            ecc_end = [histories[h]['arms'][arm]['final_eccentricity'] for h in sorted(histories)]
            entry.update(
                mean_pre_roof_area_share=float(np.mean(pre_shares)),
                sd_pre_roof_area_share=float(np.std(pre_shares)),
                mean_radial_sorting_gap=float(np.mean(sort_gaps)),
                mean_onset_eccentricity=float(np.mean(ecc_on)),
                mean_final_eccentricity=float(np.mean(ecc_end)),
            )
        cohort_summary[arm] = entry

    summary = dict(
        study='blastocyst-moving-lumen-icm-v3',
        protocol_sha256=sha256_file(out_dir / 'protocol.md'),
        runner_sha256=source_hash,
        stage4a_summary_path=str(stage4a_json),
        stage4a_summary_sha256=s4a_sha,
        november_evaluation_embryos_opened=False,
        horizon=HORIZON,
        selected_histories=sorted(histories),
        lumen_wall_fraction_tolerance=LUMEN_WALL_FRACTION_TOL,
        commitment_fraction=COMMITMENT_FRACTION,
        intact_fracs=list(INTACT_FRACS),
        reduced_fracs=list(REDUCED_FRACS),
        arms=list(ARMS),
        elapsed_seconds=float(time.time() - t0),
        checks_total=len(all_checks),
        checks_passed=n_passed,
        all_passed=bool(n_passed == len(all_checks)),
        cohort_summary=cohort_summary,
        histories=histories,
    )
    write_json(out_dir / 'summary.json', summary)
    if not summary['all_passed']:
        failed = [c for c in all_checks if not c['passed']]
        raise RuntimeError(f'{len(failed)} verification checks failed: {failed[:5]}')
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        '--out-dir',
        type=Path,
        default=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-moving-lumen-icm-v3'),
    )
    ap.add_argument(
        '--data-root',
        type=Path,
        default=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks'),
    )
    ap.add_argument('--stage4a-json', type=Path, default=STAGE4A_SUMMARY)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--history', action='append', choices=[f'h{seed}' for seed in range(1301, 1308)])
    args = ap.parse_args()
    summary = run_benchmark(args.out_dir, args.data_root, args.stage4a_json, args.workers, args.history)
    print(
        f"Completed {summary['study']} in {summary['elapsed_seconds']:.1f}s: "
        f"{summary['checks_passed']}/{summary['checks_total']} checks passed."
    )


if __name__ == '__main__':
    main()
