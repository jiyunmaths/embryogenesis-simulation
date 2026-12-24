"""Stage 6 fresh dividing-zygote (1 -> 32 -> 64-cell) cavitation and three-objective coupling."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import gc
import hashlib
import json
import math
from pathlib import Path
import shutil
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial import ConvexHull, HalfspaceIntersection
from scipy.stats import t as student_t

from benchmarks.blastocyst_moving_lumen_icm import (
    C_ADH,
    C_LUM,
    COMMITMENT_FRACTION,
    GAMMA_CAV0,
    GAMMA_CC0,
    LUMEN_WALL_FRACTION_TOL,
    THRESHOLDS,
    WALL_CELL,
    adjoint_site_gradient,
    constrain_compartments,
    fast_power_cell,
    interfacial_energy,
    persistent_commitment,
)
from benchmarks.blastocyst_power_network import ENV_NORMALS
from embryo.extracellular_amount import AmountRegulatoryNetwork, transfer_amount
from embryo.reporting import write_json

PROTOCOL = Path(__file__).resolve().parents[1] / 'docs/blastocyst_dividing_zygote_cavitation_protocol.md'

SEEDS = (1308, 1309, 1310)
ARMS = (
    'no_cavity',
    'unsealed_tj_ko',
    'reduced_inflation',
    'hydraulics_only',
    'two_way_coupled',
    'two_way_shuffled',
    'luminal_fgf_pool',
    'slit_conductance_null',
)
# Arms without an enclosed, dominance-forming blastocoel (excluded from timing/containment gates)
NON_CAVITY_ARMS = ('no_cavity', 'unsealed_tj_ko', 'slit_conductance_null')

# Frozen archived h1301 physical & regulatory constants (zero retuning)
V_CELLS_TOT = 2.1536308122595003
R0_ENV = float(np.cbrt(3.0 * V_CELLS_TOT / (4.0 * np.pi)))
Q_TOT = 0.003424225750158243 * 64.0
U_TOT = 0.0017121128750791216 * 64.0
G_SCALE = 0.8773605986236046
F_INIT = 0.9259544808399375
REG_CFG = dict(
    eta=0.1,
    theta=0.5,
    alpha=10.0,
    K=0.9,
    tau_g=0.1,
    tau_f=0.1,
    length_squared=0.4531189267839659,
)

# Emergent apical polarization & tight-junction sealing parameters
T_COMPACT_ONSET = 4.5
K_POL = 0.85
F_EXT_HALF = 0.08
K_DEPOL = 0.80
S_SEAL = 0.65
DELTA_S_SEAL = 0.08
G_LEAK_OPEN_U = 350.0

# Contact-network hydraulic coarsening & sub-mural 3D foam parameters
V_REF_HYD = 1.0e-4 * V_CELLS_TOT
U_MIN_HYD = 0.01
U_CORE_HYD = 0.10
GAMMA0_HYD = 2.0
G_CONDUIT_HYD = 120.0  # ASSUMED Plateau-border conductance (not measured; dominance is conditional on it)
# Null arm: wide-slit resolved conductance relative to the assumed value
# (docs/blastocyst_resolved_conductance_noise_assessment.md, 2.15e-6 x assumed)
SLIT_CONDUCTANCE_SCALE = 2.15e-6
J_PUMP_INTACT_U = 2.15
J_PUMP_REDUCED_U = 1.18
F_TARGET_INTACT = 0.256
F_TARGET_REDUCED = 0.129
F_3D_ONSET = 0.015
V_DET_POCKET = 0.001 * V_CELLS_TOT
C_HYD_TENSION = 0.22
WALL_CAV_SUBMURAL = 2.60
R_SEED_INIT_MAX = 0.60
R_SEED_RELAX_MAX = 0.66
STEP_DT_DIV = 0.05
STEP_DT_MATURE = 0.08

CLOCKS = {
    'coarse': ('Radau', 1e-7, 1e-9),
    'fine': ('Radau', 1e-9, 1e-11),
}
BDF_CLOCK = ('BDF', 1e-9, 1e-11)


def sha256_file(path: Path) -> str:
    with open(path, 'rb') as fp:
        return hashlib.file_digest(fp, 'sha256').hexdigest()


def smoothstep01(x: float) -> float:
    u = float(np.clip(x, 0.0, 1.0))
    return u * u * (3.0 - 2.0 * u)


def half_polyhedron_volume(
    i: int,
    sites: np.ndarray,
    weights: np.ndarray,
    env_normals: np.ndarray,
    env_offsets: np.ndarray,
    ctr: np.ndarray,
    normal: np.ndarray,
) -> float | None:
    """Exact volume of mother polyhedron half-space (x - ctr) . normal <= 0."""
    n = len(sites)
    others = np.array([k for k in range(n) if k != i], dtype=int)
    if len(others):
        raw_n = 2.0 * (sites[others] - sites[i])
        lens = np.linalg.norm(raw_n, axis=1)
        u_n = raw_n / lens[:, None]
        offs = (np.sum(sites[others] ** 2, axis=1) - sites[i] @ sites[i] - weights[others] + weights[i]) / lens
        A_n = np.vstack((u_n, env_normals, normal[None, :]))
        b_o = np.r_[offs, env_offsets, float(ctr @ normal)]
    else:
        A_n = np.vstack((env_normals, normal[None, :]))
        b_o = np.r_[env_offsets, float(ctr @ normal)]
    pt = ctr - 0.05 * np.cbrt(V_CELLS_TOT / max(n, 1)) * normal
    if np.min(b_o - A_n @ pt) <= 1e-9:
        return None
    try:
        hs = HalfspaceIntersection(np.column_stack((A_n, -b_o)), pt)
        return float(ConvexHull(hs.intersections).volume)
    except Exception:
        return None


def relax_step_guarded(
    sites: np.ndarray,
    geom: dict,
    target_shares: np.ndarray,
    center0: np.ndarray,
    env_normals: np.ndarray,
    env_offsets: np.ndarray,
    T_mat: np.ndarray,
    W_vec: np.ndarray,
    has_lumen: bool,
    step_dt: float = STEP_DT_DIV,
):
    """Constrained Armijo descent keeping optional lumen seed sub-mural."""
    E0 = interfacial_energy(geom, T_mat, W_vec)
    grad = adjoint_site_gradient(sites, geom, env_normals, T_mat, W_vec)
    gnorm2 = float(np.sum(grad * grad))
    if gnorm2 == 0.0:
        return sites, geom, 0.0
    w0 = geom['weights']
    r_env = geom['r_env']
    for bt in range(16):
        dt = step_dt * (0.5 ** bt)
        cand_s = sites - dt * grad
        if has_lumen:
            rel_lum = cand_s[-1] - center0
            nr = float(np.linalg.norm(rel_lum))
            max_r = R_SEED_RELAX_MAX * r_env
            if nr > max_r:
                cand_s[-1] = center0 + rel_lum * (max_r / nr)
        gn = constrain_compartments(cand_s, target_shares, center0, env_normals, env_offsets, w0, tol=1e-9)
        if gn is not None:
            if has_lumen and gn['walls'][-1] > 0.0:
                continue
            E1 = interfacial_energy(gn, T_mat, W_vec)
            if E1 <= E0 + 1e-12:
                return cand_s, gn, float(max(E0 - E1, 0.0))
    return sites, geom, 0.0


def build_all_cell_tension(
    n_cells: int,
    has_lumen: bool,
    icm_mask: np.ndarray | None = None,
    rho_icm: np.ndarray | None = None,
) -> np.ndarray:
    n_tot = n_cells + (1 if has_lumen else 0)
    T_mat = np.full((n_tot, n_tot), GAMMA_CC0)
    np.fill_diagonal(T_mat, 0.0)
    if has_lumen:
        T_mat[n_cells, :n_cells] = T_mat[:n_cells, n_cells] = GAMMA_CAV0
    if icm_mask is not None and rho_icm is not None:
        icm_idx = np.flatnonzero(icm_mask)
        for a_k, i_c in enumerate(icm_idx):
            i_c = int(i_c)
            if has_lumen:
                T_mat[i_c, n_cells] = T_mat[n_cells, i_c] = GAMMA_CAV0 * (1.0 + C_LUM * float(rho_icm[a_k]))
            for b_k, j_c in enumerate(icm_idx):
                if a_k != b_k:
                    j_c = int(j_c)
                    T_mat[i_c, j_c] = GAMMA_CC0 * (1.0 - C_ADH * float(rho_icm[a_k] * rho_icm[b_k]))
    return T_mat


def compute_tj_continuity(areas_cc: np.ndarray, walls_c: np.ndarray, pol: np.ndarray) -> tuple[float, np.ndarray]:
    """Weak-link outer epithelial ring continuity S_TJ in [0, 1] and rim mask."""
    outer = walls_c > 1e-7
    rim_mat = (areas_cc > 1e-5) & outer[:, None] & outer[None, :]
    ii, jj = np.nonzero(np.triu(rim_mat, 1))
    if len(ii) == 0:
        return 0.0, rim_mat
    pair_p = np.maximum(pol[ii] * pol[jj], 1e-6)
    s_tj = float((np.mean(pair_p ** (-2.0))) ** (-0.5))
    return s_tj, rim_mat


def advance_polarity(pol: np.ndarray, areas_cc: np.ndarray, walls_c: np.ndarray, dt: float) -> np.ndarray:
    tot_a = walls_c + areas_cc.sum(axis=1)
    f_ext = walls_c / np.maximum(tot_a, 1e-12)
    drive = K_POL * (f_ext ** 2) / (f_ext ** 2 + F_EXT_HALF ** 2)
    decay = K_DEPOL * (walls_c <= 1e-7).astype(float)
    rate = drive + decay
    p_inf = np.where(rate > 0.0, drive / np.maximum(rate, 1e-12), pol)
    return p_inf + (pol - p_inf) * np.exp(-rate * dt)


def pregenerate_cleavage_plan(seed: int) -> dict:
    """Deterministic lineage division order and tie-break axes for a fresh history."""
    rng = np.random.default_rng(seed)
    # Track simulated addresses cleanly to lock exact batch order for all 6 generations
    addrs = ['']
    gen_batches = []
    tie_vectors = {}
    sign_flips = {}
    for gen in range(6):
        order = rng.permutation(len(addrs)).tolist()
        batches = [order[k : k + 4] for k in range(0, len(order), 4)]
        batch_addrs = [[addrs[idx] for idx in b] for b in batches]
        gen_batches.append(batch_addrs)
        for b in batch_addrs:
            for a_m in b:
                u = rng.normal(size=3)
                u /= np.linalg.norm(u)
                tie_vectors[a_m] = u
                sign_flips[a_m] = -1.0 if rng.random() < 0.5 else 1.0
                idx_m = addrs.index(a_m)
                addrs[idx_m] = a_m + '0'
                addrs.append(a_m + '1')
    return dict(seed=seed, gen_batches=gen_batches, tie_vectors=tie_vectors, sign_flips=sign_flips)


def build_contact_hydraulic_graph(areas_cc: np.ndarray, walls_c: np.ndarray):
    """Extract active contacts (i < j), Plateau-border adjacency, and rim-exposure flags."""
    adj = areas_cc > 1e-5
    ii, jj = np.nonzero(np.triu(adj, 1))
    m_edges = len(ii)
    edge_index = {(int(i), int(j)): idx for idx, (i, j) in enumerate(zip(ii, jj))}
    outer = walls_c > 1e-7
    rim_exposed = np.array([bool(outer[i] and outer[j]) for i, j in zip(ii, jj)], dtype=bool)
    face_areas = np.array([float(areas_cc[i, j]) for i, j in zip(ii, jj)], dtype=float)

    # Two edges share a 3-cell Plateau border iff their 3 cells form a mutual contact triangle
    G_ee = np.zeros((m_edges, m_edges), dtype=float)
    n_c = len(walls_c)
    for a in range(n_c):
        nbrs = np.flatnonzero(adj[a])
        nbrs = nbrs[nbrs > a]
        for idx1 in range(len(nbrs)):
            b = int(nbrs[idx1])
            for idx2 in range(idx1 + 1, len(nbrs)):
                c = int(nbrs[idx2])
                if adj[b, c]:
                    e1 = edge_index[(a, b)]
                    e2 = edge_index[(a, c)]
                    e3 = edge_index[(b, c)]
                    for p, q in ((e1, e2), (e1, e3), (e2, e3)):
                        G_ee[p, q] += G_CONDUIT_HYD
                        G_ee[q, p] += G_CONDUIT_HYD
    return dict(
        edges=list(zip(ii.tolist(), jj.tolist())),
        edge_index=edge_index,
        rim_exposed=rim_exposed,
        face_areas=face_areas,
        G_ee=G_ee,
    )


def integrate_hydraulic_interval(
    V0: np.ndarray,
    graph: dict,
    gamma_edges: np.ndarray,
    j_pump_u: float,
    f_target: float,
    g_leak_u: float,
    dt: float,
    rtol: float = 1e-8,
    atol: float = 1e-10,
    conduit_scale: float = 1.0,
) -> tuple[np.ndarray, float]:
    """Integrate dimensionless Young-Laplace contact microlumens u = V / V_REF_HYD over dt."""
    m = len(V0)
    if m == 0 or (j_pump_u == 0.0 and float(V0.sum()) == 0.0):
        return V0.copy(), 0.0
    G_ee = graph['G_ee'] * conduit_scale
    L_ee = np.diag(G_ee.sum(axis=1)) - G_ee
    rim = graph['rim_exposed'].astype(float)
    u_target = (V_CELLS_TOT * (f_target / (1.0 - f_target))) / V_REF_HYD if f_target > 0.0 else 1.0
    face_rel = graph['face_areas'] / max(float(graph['face_areas'].mean()), 1e-12)
    u0 = V0 / V_REF_HYD

    def pv_terms(u_raw: np.ndarray):
        uc = np.maximum(u_raw, 1e-4)
        rc = np.cbrt(uc)
        den = rc * (uc + U_CORE_HYD)
        pr = gamma_edges * (uc - U_MIN_HYD) / den
        dden = (uc + U_CORE_HYD) / (3.0 * rc * rc) + rc
        dpr = np.where(u_raw > 1e-4, gamma_edges * (den - (uc - U_MIN_HYD) * dden) / (den * den), 0.0)
        du = np.maximum(uc - U_MIN_HYD, 0.0)
        den_g = du * du + U_MIN_HYD * U_MIN_HYD
        gf = (du * du) / den_g
        dgf = np.where(uc > U_MIN_HYD, 2.0 * du * (U_MIN_HYD * U_MIN_HYD) / (den_g * den_g), 0.0)
        pf = 0.04 * face_rel + rc * rc * gf
        dpf = np.where(u_raw > 1e-4, (2.0 / (3.0 * rc)) * gf + rc * rc * dgf, 0.0)
        return uc, rc, pr, dpr, pf, dpf

    def rhs(_t, y_ext):
        u_raw = y_ext[:m]
        uc, rc, pr, _, pf, _ = pv_terms(u_raw)
        u_sum = float(uc.sum())
        sat = max(0.0, 1.0 - u_sum / u_target) if j_pump_u > 0.0 else 0.0
        qp = j_pump_u * sat * pf
        ex = -(L_ee @ pr)
        lk = g_leak_u * rim * (0.5 + rc * rc) * np.maximum(pr, 0.0)
        du_dt = qp + ex - lk
        du_dt = np.where((u_raw <= 1e-6) & (du_dt < 0.0), 0.0, du_dt)
        return np.r_[du_dt, float(lk.sum())]

    def jac(_t, y_ext):
        u_raw = y_ext[:m]
        uc, rc, pr, dpr, pf, dpf = pv_terms(u_raw)
        u_sum = float(uc.sum())
        sat = max(0.0, 1.0 - u_sum / u_target) if j_pump_u > 0.0 else 0.0
        J = np.zeros((m + 1, m + 1))
        J[:m, :m] = -L_ee * dpr[None, :]
        if j_pump_u > 0.0 and u_sum < u_target:
            J[:m, :m] -= (j_pump_u / u_target) * pf[:, None]
        lk_area = 0.5 + rc * rc
        dlk_area = np.where(u_raw > 1e-4, 2.0 / (3.0 * rc), 0.0)
        pr_pos = np.maximum(pr, 0.0)
        dpr_pos = np.where(pr > 0.0, dpr, 0.0)
        dlk = g_leak_u * rim * (dlk_area * pr_pos + lk_area * dpr_pos)
        J[np.diag_indices(m)] += j_pump_u * sat * dpf - dlk
        J[m, :m] = dlk
        return J

    sol = solve_ivp(rhs, (0.0, dt), np.r_[u0, 0.0], method='BDF', jac=jac, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f'Hydraulic ODE failed: {sol.message}')
    V_end = np.maximum(sol.y[:m, -1], 0.0) * V_REF_HYD
    bath_loss = float(sol.y[m, -1]) * V_REF_HYD
    return V_end, bath_loss


def remap_pockets_across_cleavage(
    old_edges: list[tuple[int, int]],
    old_V: np.ndarray,
    old_tracks: dict[int, int],
    next_track_id: int,
    new_graph: dict,
    areas_cc_new: np.ndarray,
    div_children: dict[int, tuple[int, int]],
) -> tuple[np.ndarray, dict[int, int], int, float]:
    """Conservatively remap contact pocket water across cell divisions and track overlap IDs."""
    m_new = len(new_graph['edges'])
    new_V = np.zeros(m_new, dtype=float)
    edge_idx_new = new_graph['edge_index']
    contrib = [dict() for _ in range(m_new)]  # new_e -> {old_e: water_transferred}

    def pair_key(a: int, b: int) -> tuple[int, int]:
        return (a, b) if a < b else (b, a)

    for e_old, (i, j) in enumerate(old_edges):
        vol = float(old_V[e_old])
        if vol <= 0.0:
            continue
        ch_i = div_children.get(i, (i,))
        ch_j = div_children.get(j, (j,))
        cand_pairs = []
        cand_weights = []
        for ci in ch_i:
            for cj in ch_j:
                if ci == cj:
                    continue
                pk = pair_key(ci, cj)
                if pk in edge_idx_new:
                    cand_pairs.append(edge_idx_new[pk])
                    cand_weights.append(float(areas_cc_new[pk[0], pk[1]]))
        if not cand_pairs:
            # Fallback to sister interface or largest incident contact so zero water is ever dropped
            fallback_e = None
            for d_pair in div_children.values():
                pk = pair_key(d_pair[0], d_pair[1])
                if pk in edge_idx_new:
                    fallback_e = edge_idx_new[pk]
                    break
            if fallback_e is None:
                # Route to closest contact sharing any daughter cell
                incident = [
                    idx_e for idx_e, (u_e, v_e) in enumerate(new_graph['edges'])
                    if u_e in (*ch_i, *ch_j) or v_e in (*ch_i, *ch_j)
                ]
                fallback_e = incident[0] if incident else int(np.argmax(new_graph['face_areas']))
            cand_pairs = [fallback_e]
            cand_weights = [1.0]

        w_sum = sum(cand_weights)
        for e_dst, w_val in zip(cand_pairs, cand_weights):
            share = (w_val / w_sum) if w_sum > 0.0 else (1.0 / len(cand_pairs))
            dv = vol * share
            new_V[e_dst] += dv
            contrib[e_dst][e_old] = contrib[e_dst].get(e_old, 0.0) + dv

    v_before = float(old_V.sum())
    v_after = float(new_V.sum())
    remap_err = abs(v_after - v_before) / max(v_before, 1.0)

    # Overlap-based pocket identity propagation:
    # (a) Mutual >50% water-mass continuation across unequal cleavage (mathematically 1-to-1), OR
    # (b) Unique >=30% smaller-mask & >=10% IoU match when unbranched.
    new_tracks = {}
    used_src = set()
    for e_dst in range(m_new):
        if new_V[e_dst] < V_DET_POCKET:
            continue
        for e_src, w_tr in contrib[e_dst].items():
            if e_src in old_tracks and old_V[e_src] >= V_DET_POCKET:
                if w_tr > 0.50 * float(old_V[e_src]) and w_tr > 0.50 * float(new_V[e_dst]):
                    new_tracks[e_dst] = old_tracks[e_src]
                    used_src.add(e_src)
                    break

    qualifying = []
    for e_dst in range(m_new):
        if new_V[e_dst] < V_DET_POCKET or e_dst in new_tracks:
            continue
        for e_src, w_tr in contrib[e_dst].items():
            if e_src not in old_tracks or e_src in used_src or old_V[e_src] < V_DET_POCKET:
                continue
            denom_min = min(float(old_V[e_src]), float(new_V[e_dst]))
            denom_uni = float(old_V[e_src] + new_V[e_dst] - w_tr)
            if denom_min > 0.0 and (w_tr / denom_min >= 0.30) and (w_tr / max(denom_uni, 1e-15) >= 0.10):
                qualifying.append((e_src, e_dst))

    src_deg = {}
    dst_deg = {}
    for s_i, d_i in qualifying:
        src_deg[s_i] = src_deg.get(s_i, 0) + 1
        dst_deg[d_i] = dst_deg.get(d_i, 0) + 1

    for s_i, d_i in qualifying:
        if src_deg[s_i] == 1 and dst_deg[d_i] == 1:
            new_tracks[d_i] = old_tracks[s_i]
    for e_dst in range(m_new):
        if new_V[e_dst] >= V_DET_POCKET and e_dst not in new_tracks:
            new_tracks[e_dst] = next_track_id
            next_track_id += 1

    return new_V, new_tracks, next_track_id, remap_err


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


def integrate_grn_interval(
    net: AmountRegulatoryNetwork,
    y_aug0: np.ndarray,
    t0: float,
    dt: float,
    sample_step: float | None,
    clock_spec: tuple[str, float, float],
) -> tuple[np.ndarray, np.ndarray]:
    method, rtol, atol = clock_spec
    if sample_step is None or dt <= sample_step + 1e-12:
        t_eval = np.array([t0, t0 + dt])
    else:
        n_pts = max(1, int(round(dt / sample_step)))
        t_eval = np.linspace(t0, t0 + dt, n_pts + 1)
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
        raise RuntimeError(f'GRN ODE solve failed ({method}): {sol.message}')
    dim = 2 * net.n + net.m
    if np.any(sol.y[:dim] < -1e-12):
        raise RuntimeError(f'Negative GRN amount encountered ({method}): min={sol.y[:dim].min()}')
    return sol.t, sol.y


def build_reference_cleavage_schedule(seed: int) -> dict:
    """Precompute the shared 1 -> 32 -> 64 reference Hertwig cleavage schedule once per history."""
    plan = pregenerate_cleavage_plan(seed)
    center0 = np.zeros(3)
    base_env = np.full(len(ENV_NORMALS), R0_ENV)
    sites = np.zeros((1, 3))
    vols = np.array([V_CELLS_TOT])
    q_vec = np.array([Q_TOT])
    u_vec = np.array([U_TOT])
    addrs = ['']
    pol = np.array([0.0])

    intervals = []
    for gen_idx, tot_dt in enumerate([1.5, 1.5, 1.5, 1.5, 2.0, 8.0]):
        batches = plan['gen_batches'][gen_idx]
        dt_b = tot_dt / len(batches)
        for b_addrs in batches:
            intervals.append(('cleave', gen_idx, b_addrs, dt_b))
    for _ in range(10):
        intervals.append(('mature', 6, [], 2.0))

    gm_cell = constrain_compartments(sites, vols, center0, ENV_NORMALS, base_env, tol=1e-9)
    max_ref_vol_err = float(gm_cell['rel_vol_err'])
    max_ref_recip_err = float(gm_cell['recip_err'])

    steps = []
    t_cur = 0.0
    for step_kind, gen_idx, batch_addrs, dt_int in intervals:
        div_children = {}
        div_ops = []
        T_amt = None
        icm_pre = None
        if step_kind == 'cleave':
            n_old = len(sites)
            icm_pre = (gm_cell['walls'][:n_old] == 0.0).copy()
            sites_snap = sites.copy()
            n_add = len(batch_addrs)
            T_amt = np.zeros((n_old + n_add, n_old))
            for k in range(n_old):
                T_amt[k, k] = 1.0

            new_s, new_v, new_q, new_u, new_a, new_p = [], [], [], [], [], []
            for k_b, a_m in enumerate(batch_addrs):
                idx = addrs.index(a_m)
                cm = fast_power_cell(
                    int(idx), sites_snap, gm_cell['weights'][:n_old], ENV_NORMALS, base_env,
                    interior_hint=gm_cell['hints'][idx], compute_moments=True,
                )
                evals, evecs = np.linalg.eigh(0.5 * (cm['cov'] + cm['cov'].T))
                if np.sqrt(evals[-1] / max(evals[0], 1e-18)) < 1.03:
                    u = plan['tie_vectors'][a_m]
                else:
                    u = evecs[:, -1] * plan['sign_flips'][a_m]
                vh = half_polyhedron_volume(
                    int(idx), sites_snap, gm_cell['weights'][:n_old], ENV_NORMALS, base_env, cm['vol_ctr'], u,
                )
                f_v = float(np.clip(vh / cm['vol'], 0.485, 0.515)) if vh is not None else 0.5
                r_c = float(np.cbrt(3.0 * cm['vol'] / (4.0 * np.pi)))
                s_m = cm['vol_ctr']
                d1, d2 = s_m - 0.30 * r_c * u, s_m + 0.30 * r_c * u
                for d in (d1, d2):
                    nd = float(np.linalg.norm(d))
                    if nd > 0.88 * R0_ENV:
                        d[:] = d * (0.88 * R0_ENV / nd)

                d2_idx = n_old + k_b
                div_children[int(idx)] = (int(idx), int(d2_idx))
                div_ops.append((int(idx), int(d2_idx), a_m, u.copy(), r_c))

                sites[idx] = d1
                new_s.append(d2)
                vm = vols[idx]
                vols[idx] = f_v * vm
                new_v.append((1.0 - f_v) * vm)
                qm = q_vec[idx]
                q_vec[idx] = 0.5 * qm
                new_q.append(0.5 * qm)
                um = u_vec[idx]
                u_vec[idx] = 0.5 * um
                new_u.append(0.5 * um)
                addrs[idx] = a_m + '0'
                new_a.append(a_m + '1')
                new_p.append(pol[idx])
                T_amt[idx, idx] = f_v
                T_amt[d2_idx, idx] = 1.0 - f_v

            sites = np.vstack([sites, np.array(new_s)])
            vols = np.r_[vols, new_v]
            q_vec = np.r_[q_vec, new_q]
            u_vec = np.r_[u_vec, new_u]
            addrs.extend(new_a)
            pol = np.r_[pol, new_p]

            n_now = len(sites)
            T_cell_unif = np.full((n_now, n_now), GAMMA_CC0)
            np.fill_diagonal(T_cell_unif, 0.0)
            gm_cell = constrain_compartments(sites, vols, center0, ENV_NORMALS, base_env, tol=1e-9)
            for _ in range(2):
                sites, gm_cell, _ = relax_step_guarded(
                    sites, gm_cell, vols, center0, ENV_NORMALS, base_env,
                    T_cell_unif, np.full(n_now, WALL_CELL), has_lumen=False, step_dt=STEP_DT_DIV,
                )
            max_ref_vol_err = max(max_ref_vol_err, float(gm_cell['rel_vol_err']))
            max_ref_recip_err = max(max_ref_recip_err, float(gm_cell['recip_err']))

            walls_b = gm_cell['walls'][:n_now]
            for d_pair in div_children.values():
                for di in d_pair:
                    if walls_b[di] <= 1e-7:
                        pol[di] *= 0.5

        n_now = len(sites)
        areas_cc_ref = np.where(gm_cell['areas'][:n_now, :n_now] > 1e-5, gm_cell['areas'][:n_now, :n_now], 0.0)
        walls_ref = gm_cell['walls'][:n_now].copy()
        icm_mask = (walls_ref == 0.0)

        if t_cur + dt_int > T_COMPACT_ONSET + 1e-12:
            pol = advance_polarity(pol, areas_cc_ref, walls_ref, dt_int)
        s_tj_raw, _ = compute_tj_continuity(areas_cc_ref, walls_ref, pol)
        hyd_graph = build_contact_hydraulic_graph(areas_cc_ref, walls_ref) if t_cur >= 6.0 - 1e-12 else None

        steps.append(dict(
            step_kind=step_kind,
            gen_idx=gen_idx,
            t_start=float(t_cur),
            dt=float(dt_int),
            n_now=n_now,
            addrs=list(addrs),
            vols=vols.copy(),
            q_vec=q_vec.copy(),
            u_vec=u_vec.copy(),
            sites_ref=sites.copy(),
            areas_cc_ref=areas_cc_ref,
            walls_ref=walls_ref,
            icm_mask=icm_mask,
            icm_pre=icm_pre,
            T_amt=T_amt,
            div_children=div_children,
            div_ops=div_ops,
            s_tj_raw=float(s_tj_raw),
            hyd_graph=hyd_graph,
            v_env_ref=float(gm_cell['v_env']),
            r_env_ref=float(gm_cell['r_env']),
            env_ar_ref=float(gm_cell['env_axis_ratio']),
            cells_ar_ref=float(gm_cell['cells_axis_ratio']),
        ))
        t_cur += dt_int

    return dict(
        seed=seed,
        steps=steps,
        max_ref_vol_err=max_ref_vol_err,
        max_ref_recip_err=max_ref_recip_err,
    )


def execute_arm_trajectory(
    ref_sched: dict,
    arm: str,
    clock_spec: tuple[str, float, float],
    pert_sign: float = 1.0,
    precomputed_mech: list[dict] | None = None,
    return_mech: bool = False,
) -> dict | tuple[dict, list[dict]]:
    """Run one complete 1 -> 32 -> 64 -> t=36 trajectory on the shared cleavage schedule."""
    center0 = np.zeros(3)
    base_env = np.full(len(ENV_NORMALS), R0_ENV)
    vols0 = np.array([V_CELLS_TOT])
    init_net = AmountRegulatoryNetwork(
        vols0, REG_CFG['eta'] * vols0, np.zeros((1, 1)), np.array([0]),
        np.array([Q_TOT]), np.array([U_TOT]), REG_CFG['theta'], REG_CFG['length_squared'],
        alpha=REG_CFG['alpha'], K=REG_CFG['K'], tau_g=REG_CFG['tau_g'], tau_f=REG_CFG['tau_f'],
    )
    u_eq = init_net.kinetics.uniform()
    n_star = float(u_eq[0])
    a0 = init_net.amounts(np.r_[[u_eq[0]], [u_eq[1]], [F_INIT]])
    q0_total = float(a0[2:].sum())
    y_aug = np.r_[a0, 0.0, 0.0, 0.0]

    use_lum_pool = (arm == 'luminal_fgf_pool')
    has_lum_pool_state = False
    has_3d_lumen = False
    s_cells_3d = None
    s_lum = None
    w_3d = None
    prev_scale = 1.0

    if arm == 'no_cavity':
        j_pump_u = 0.0
        f_target = 0.0
    elif arm == 'reduced_inflation':
        j_pump_u = J_PUMP_REDUCED_U
        f_target = F_TARGET_REDUCED
    else:
        j_pump_u = J_PUMP_INTACT_U
        f_target = F_TARGET_INTACT

    t_seal = None
    t_inflate = None
    hyd_V = None
    prev_hyd_graph = None
    pocket_tracks = {}
    next_track_id = 1
    prev_leader_track = None
    rank_swap_events = []
    cum_bath_loss = 0.0
    max_div_water_err = 0.0
    max_grn_remap_err = 0.0
    max_vol_err = float(ref_sched['max_ref_vol_err'])
    max_recip_err = float(ref_sched['max_ref_recip_err'])
    lumen_wall_records = []
    obs_records = []
    wave6_families = []
    sample_t_post16 = []
    sample_conc_post16 = []
    saved_mech = []

    vols_prev = vols0
    q_prev = np.array([Q_TOT])
    u_prev = np.array([U_TOT])
    f_cav_prev = 0.0

    for k_step, st in enumerate(ref_sched['steps']):
        step_kind = st['step_kind']
        gen_idx = st['gen_idx']
        t_cur = st['t_start']
        dt_int = st['dt']
        n_now = st['n_now']
        vols = st['vols']
        q_vec = st['q_vec']
        u_vec = st['u_vec']
        addrs = st['addrs']
        icm_mask = st['icm_mask']

        if step_kind == 'cleave':
            n_old = len(vols_prev)
            dim_old = 2 * n_old + (n_old + 1 if has_lum_pool_state else n_old)
            if gen_idx == 5:
                caps_old = REG_CFG['eta'] * vols_prev
                if has_lum_pool_state:
                    f_c_old = f_cav_prev
                    caps_old = np.r_[caps_old, REG_CFG['eta'] * V_CELLS_TOT * (f_c_old / max(1.0 - f_c_old, 1e-6))]
                net_pre = AmountRegulatoryNetwork(
                    vols_prev, caps_old, np.zeros((len(caps_old), len(caps_old))), np.arange(n_old),
                    q_prev, u_prev, REG_CFG['theta'], REG_CFG['length_squared'],
                    alpha=REG_CFG['alpha'], K=REG_CFG['K'], tau_g=REG_CFG['tau_g'], tau_f=REG_CFG['tau_f'],
                )
                conc_pre = net_pre.concentrations(y_aug[:dim_old])
                cls_pre = net_pre.kinetics.classify(conc_pre[: 3 * n_old], (0.20, 0.80))
                for idx_m, _, a_m, _, _ in st['div_ops']:
                    wave6_families.append(dict(
                        mother_address=a_m,
                        d0_address=a_m + '0',
                        d1_address=a_m + '1',
                        t_div=float(t_cur),
                        mother_was_icm=bool(st['icm_pre'][idx_m]),
                        mother_label=int(cls_pre[idx_m]),
                    ))

            T_amt = st['T_amt']
            N_amt_new = transfer_amount(y_aug[:n_old], T_amt)
            G_amt_new = transfer_amount(y_aug[n_old : 2 * n_old], T_amt)
            if has_lum_pool_state:
                W_amt = np.zeros((n_now + 1, n_old + 1))
                W_amt[:n_now, :n_old] = T_amt
                W_amt[-1, -1] = 1.0
                Q_amt_new = transfer_amount(y_aug[2 * n_old : dim_old], W_amt)
            else:
                Q_amt_new = transfer_amount(y_aug[2 * n_old : dim_old], T_amt)
            err_n = abs(float(N_amt_new.sum()) - float(y_aug[:n_old].sum())) / max(float(y_aug[:n_old].sum()), 1.0)
            err_q = abs(float(Q_amt_new.sum()) - float(y_aug[2 * n_old : dim_old].sum())) / max(float(y_aug[2 * n_old : dim_old].sum()), 1.0)
            max_grn_remap_err = max(max_grn_remap_err, err_n, err_q)
            y_aug = np.r_[N_amt_new, G_amt_new, Q_amt_new, y_aug[dim_old : dim_old + 3]]

            if gen_idx == 5:
                caps_b = REG_CFG['eta'] * vols
                if has_lum_pool_state:
                    f_cb = f_cav_prev
                    caps_b = np.r_[caps_b, REG_CFG['eta'] * V_CELLS_TOT * (f_cb / max(1.0 - f_cb, 1e-6))]
                net_b = AmountRegulatoryNetwork(
                    vols, caps_b, np.zeros((len(caps_b), len(caps_b))), np.arange(n_now),
                    q_vec, u_vec, REG_CFG['theta'], REG_CFG['length_squared'],
                    alpha=REG_CFG['alpha'], K=REG_CFG['K'], tau_g=REG_CFG['tau_g'], tau_f=REG_CFG['tau_f'],
                )
                dim_b = 2 * n_now + len(caps_b)
                cls_b = net_b.kinetics.classify(net_b.concentrations(y_aug[:dim_b])[: 3 * n_now], (0.20, 0.80))
                for fam in wave6_families[-len(st['div_ops']) :]:
                    i0 = addrs.index(fam['d0_address'])
                    i1 = addrs.index(fam['d1_address'])
                    fam['d0_birth_icm'] = bool(icm_mask[i0])
                    fam['d1_birth_icm'] = bool(icm_mask[i1])
                    fam['d0_birth_label'] = int(cls_b[i0])
                    fam['d1_birth_label'] = int(cls_b[i1])

        vols_prev = vols
        q_prev = q_vec
        u_prev = u_vec

        if precomputed_mech is not None:
            pm = precomputed_mech[k_step]
            s_tj = pm['s_tj']
            t_seal = pm['t_seal']
            t_inflate = pm['t_inflate']
            f_cav = pm['f_cav']
            cum_bath_loss = pm['cum_bath_loss']
            max_div_water_err = pm['max_div_water_err']
            rank_swap_events = pm['rank_swap_events']
            n_det_pockets = pm['n_det_pockets']
            dom_share = pm['dom_share']
            leader_tid = pm['leader_tid']
            a_scale = pm['a_scale']
            areas_cc_eff = pm['areas_cc_eff']
            roof_areas = pm['roof_areas']
            ecc_3d = pm['ecc_3d']
            inner_edge_r = pm['inner_edge_r']
            outer_edge_r = pm['outer_edge_r']
            r_env_cur = pm['r_env_cur']
            env_ar = pm['env_ar']
            cells_ar = pm['cells_ar']
            max_vol_err = max(max_vol_err, pm['max_vol_err'])
            max_recip_err = max(max_recip_err, pm['max_recip_err'])
            if pm['wall_rec'] is not None:
                lumen_wall_records.append(pm['wall_rec'])
            gm_3d_final_ctr = pm['cav_ctr']
            gm_3d_cell_ctrs = pm['cell_ctrs']
        else:
            s_tj = 0.0 if arm == 'unsealed_tj_ko' else st['s_tj_raw']
            if t_seal is None and s_tj >= S_SEAL:
                t_seal = float(t_cur + dt_int)
            seal_factor = smoothstep01((s_tj - S_SEAL) / DELTA_S_SEAL)
            g_leak_u = G_LEAK_OPEN_U * (1.0 - seal_factor)

            if t_cur >= 6.0 - 1e-12:
                hyd_graph = st['hyd_graph']
                if hyd_V is None:
                    fa = hyd_graph['face_areas']
                    za = (fa - fa.mean()) / max(float(fa.std()), 1e-12)
                    za /= max(float(np.max(np.abs(za))), 1e-12)
                    r0 = 1.0 + 0.01 * pert_sign * za
                    hyd_V = 2.0 * V_REF_HYD * (r0 ** 3) / float(np.sum(r0 ** 3))
                    prev_hyd_graph = hyd_graph
                    pocket_tracks = {}
                elif step_kind == 'cleave':
                    hyd_V, pocket_tracks, next_track_id, w_err = remap_pockets_across_cleavage(
                        prev_hyd_graph['edges'], hyd_V, pocket_tracks, next_track_id,
                        hyd_graph, st['areas_cc_ref'], st['div_children'],
                    )
                    max_div_water_err = max(max_div_water_err, w_err)
                    prev_hyd_graph = hyd_graph

                N_cur = y_aug[:n_now] / vols
                rho_icm = None
                rho_all = np.zeros(n_now)
                if arm in ('two_way_coupled', 'two_way_shuffled') and icm_mask.any():
                    icm_idx = np.flatnonzero(icm_mask)
                    rho_raw = np.tanh(np.log(np.maximum(N_cur[icm_idx], 1e-12) / n_star))
                    if arm == 'two_way_shuffled' and len(icm_idx) > 1:
                        rho_raw = np.roll(rho_raw, 1)
                    rho_icm = rho_raw
                    rho_all[icm_idx] = rho_raw

                gamma_edges = np.array([
                    GAMMA0_HYD * (1.0 + 0.5 * C_HYD_TENSION * (rho_all[i] + rho_all[j]))
                    for i, j in hyd_graph['edges']
                ], dtype=float)

                hyd_V, d_bath = integrate_hydraulic_interval(
                    hyd_V, hyd_graph, gamma_edges, j_pump_u, f_target, g_leak_u, dt_int,
                    conduit_scale=(SLIT_CONDUCTANCE_SCALE if arm == 'slit_conductance_null' else 1.0),
                )
                cum_bath_loss += d_bath

                for e_i in range(len(hyd_V)):
                    if hyd_V[e_i] >= V_DET_POCKET and e_i not in pocket_tracks:
                        pocket_tracks[e_i] = next_track_id
                        next_track_id += 1
                    elif hyd_V[e_i] < V_DET_POCKET and e_i in pocket_tracks:
                        del pocket_tracks[e_i]

                det_edges = [e_i for e_i in range(len(hyd_V)) if hyd_V[e_i] >= V_DET_POCKET]
                det_edges.sort(key=lambda e_i: hyd_V[e_i], reverse=True)
                if det_edges:
                    cur_leader_track = pocket_tracks[det_edges[0]]
                    if prev_leader_track is not None and cur_leader_track != prev_leader_track:
                        active_tracks = {pocket_tracks[e_i]: e_i for e_i in det_edges}
                        if prev_leader_track in active_tracks:
                            rank_swap_events.append(dict(
                                time=float(t_cur + dt_int),
                                old_track=int(prev_leader_track),
                                new_track=int(cur_leader_track),
                                old_vol=float(hyd_V[active_tracks[prev_leader_track]]),
                                new_vol=float(hyd_V[det_edges[0]]),
                            ))
                    prev_leader_track = cur_leader_track

                v_lum_tot = float(hyd_V.sum())
                f_cav = v_lum_tot / (V_CELLS_TOT + v_lum_tot)
                if t_inflate is None and f_cav >= 0.02:
                    t_inflate = float(t_cur + dt_int)
                tot_hyd = float(hyd_V.sum())
                n_det_pockets = len(det_edges)
                dom_share = (float(hyd_V[det_edges[0]]) / tot_hyd) if (det_edges and tot_hyd > 0.0) else None
                leader_tid = int(pocket_tracks[det_edges[0]]) if det_edges else None
            else:
                f_cav = 0.0
                rho_icm = None
                n_det_pockets = 0
                dom_share = None
                leader_tid = None

            wall_rec = None
            # A single explicit 3D blastocoel compartment is only represented for arms whose
            # hydraulic network can coarsen (the slit null keeps water as distributed microlumens).
            if f_cav >= F_3D_ONSET and arm not in ('no_cavity', 'slit_conductance_null'):
                scale = (1.0 - f_cav) ** (-1.0 / 3.0)
                env_f = base_env * scale
                r_env_f = R0_ENV * scale
                ref_s = st['sites_ref'] * scale
                edge_ctrs = np.array([0.5 * (ref_s[i] + ref_s[j]) for i, j in st['hyd_graph']['edges']])
                hyd_ctr = np.average(edge_ctrs, axis=0, weights=np.maximum(hyd_V, 1e-18))
                dir_v = hyd_ctr - center0
                ndir = float(np.linalg.norm(dir_v))
                target_seed = (
                    center0 + dir_v * (min(ndir, R_SEED_INIT_MAX * r_env_f) / max(ndir, 1e-12))
                    if ndir > 1e-9 else np.array([0.35 * r_env_f, 0.0, 0.0])
                )

                if not has_3d_lumen or s_cells_3d is None or s_lum is None:
                    s_cells_3d = ref_s.copy()
                    s_lum = target_seed.copy()
                    has_3d_lumen = True
                    w_3d = None
                else:
                    ratio_sc = scale / max(prev_scale, 1e-12)
                    s_cells_3d = s_cells_3d * ratio_sc
                    s_lum = s_lum * ratio_sc
                    if step_kind == 'cleave':
                        new_3d_daughters = []
                        for idx_m, _, _, u_m, r_c_ref in st['div_ops']:
                            sm = s_cells_3d[idx_m].copy()
                            rc_3d = r_c_ref * scale
                            d1 = sm - 0.30 * rc_3d * u_m
                            d2 = sm + 0.30 * rc_3d * u_m
                            for d in (d1, d2):
                                nd = float(np.linalg.norm(d))
                                if nd > 0.88 * r_env_f:
                                    d[:] = d * (0.88 * r_env_f / nd)
                            s_cells_3d[idx_m] = d1
                            new_3d_daughters.append(d2)
                        s_cells_3d = np.vstack([s_cells_3d, np.array(new_3d_daughters)])
                        w_3d = None
                    if len(s_cells_3d) != n_now:
                        # Defensive re-seed from the reference foam if 3D coupling was interrupted
                        s_cells_3d = ref_s.copy()
                        w_3d = None
                    blend = 0.25 if f_cav < 0.08 else 0.05
                    s_lum = (1.0 - blend) * s_lum + blend * target_seed
                    ns = float(np.linalg.norm(s_lum - center0))
                    if ns > R_SEED_RELAX_MAX * r_env_f:
                        s_lum = center0 + (s_lum - center0) * (R_SEED_RELAX_MAX * r_env_f / ns)

                prev_scale = scale
                s_all = np.vstack([s_cells_3d, s_lum[None, :]])
                shares_3d = np.r_[vols / vols.sum() * (1.0 - f_cav), f_cav]
                gm_3d = constrain_compartments(s_all, shares_3d, center0, ENV_NORMALS, env_f, w_3d, tol=1e-9)
                if gm_3d is None:
                    s_all[-1] = target_seed
                    gm_3d = constrain_compartments(s_all, shares_3d, center0, ENV_NORMALS, env_f, None, tol=1e-9)
                if gm_3d is None:
                    s_all = np.vstack([ref_s, target_seed[None, :]])
                    gm_3d = constrain_compartments(s_all, shares_3d, center0, ENV_NORMALS, env_f, None, tol=1e-9)
                if gm_3d is None:
                    raise RuntimeError(f'3D cavity constraint failed at t={t_cur + dt_int:.2f}, f_cav={f_cav:.4f}')

                T_3d = build_all_cell_tension(n_now, has_lumen=True, icm_mask=icm_mask, rho_icm=rho_icm)
                W_3d = np.r_[np.full(n_now, WALL_CELL), WALL_CAV_SUBMURAL]
                n_rel = 1 if step_kind == 'cleave' else 2
                dt_rel = STEP_DT_DIV if step_kind == 'cleave' else STEP_DT_MATURE
                for _ in range(n_rel):
                    s_all, gm_3d, _ = relax_step_guarded(
                        s_all, gm_3d, shares_3d, center0, ENV_NORMALS, env_f,
                        T_3d, W_3d, has_lumen=True, step_dt=dt_rel,
                    )
                s_cells_3d = s_all[:n_now].copy()
                s_lum = s_all[-1].copy()
                w_3d = gm_3d['weights']
                max_vol_err = max(max_vol_err, float(gm_3d['rel_vol_err']))
                max_recip_err = max(max_recip_err, float(gm_3d['recip_err']))

                a_scale = (st['v_env_ref'] / gm_3d['v_env']) ** (2.0 / 3.0)
                areas_cc_eff = np.where(gm_3d['areas'][:n_now, :n_now] > 1e-5, gm_3d['areas'][:n_now, :n_now], 0.0)
                roof_areas = gm_3d['areas'][:n_now, n_now].copy()
                lum_wall_a = float(gm_3d['walls'][n_now])
                lum_wall_frac = lum_wall_a / max(float(gm_3d['walls'].sum()), 1e-12)
                wall_rec = dict(
                    time=float(t_cur + dt_int),
                    n_cells=n_now,
                    f_cav=float(f_cav),
                    lumen_wall_area=lum_wall_a,
                    lumen_wall_fraction=lum_wall_frac,
                    contained=bool(lum_wall_frac <= LUMEN_WALL_FRACTION_TOL),
                )
                lumen_wall_records.append(wall_rec)
                cav_ctr = gm_3d['vol_ctrs'][n_now].copy()
                gm_3d_final_ctr = cav_ctr
                gm_3d_cell_ctrs = gm_3d['vol_ctrs'][:n_now].copy()
                r_env_cur = float(gm_3d['r_env'])
                ecc_3d = float(np.linalg.norm(cav_ctr - center0) / r_env_cur)
                others_l = np.arange(n_now, dtype=int)
                raw_nl = 2.0 * (s_all[others_l] - s_all[n_now])
                ll = np.linalg.norm(raw_nl, axis=1)
                unl = raw_nl / ll[:, None]
                offl = (np.sum(s_all[others_l] ** 2, axis=1) - s_all[n_now] @ s_all[n_now] - w_3d[others_l] + w_3d[n_now]) / ll
                hs_l = HalfspaceIntersection(
                    np.column_stack((np.vstack((unl, ENV_NORMALS)), -np.r_[offl, env_f])),
                    gm_3d['hints'][n_now],
                )
                axis_u = (cav_ctr - center0) / max(float(np.linalg.norm(cav_ctr - center0)), 1e-12)
                proj_r = ((hs_l.intersections - center0) @ axis_u) / r_env_cur
                inner_edge_r = float(np.min(proj_r))
                outer_edge_r = float(np.max(proj_r))
                env_ar = float(gm_3d['env_axis_ratio'])
                cells_ar = float(gm_3d['cells_axis_ratio'])
            else:
                a_scale = 1.0
                areas_cc_eff = st['areas_cc_ref']
                roof_areas = np.zeros(n_now)
                gm_3d_final_ctr = None
                gm_3d_cell_ctrs = None
                r_env_cur = st['r_env_ref']
                ecc_3d = None
                inner_edge_r = None
                outer_edge_r = None
                env_ar = st['env_ar_ref']
                cells_ar = st['cells_ar_ref']

            if return_mech:
                saved_mech.append(dict(
                    s_tj=s_tj,
                    t_seal=t_seal,
                    t_inflate=t_inflate,
                    f_cav=f_cav,
                    cum_bath_loss=cum_bath_loss,
                    max_div_water_err=max_div_water_err,
                    rank_swap_events=list(rank_swap_events),
                    n_det_pockets=n_det_pockets,
                    dom_share=dom_share,
                    leader_tid=leader_tid,
                    a_scale=a_scale,
                    areas_cc_eff=areas_cc_eff,
                    roof_areas=roof_areas,
                    ecc_3d=ecc_3d,
                    inner_edge_r=inner_edge_r,
                    outer_edge_r=outer_edge_r,
                    r_env_cur=r_env_cur,
                    env_ar=env_ar,
                    cells_ar=cells_ar,
                    max_vol_err=max_vol_err,
                    max_recip_err=max_recip_err,
                    wall_rec=wall_rec,
                    cav_ctr=gm_3d_final_ctr,
                    cell_ctrs=gm_3d_cell_ctrs,
                ))

        g_cc = G_SCALE * a_scale * areas_cc_eff
        np.fill_diagonal(g_cc, 0.0)
        if use_lum_pool and gm_3d_final_ctr is not None:
            if not has_lum_pool_state:
                dim_prev = 3 * n_now
                y_aug = np.r_[y_aug[:dim_prev], 0.0, y_aug[dim_prev : dim_prev + 3]]
                has_lum_pool_state = True
            v_cav_ref = V_CELLS_TOT * (f_cav / max(1.0 - f_cav, 1e-6))
            caps = np.r_[REG_CFG['eta'] * vols, REG_CFG['eta'] * v_cav_ref]
            g_ext = np.zeros((n_now + 1, n_now + 1))
            g_ext[:n_now, :n_now] = g_cc
            g_lum = G_SCALE * a_scale * np.where(icm_mask, roof_areas, 0.0)
            g_ext[:n_now, n_now] = g_ext[n_now, :n_now] = g_lum
            b_dec = np.r_[np.full(n_now, REG_CFG['theta']), 0.0]
        else:
            caps = REG_CFG['eta'] * vols
            g_ext = g_cc
            b_dec = REG_CFG['theta']

        net = AmountRegulatoryNetwork(
            vols, caps, g_ext, np.arange(n_now), q_vec, u_vec, b_dec, REG_CFG['length_squared'],
            alpha=REG_CFG['alpha'], K=REG_CFG['K'], tau_g=REG_CFG['tau_g'], tau_f=REG_CFG['tau_f'],
        )
        dim_cur = 2 * net.n + net.m
        ts_int, ys_int = integrate_grn_interval(
            net, y_aug, t_cur, dt_int, sample_step=(0.5 if t_cur >= 6.0 - 1e-12 else None), clock_spec=clock_spec,
        )
        y_aug = ys_int[:, -1].copy()
        t_end = float(t_cur + dt_int)
        f_cav_prev = float(f_cav)

        if n_now == 64:
            start_col = 0 if len(sample_t_post16) == 0 else 1
            for col in range(start_col, ys_int.shape[1]):
                sample_t_post16.append(float(ts_int[col]))
                sample_conc_post16.append(net.concentrations(ys_int[:dim_cur, col]))

        if t_end >= 6.0 - 1e-12:
            conc_now = net.concentrations(y_aug[:dim_cur])
            cls_now = net.kinetics.classify(conc_now[: 3 * n_now], (0.20, 0.80))
            icm_cls = cls_now[icm_mask]
            obs_records.append(dict(
                time=t_end,
                n_cells=n_now,
                n_icm=int(icm_mask.sum()),
                s_tj=float(s_tj),
                f_cav=float(f_cav),
                n_resolved_pockets=int(n_det_pockets),
                largest_pocket_share=dom_share,
                leader_track_id=leader_tid,
                eccentricity_3d=ecc_3d,
                inner_edge_r=inner_edge_r,
                outer_edge_r=outer_edge_r,
                r_env=r_env_cur,
                env_axis_ratio=env_ar,
                cells_axis_ratio=cells_ar,
                icm_N_high=int((icm_cls == 1).sum()),
                icm_G_high=int((icm_cls == -1).sum()),
                icm_intermediate=int((icm_cls == 0).sum()),
            ))

    t_dominant = None
    for idx_o in range(len(obs_records) - 2):
        win = obs_records[idx_o : idx_o + 3]
        if all(w['n_resolved_pockets'] >= 1 and (w['largest_pocket_share'] or 0.0) >= 0.80 for w in win):
            t_dominant = float(win[0]['time'])
            break

    st_last = ref_sched['steps'][-1]
    icm_final = np.flatnonzero(st_last['icm_mask'])
    n_icm_final = len(icm_final)
    st_arr = np.array(sample_t_post16)
    sc_arr = np.array(sample_conc_post16)
    icm_conc_post16 = np.column_stack([
        sc_arr[:, icm_final],
        sc_arr[:, 64 + icm_final],
        sc_arr[:, 128 + icm_final],
    ])
    icm_net_dummy = AmountRegulatoryNetwork(
        vols[icm_final], REG_CFG['eta'] * vols[icm_final], np.zeros((n_icm_final, n_icm_final)),
        np.arange(n_icm_final), q_vec[icm_final], u_vec[icm_final], REG_CFG['theta'], REG_CFG['length_squared'],
    )
    labels_post16 = icm_net_dummy.kinetics.classify(icm_conc_post16, (0.20, 0.80))
    t_commit_post16, _ = persistent_commitment(st_arr, labels_post16)

    t_commit = t_commit_post16
    if t_commit_post16 is not None and abs(t_commit_post16 - 16.0) < 1e-9:
        div_obs = [r for r in obs_records if 8.0 <= r['time'] <= 16.0 and r['n_icm'] > 0]
        for idx_d in range(len(div_obs)):
            if all((w['icm_N_high'] + w['icm_G_high']) / w['n_icm'] >= COMMITMENT_FRACTION for w in div_obs[idx_d:]):
                t_commit = float(div_obs[idx_d]['time'])
                break

    c_end = sc_arr[-1]
    c_icm_end = icm_conc_post16[-1]
    cls_end_all = net.kinetics.classify(c_end[:192], (0.20, 0.80))
    cls_icm_end = cls_end_all[icm_final]

    threshold_counts = {}
    for lo, hi in THRESHOLDS:
        cb = icm_net_dummy.kinetics.classify(c_icm_end, (lo, hi))
        threshold_counts[f'{lo:.2f}_{hi:.2f}'] = dict(
            N_high=int((cb == 1).sum()),
            G_high=int((cb == -1).sum()),
            intermediate=int((cb == 0).sum()),
        )

    F_icm_end = c_end[128 + icm_final]
    f_icm_cv = float(np.std(F_icm_end) / max(float(np.mean(F_icm_end)), 1e-12))
    f_lum_end = float(c_end[192]) if has_lum_pool_state else None

    if gm_3d_final_ctr is not None:
        roof_icm = roof_areas[icm_final]
        rm = roof_icm > 1e-4
        f_roof_minus_deep = (
            float(F_icm_end[rm].mean() - F_icm_end[~rm].mean())
            if (rm.any() and (~rm).any()) else 0.0
        )
        tot_roof = float(roof_icm.sum())
        pre_roof_share = float(roof_icm[cls_icm_end == -1].sum() / tot_roof) if tot_roof > 1e-8 else 0.0
        epi_roof_share = float(roof_icm[cls_icm_end == 1].sum() / tot_roof) if tot_roof > 1e-8 else 0.0
        d_lum = np.linalg.norm(gm_3d_cell_ctrs[icm_final] - gm_3d_final_ctr, axis=1)
        sorting_gap = (
            float((d_lum[cls_icm_end == 1].mean() - d_lum[cls_icm_end == -1].mean()) / r_env_cur)
            if ((cls_icm_end == 1).any() and (cls_icm_end == -1).any()) else 0.0
        )
        final_cav_ctr = gm_3d_final_ctr.tolist()
        final_r_env = float(r_env_cur)
    else:
        f_roof_minus_deep = 0.0
        pre_roof_share = None
        epi_roof_share = None
        sorting_gap = None
        final_cav_ctr = None
        final_r_env = float(r_env_cur)

    cav_frames = [r for r in obs_records if r['eccentricity_3d'] is not None and r['f_cav'] >= 0.02]
    if len(cav_frames) >= 2:
        c0_f, cp_f = cav_frames[0], cav_frames[-1]
        r0_rel = float(c0_f['f_cav'] ** (1.0 / 3.0))
        rp_rel = float(cp_f['f_cav'] ** (1.0 / 3.0))
        pred_ep = abs(c0_f['eccentricity_3d'] + r0_rel - rp_rel)
        obs_shift = float(cp_f['eccentricity_3d'] - c0_f['eccentricity_3d'])
        pred_shift = float(pred_ep - c0_f['eccentricity_3d'])
        expansion_residual = float(cp_f['eccentricity_3d'] - pred_ep)
        outer_edge_shift = float(cp_f['outer_edge_r'] - c0_f['outer_edge_r'])
        inner_edge_shift = float(cp_f['inner_edge_r'] - c0_f['inner_edge_r'])
    else:
        obs_shift = pred_shift = expansion_residual = outer_edge_shift = inner_edge_shift = None

    icm_set_final = set(icm_final.tolist())
    for fam in wave6_families:
        i0 = addrs.index(fam['d0_address'])
        i1 = addrs.index(fam['d1_address'])
        fam['d0_end_icm'] = (i0 in icm_set_final)
        fam['d1_end_icm'] = (i1 in icm_set_final)
        fam['d0_end_label'] = int(cls_end_all[i0])
        fam['d1_end_label'] = int(cls_end_all[i1])

    icm_mothers = [f for f in wave6_families if f['mother_was_icm']]
    plastic_icm_mothers = [f for f in icm_mothers if f['mother_label'] == 0]
    resolved_icm_mothers = [f for f in icm_mothers if f['mother_label'] != 0]
    icm_daughters_of_resolved = [
        (f['mother_label'], d_lbl)
        for f in resolved_icm_mothers
        for d_icm, d_lbl in ((f['d0_end_icm'], f['d0_end_label']), (f['d1_end_icm'], f['d1_end_label']))
        if d_icm
    ]
    retained_cnt = sum(1 for m_lbl, d_lbl in icm_daughters_of_resolved if m_lbl == d_lbl)
    both_icm_sisters = [f for f in wave6_families if f['d0_end_icm'] and f['d1_end_icm']]
    concordant_sisters = sum(1 for f in both_icm_sisters if f['d0_end_label'] == f['d1_end_label'] and f['d0_end_label'] != 0)

    dim_end = 2 * net.n + net.m
    q_end_total = float(y_aug[2 * net.n : dim_end].sum())
    cum_sec, cum_bulk, cum_up = float(y_aug[dim_end]), float(y_aug[dim_end + 1]), float(y_aug[dim_end + 2])
    f_budget_res = abs((q_end_total - q0_total) - (cum_sec - cum_bulk - cum_up)) / max(cum_sec + abs(q0_total), 1.0)
    vol_cons_err = abs(float(vols.sum()) - V_CELLS_TOT) / V_CELLS_TOT
    q_cons_err = abs(float(q_vec.sum()) - Q_TOT) / Q_TOT

    all_contained = all(r['contained'] for r in lumen_wall_records) if lumen_wall_records else None

    out = dict(
        arm=arm,
        clock=clock_spec[0],
        pert_sign=pert_sign,
        n_final_cells=n_now,
        n_icm=n_icm_final,
        t_seal=t_seal,
        t_inflate=t_inflate,
        t_dominant=t_dominant,
        t_commit=t_commit,
        timing_ordered=(
            bool(t_seal is not None and t_inflate is not None and t_commit is not None and t_seal < t_inflate < t_commit)
            if arm not in NON_CAVITY_ARMS else None
        ),
        final_f_cav=float(obs_records[-1]['f_cav']),
        final_s_tj=float(obs_records[-1]['s_tj']),
        cum_bath_loss=cum_bath_loss,
        n_rank_swaps=len(rank_swap_events),
        rank_swaps=rank_swap_events,
        onset_eccentricity=float(cav_frames[0]['eccentricity_3d']) if cav_frames else None,
        final_eccentricity=float(cav_frames[-1]['eccentricity_3d']) if cav_frames else None,
        observed_ecc_shift=obs_shift,
        expansion_predicted_shift=pred_shift,
        expansion_residual=expansion_residual,
        inner_edge_shift=inner_edge_shift,
        outer_edge_shift=outer_edge_shift,
        final_env_axis_ratio=float(obs_records[-1]['env_axis_ratio']),
        final_cells_axis_ratio=float(obs_records[-1]['cells_axis_ratio']),
        final_cav_ctr=final_cav_ctr,
        final_r_env=final_r_env,
        threshold_counts=threshold_counts,
        icm_end_labels=cls_icm_end.tolist(),
        icm_end_N=c_icm_end[:n_icm_final].tolist(),
        icm_end_G=c_icm_end[n_icm_final : 2 * n_icm_final].tolist(),
        f_icm_cv_end=f_icm_cv,
        f_roof_minus_deep_end=f_roof_minus_deep,
        f_lum_end=f_lum_end,
        pre_roof_share=pre_roof_share,
        epi_roof_share=epi_roof_share,
        radial_sorting_gap=sorting_gap,
        daughter_inheritance=dict(
            n_wave6_mothers=len(wave6_families),
            n_icm_mothers_at_div=len(icm_mothers),
            n_plastic_icm_mothers_at_div=len(plastic_icm_mothers),
            n_resolved_icm_mothers_at_div=len(resolved_icm_mothers),
            n_icm_daughters_from_resolved=len(icm_daughters_of_resolved),
            n_icm_daughters_retained=retained_cnt,
            retention_fraction=(retained_cnt / len(icm_daughters_of_resolved)) if icm_daughters_of_resolved else None,
            n_both_icm_sister_pairs=len(both_icm_sisters),
            n_concordant_icm_sister_pairs=concordant_sisters,
        ),
        containment=dict(
            n_3d_epochs=len(lumen_wall_records),
            max_lumen_wall_fraction=max((r['lumen_wall_fraction'] for r in lumen_wall_records), default=0.0),
            all_contained=all_contained,
            epochs=lumen_wall_records,
        ),
        numerics=dict(
            max_laguerre_vol_err=max_vol_err,
            max_face_recip_err=max_recip_err,
            max_div_water_remap_err=max_div_water_err,
            max_grn_div_remap_err=max_grn_remap_err,
            f_ode_budget_residual=f_budget_res,
            cell_vol_conservation_err=vol_cons_err,
            secretion_conservation_err=q_cons_err,
        ),
        observations=obs_records,
    )
    if return_mech:
        return out, saved_mech
    return out


def evaluate_fresh_history(seed: int) -> dict:
    t0 = time.time()
    hname = f'h{seed}'
    ref_sched = build_reference_cleavage_schedule(seed)
    fine_runs = {}
    coarse_runs = {}
    bdf_runs = {}
    checks = []
    hyd_only_mech = None

    for arm in ARMS:
        live_feedback = arm in ('two_way_coupled', 'two_way_shuffled')
        if arm == 'luminal_fgf_pool' and hyd_only_mech is not None:
            rf = execute_arm_trajectory(ref_sched, arm, CLOCKS['fine'], pert_sign=1.0, precomputed_mech=hyd_only_mech)
            mech_for_clocks = hyd_only_mech
        else:
            rf, mech_for_clocks = execute_arm_trajectory(ref_sched, arm, CLOCKS['fine'], pert_sign=1.0, return_mech=True)
            if arm == 'hydraulics_only':
                hyd_only_mech = mech_for_clocks

        rc = execute_arm_trajectory(
            ref_sched, arm, CLOCKS['coarse'], pert_sign=1.0,
            precomputed_mech=(None if live_feedback else mech_for_clocks),
        )
        fine_runs[arm] = rf
        coarse_runs[arm] = rc

        num = rf['numerics']
        checks.append(dict(name=f'{hname}_{arm}_64_cells_complete', passed=(rf['n_final_cells'] == 64)))
        checks.append(dict(name=f'{hname}_{arm}_laguerre_vol_tol', passed=(num['max_laguerre_vol_err'] < 1e-9), value=num['max_laguerre_vol_err']))
        checks.append(dict(name=f'{hname}_{arm}_face_recip_tol', passed=(num['max_face_recip_err'] < 1e-11), value=num['max_face_recip_err']))
        checks.append(dict(name=f'{hname}_{arm}_div_water_cons', passed=(num['max_div_water_remap_err'] < 1e-12), value=num['max_div_water_remap_err']))
        checks.append(dict(name=f'{hname}_{arm}_grn_remap_cons', passed=(num['max_grn_div_remap_err'] < 1e-12), value=num['max_grn_div_remap_err']))
        checks.append(dict(name=f'{hname}_{arm}_f_budget_res', passed=(num['f_ode_budget_residual'] < 1e-7), value=num['f_ode_budget_residual']))

        c_diff = float(np.max(np.abs(np.array(rf['icm_end_N'] + rf['icm_end_G']) - np.array(rc['icm_end_N'] + rc['icm_end_G']))))
        lbl_match = (rf['icm_end_labels'] == rc['icm_end_labels']) and (rf['t_commit'] == rc['t_commit'])
        checks.append(dict(name=f'{hname}_{arm}_radau_coarse_fine_conc', passed=(c_diff < 1e-4), value=c_diff))
        checks.append(dict(name=f'{hname}_{arm}_radau_coarse_fine_labels', passed=lbl_match))

        if arm not in NON_CAVITY_ARMS:
            checks.append(dict(
                name=f'{hname}_{arm}_lumen_containment',
                passed=bool(rf['containment']['all_contained'] is True),
                value=rf['containment']['max_lumen_wall_fraction'],
            ))
            checks.append(dict(
                name=f'{hname}_{arm}_timing_order_seal_inflate_commit',
                passed=bool(rf['timing_ordered'] is True),
                value=[rf['t_seal'], rf['t_inflate'], rf['t_commit']],
            ))
            checks.append(dict(
                name=f'{hname}_{arm}_single_cavity_dominance',
                passed=(rf['t_dominant'] is not None),
                value=rf['t_dominant'],
            ))

        if seed == SEEDS[0]:
            rb = execute_arm_trajectory(
                ref_sched, arm, BDF_CLOCK, pert_sign=1.0,
                precomputed_mech=(None if live_feedback else mech_for_clocks),
            )
            bdf_runs[arm] = rb
            b_diff = float(np.max(np.abs(np.array(rf['icm_end_N'] + rf['icm_end_G']) - np.array(rb['icm_end_N'] + rb['icm_end_G']))))
            checks.append(dict(name=f'{hname}_{arm}_bdf_vs_radau_conc', passed=(b_diff < 1e-5), value=b_diff))
            checks.append(dict(name=f'{hname}_{arm}_bdf_vs_radau_labels', passed=(rf['icm_end_labels'] == rb['icm_end_labels'])))

    rev_hyd = execute_arm_trajectory(ref_sched, 'hydraulics_only', CLOCKS['fine'], pert_sign=-1.0)
    rev_2w = execute_arm_trajectory(ref_sched, 'two_way_coupled', CLOCKS['fine'], pert_sign=-1.0)
    checks.append(dict(name=f'{hname}_unsealed_tj_ko_blocks_blastocoel', passed=(fine_runs['unsealed_tj_ko']['final_f_cav'] < 0.005)))

    # Slit-conductance null (descriptive readout, NOT a gate): same pump and seal, Plateau
    # conductance at the resolved wide-slit value instead of the assumed one.
    slit = fine_runs['slit_conductance_null']
    slit_shares = [o['largest_pocket_share'] for o in slit['observations'] if o['largest_pocket_share'] is not None]
    slit_null = dict(
        conduit_scale=SLIT_CONDUCTANCE_SCALE,
        t_dominant=slit['t_dominant'],
        t_inflate=slit['t_inflate'],
        final_f_cav=slit['final_f_cav'],
        final_n_resolved_pockets=int(slit['observations'][-1]['n_resolved_pockets']),
        final_largest_share=slit['observations'][-1]['largest_pocket_share'],
        max_largest_share=(max(slit_shares) if slit_shares else None),
        intact_reference_t_dominant=fine_runs['hydraulics_only']['t_dominant'],
    )

    c_1w = np.array(fine_runs['hydraulics_only']['final_cav_ctr'])
    c_2w = np.array(fine_runs['two_way_coupled']['final_cav_ctr'])
    c_sh = np.array(fine_runs['two_way_shuffled']['final_cav_ctr'])
    r_ref = fine_runs['hydraulics_only']['final_r_env']
    steer_2w = float(np.linalg.norm(c_2w - c_1w) / r_ref)
    steer_sh = float(np.linalg.norm(c_sh - c_1w) / r_ref)

    gc.collect()
    return dict(
        history=hname,
        seed=seed,
        n_icm=fine_runs['no_cavity']['n_icm'],
        two_way_cavity_shift_r_env=steer_2w,
        shuffled_cavity_shift_r_env=steer_sh,
        slit_conductance_null=slit_null,
        arms_fine=fine_runs,
        reversed_perturbation=dict(
            hydraulics_only=dict(
                final_f_cav=rev_hyd['final_f_cav'],
                final_eccentricity=rev_hyd['final_eccentricity'],
                pre_roof_share=rev_hyd['pre_roof_share'],
                final_cav_ctr=rev_hyd['final_cav_ctr'],
            ),
            two_way_coupled=dict(
                final_f_cav=rev_2w['final_f_cav'],
                final_eccentricity=rev_2w['final_eccentricity'],
                pre_roof_share=rev_2w['pre_roof_share'],
                final_cav_ctr=rev_2w['final_cav_ctr'],
            ),
        ),
        checks=checks,
        elapsed_seconds=float(time.time() - t0),
    )


def paired_sample_size_80pct_power(diffs: list[float], alpha: float = 0.05, power: float = 0.80) -> dict:
    """Estimate required independent histories N for a two-sided paired t-test from feasibility SD."""
    arr = np.asarray(diffs, dtype=float)
    mean_d = float(arr.mean())
    sd_d = float(arr.std(ddof=1)) if len(arr) > 1 else 0.0
    if abs(mean_d) < 1e-12:
        return dict(mean_diff=mean_d, sd_diff=sd_d, effect_dz=0.0, required_n_80pct_power=None)
    if sd_d < 1e-12:
        return dict(mean_diff=mean_d, sd_diff=sd_d, effect_dz=float('inf'), required_n_80pct_power=3)
    dz = abs(mean_d) / sd_d
    # Exact noncentral-approximated t critical iteration for N >= 3
    req_n = None
    for n_cand in range(3, 500):
        df = n_cand - 1
        t_crit = float(student_t.ppf(1.0 - alpha / 2.0, df))
        ncp = dz * math.sqrt(n_cand)
        approx_pow = 1.0 - float(student_t.cdf(t_crit - ncp, df)) + float(student_t.cdf(-t_crit - ncp, df))
        if approx_pow >= power:
            req_n = n_cand
            break
    return dict(mean_diff=mean_d, sd_diff=sd_d, effect_dz=float(dz), required_n_80pct_power=req_n)


def verify_saved_summary(summary: dict) -> dict:
    """Independent post-run audit; records (does not hide) every failed assertion."""
    hists = summary['histories']
    failures = []

    def need(cond: bool, label: str):
        if not cond:
            failures.append(label)

    need(set(hists.keys()) == {f'h{s}' for s in SEEDS}, 'history_set')
    n_verified = 0
    for h_key, h_val in hists.items():
        for arm, run in h_val['arms_fine'].items():
            tag = f'{h_key}_{arm}'
            need(run['n_final_cells'] == 64, f'{tag}_n_cells')
            need(run['numerics']['max_laguerre_vol_err'] < 1e-9, f'{tag}_vol_err')
            need(run['numerics']['max_div_water_remap_err'] < 1e-12, f'{tag}_water_remap')
            need(run['numerics']['max_grn_div_remap_err'] < 1e-12, f'{tag}_grn_remap')
            need(run['numerics']['f_ode_budget_residual'] < 1e-7, f'{tag}_f_budget')
            tc = run['threshold_counts']['0.20_0.80']
            need(tc['N_high'] + tc['G_high'] + tc['intermediate'] == run['n_icm'], f'{tag}_label_sum')
            if arm not in NON_CAVITY_ARMS:
                need(run['containment']['all_contained'] is True, f'{tag}_contained')
                need(run['containment']['max_lumen_wall_fraction'] <= LUMEN_WALL_FRACTION_TOL, f'{tag}_wall_frac')
                ts, ti, tcm = run['t_seal'], run['t_inflate'], run['t_commit']
                need(ts is not None and ti is not None and tcm is not None and ts < ti < tcm, f'{tag}_timing')
            n_verified += 1
    all_c = [c for h_val in hists.values() for c in h_val['checks']]
    need(sum(1 for c in all_c if c['passed']) == summary['checks_passed'], 'checks_passed_tally')
    need(len(all_c) == summary['checks_total'], 'checks_total_tally')
    return dict(verified_arm_trajectories=n_verified, failures=failures, all_assertions_passed=(len(failures) == 0))


def render_summary_figure(summary: dict, fig_path: Path):
    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.0), dpi=160)
    hkeys = sorted(summary['histories'].keys())
    cmap = plt.cm.Set1

    # Panel A: Developmental milestone timeline (t_seal < t_inflate < t_dominant / t_commit)
    ax = axes[0]
    milestones = ['t_seal', 't_inflate', 't_dominant', 't_commit']
    m_labels = ['Outer seal\n(t_seal)', 'Cavity >=2%\n(t_inflate)', 'Dominance >=80%*\n(t_dominant)', 'ICM >=80% split\n(t_commit)']
    x = np.arange(len(milestones))
    ax.axhspan(8.0, 16.0, color='#fef3c7', alpha=0.55, label='32 -> 64 cleavage wave')
    for idx, hk in enumerate(hkeys):
        r = summary['histories'][hk]['arms_fine']['two_way_coupled']
        ys = [r[m] for m in milestones]
        ax.plot(x, ys, '-o', lw=2.0, ms=6.5, color=cmap(idx), label=hk)
    ax.set_xticks(x)
    ax.set_xticklabels(m_labels, fontsize=8.1)
    ax.set_ylabel('Developmental model time')
    ax.set_title('A. Milestones (*Dominance Conditional on Assumed G)')
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.2, loc='upper left')

    # Panel B: Cavity volume fraction f_cav(t) across arms (mean across h1308-h1310)
    ax = axes[1]
    arm_styles = [
        ('two_way_coupled', 'Two-way coupled (assumed G)', '#2563eb', '-'),
        ('hydraulics_only', 'Hydraulics only (assumed G)', '#0f766e', '--'),
        ('reduced_inflation', 'Reduced inflation (50%)', '#d97706', '-.'),
        ('unsealed_tj_ko', 'Unsealed TJ knockout', '#dc2626', ':'),
    ]
    ax.axvspan(8.0, 16.0, color='#fef3c7', alpha=0.45, label='32 -> 64 divisions')
    for arm_k, label_txt, col, ls in arm_styles:
        ts = [o['time'] for o in summary['histories'][hkeys[0]]['arms_fine'][arm_k]['observations']]
        mat = np.array([
            [o['f_cav'] * 100.0 for o in summary['histories'][hk]['arms_fine'][arm_k]['observations']]
            for hk in hkeys
        ])
        ax.plot(ts, mat.mean(axis=0), ls=ls, lw=2.1, color=col, label=label_txt)
    # Also show slit_conductance_null largest single pocket volume (% of embryo)
    ts_s = [o['time'] for o in summary['histories'][hkeys[0]]['arms_fine']['slit_conductance_null']['observations']]
    mat_slit_max = np.array([
        [o['f_cav'] * (o['largest_pocket_share'] or 0.0) * 100.0
         for o in summary['histories'][hk]['arms_fine']['slit_conductance_null']['observations']]
        for hk in hkeys
    ])
    ax.plot(ts_s, mat_slit_max.mean(axis=0), ls='--', lw=1.8, color='#7c3aed', label='Slit null (largest pocket only)')
    ax.set_xlabel('Developmental model time')
    ax.set_ylabel('Blastocoel / largest-pocket volume (% of embryo)')
    ax.set_title('B. Inflation, Seal Control & Slit-Null Fragmentation')
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.6, loc='upper left')

    # Panel C: Blastocoel-roof GATA6-high (PrE) enrichment across cavity arms
    ax = axes[2]
    cav_arms = ['reduced_inflation', 'hydraulics_only', 'two_way_coupled', 'two_way_shuffled', 'luminal_fgf_pool']
    cav_labels = ['Reduced\n(12.5%)', 'Hydraulics\n(1-way)', 'Two-way\ncoupled', 'Two-way\nshuffled', 'Luminal\nFGF pool']
    xc = np.arange(len(cav_arms))
    means = [
        float(np.mean([summary['histories'][hk]['arms_fine'][a]['pre_roof_share'] * 100.0 for hk in hkeys]))
        for a in cav_arms
    ]
    cols_c = ['#94a3b8', '#0d9488', '#2563eb', '#64748b', '#e11d48']
    ax.bar(xc, means, width=0.55, color=cols_c, alpha=0.86)
    for idx, hk in enumerate(hkeys):
        pts = [summary['histories'][hk]['arms_fine'][a]['pre_roof_share'] * 100.0 for a in cav_arms]
        ax.plot(xc + (idx - 1) * 0.07, pts, 'o', ms=5.5, color='#0f172a', alpha=0.75)
    ax.axhline(50.0, color='#334155', lw=1.0, ls=':')
    ax.set_xticks(xc)
    ax.set_xticklabels(cav_labels, fontsize=8.2)
    ax.set_ylim(0.0, 105.0)
    ax.set_ylabel('Blastocoel-roof GATA6-high (PrE) area share (%)')
    ax.set_title('C. Endpoint ICM Roof Sorting (h1308-h1310)')
    ax.grid(True, axis='y', alpha=0.25)

    fig.tight_layout()
    fig.savefig(fig_path)
    plt.close(fig)


def run_cohort(out_dir: Path, workers: int = 3) -> dict:
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    if (out_dir / 'summary.json').exists():
        raise FileExistsError(out_dir / 'summary.json')

    proto_copy = out_dir / 'protocol.md'
    shutil.copyfile(PROTOCOL, proto_copy)

    histories = {}
    if workers > 1:
        with ProcessPoolExecutor(max_workers=min(workers, len(SEEDS))) as ex:
            futs = {ex.submit(evaluate_fresh_history, s): s for s in SEEDS}
            for fut in as_completed(futs):
                res = fut.result()
                histories[res['history']] = res
                print(
                    f"  [Stage 6 {len(histories)}/{len(SEEDS)}] {res['history']} finished in "
                    f"{res['elapsed_seconds']:.1f}s (n_icm={res['n_icm']}, "
                    f"checks={sum(c['passed'] for c in res['checks'])}/{len(res['checks'])})",
                    flush=True,
                )
    else:
        for s in SEEDS:
            res = evaluate_fresh_history(s)
            histories[res['history']] = res

    h_sorted = sorted(histories.keys())
    all_checks = [c for hk in h_sorted for c in histories[hk]['checks']]

    cohort_by_arm = {}
    for arm in ARMS:
        runs = [histories[hk]['arms_fine'][arm] for hk in h_sorted]
        roof_vals = [r['pre_roof_share'] for r in runs if r['pre_roof_share'] is not None]
        ecc_on = [r['onset_eccentricity'] for r in runs if r['onset_eccentricity'] is not None]
        ecc_end = [r['final_eccentricity'] for r in runs if r['final_eccentricity'] is not None]
        exp_res = [r['expansion_residual'] for r in runs if r['expansion_residual'] is not None]
        cohort_by_arm[arm] = dict(
            mean_n_icm=float(np.mean([r['n_icm'] for r in runs])),
            mean_N_high=float(np.mean([r['threshold_counts']['0.20_0.80']['N_high'] for r in runs])),
            mean_G_high=float(np.mean([r['threshold_counts']['0.20_0.80']['G_high'] for r in runs])),
            mean_intermediate=float(np.mean([r['threshold_counts']['0.20_0.80']['intermediate'] for r in runs])),
            mean_t_seal=float(np.mean([r['t_seal'] for r in runs if r['t_seal'] is not None])) if any(r['t_seal'] is not None for r in runs) else None,
            mean_t_inflate=float(np.mean([r['t_inflate'] for r in runs if r['t_inflate'] is not None])) if any(r['t_inflate'] is not None for r in runs) else None,
            mean_t_dominant=float(np.mean([r['t_dominant'] for r in runs if r['t_dominant'] is not None])) if any(r['t_dominant'] is not None for r in runs) else None,
            mean_t_commit=float(np.mean([r['t_commit'] for r in runs if r['t_commit'] is not None])) if any(r['t_commit'] is not None for r in runs) else None,
            mean_final_f_cav=float(np.mean([r['final_f_cav'] for r in runs])),
            mean_onset_eccentricity=float(np.mean(ecc_on)) if ecc_on else None,
            mean_final_eccentricity=float(np.mean(ecc_end)) if ecc_end else None,
            mean_expansion_residual=float(np.mean(exp_res)) if exp_res else None,
            mean_pre_roof_share=float(np.mean(roof_vals)) if roof_vals else None,
            sd_pre_roof_share=float(np.std(roof_vals, ddof=1)) if len(roof_vals) > 1 else None,
            total_rank_swaps=sum(r['n_rank_swaps'] for r in runs),
            all_contained=(
                all(r['containment']['all_contained'] is True for r in runs)
                if arm not in NON_CAVITY_ARMS else None
            ),
        )

    # Cohort sizing (80% power at two-sided alpha=0.05) from between-history variance across h1308-h1310
    diffs_2w_vs_1w_roof = [
        histories[hk]['arms_fine']['two_way_coupled']['pre_roof_share']
        - histories[hk]['arms_fine']['hydraulics_only']['pre_roof_share']
        for hk in h_sorted
    ]
    diffs_2w_vs_shuf_roof = [
        histories[hk]['arms_fine']['two_way_coupled']['pre_roof_share']
        - histories[hk]['arms_fine']['two_way_shuffled']['pre_roof_share']
        for hk in h_sorted
    ]
    diffs_g_share_intact_vs_nocav = [
        (histories[hk]['arms_fine']['hydraulics_only']['threshold_counts']['0.20_0.80']['G_high'] / histories[hk]['n_icm'])
        - (histories[hk]['arms_fine']['no_cavity']['threshold_counts']['0.20_0.80']['G_high'] / histories[hk]['n_icm'])
        for hk in h_sorted
    ]
    cohort_sizing = dict(
        two_way_vs_hydraulics_roof_sorting=paired_sample_size_80pct_power(diffs_2w_vs_1w_roof),
        two_way_vs_shuffled_roof_sorting=paired_sample_size_80pct_power(diffs_2w_vs_shuf_roof),
        hydraulics_vs_no_cavity_icm_g_share=paired_sample_size_80pct_power(diffs_g_share_intact_vs_nocav),
    )

    summary = dict(
        study='blastocyst-dividing-zygote-cavitation-v1',
        protocol_sha256=sha256_file(proto_copy),
        runner_sha256=sha256_file(Path(__file__)),
        seeds=list(SEEDS),
        arms=list(ARMS),
        checks_total=len(all_checks),
        checks_passed=sum(1 for c in all_checks if c['passed']),
        all_passed=(sum(1 for c in all_checks if c['passed']) == len(all_checks)),
        cohort_by_arm=cohort_by_arm,
        cohort_sizing=cohort_sizing,
        dominance_labelling=(
            'CONDITIONAL: single-cavity dominance (t_dominant), cavity position, steering and roof sorting '
            f'depend on the ASSUMED Plateau-border conductance G_CONDUIT_HYD={G_CONDUIT_HYD}. The resolved '
            'wide-slit conductance is ~2.15e-6 of an assumed network conductance '
            '(blastocyst-resolved-conductance-noise-v1); see the slit_conductance_null arm.'
        ),
        slit_conductance_null={hk: histories[hk]['slit_conductance_null'] for hk in h_sorted},
        histories={hk: histories[hk] for hk in h_sorted},
        elapsed_seconds=float(time.time() - t0),
    )
    audit = verify_saved_summary(summary)
    summary['independent_audit'] = audit
    write_json(out_dir / 'summary.json', summary)
    render_summary_figure(summary, out_dir / 'dividing_zygote_cavitation_summary.png')
    return summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        '--out-dir',
        type=Path,
        default=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-dividing-zygote-cavitation-v1'),
    )
    ap.add_argument('--workers', type=int, default=3)
    args = ap.parse_args()
    res = run_cohort(args.out_dir, workers=args.workers)
    print(
        f"Completed {res['study']} in {res['elapsed_seconds']:.1f}s: "
        f"{res['checks_passed']}/{res['checks_total']} checks passed, "
        f"audit={res['independent_audit']}"
    )


if __name__ == '__main__':
    main()
