"""Watertight 64-cell power-diagram contact networks and whole-embryo hydraulics."""
import argparse
from collections import deque
import hashlib
from itertools import combinations
import json
from pathlib import Path
import zipfile

import numpy as np
from numpy.lib import format as npfmt
from scipy import ndimage
from scipy.integrate import solve_ivp
from scipy.optimize import linprog
from scipy.spatial import ConvexHull, HalfspaceIntersection, cKDTree

from benchmarks.blastocyst_contact_network import Network, reference_check, run_network
from benchmarks.blastocyst_hydraulics import VSTAR
from embryo.power_partition import _diagonal_matrix, polygon_area
from embryo.reporting import write_json

PROTOCOL = Path(__file__).resolve().parents[1] / 'docs/blastocyst_power_network_protocol.md'
HORIZON = 36.0
SAMPLE_TIMES = np.round(np.arange(0.0, HORIZON + 1e-12, 0.2), 10)
CLOCKS = {
    'coarse': ('BDF', 1e-6, 1e-8),
    'fine': ('BDF', 1e-8, 1e-10),
    'lsoda': ('LSODA', 1e-8, 1e-10),
}
M_ENV = 42
U_MIN = 0.01
U_CORE = 0.10
J_PUMP = 0.015
G_PORT = 320.0 * np.pi
G_PJ = 450.0 * np.pi


def golden_normals(m: int = M_ENV) -> np.ndarray:
    idx = np.arange(m, dtype=float)
    phi = np.pi * (3.0 - np.sqrt(5.0))
    y = 1.0 - 2.0 * (idx + 0.5) / m
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    return np.column_stack((r * np.cos(phi * idx), y, r * np.sin(phi * idx)))


ENV_NORMALS = golden_normals()


def occupancy_axis_ratio(occ_tot: np.ndarray, X: np.ndarray, Y: np.ndarray, Z: np.ndarray) -> float:
    w = occ_tot.ravel()
    w_sum = float(w.sum())
    pts = np.vstack((X.ravel(), Y.ravel(), Z.ravel()))
    ctr = (pts * w) @ np.ones(len(w)) / w_sum
    off = pts - ctr[:, None]
    cov = (off * w) @ off.T / w_sum
    evals = np.linalg.eigvalsh(cov)
    return float(np.sqrt(max(evals[-1], 1e-15) / max(evals[0], 1e-15)))


def occupancy_axis_ratio_grid(occ_tot: np.ndarray, coords1d: np.ndarray) -> float:
    w_sum = float(occ_tot.sum())
    mx = occ_tot.sum(axis=(1, 2))
    my = occ_tot.sum(axis=(0, 2))
    mz = occ_tot.sum(axis=(0, 1))
    cx = float(mx @ coords1d) / w_sum
    cy = float(my @ coords1d) / w_sum
    cz = float(mz @ coords1d) / w_sum
    ox, oy, oz = coords1d - cx, coords1d - cy, coords1d - cz
    mxy = occ_tot.sum(axis=2)
    mxz = occ_tot.sum(axis=1)
    myz = occ_tot.sum(axis=0)
    cov = np.array([
        [float(mx @ (ox * ox)), float(ox @ mxy @ oy), float(ox @ mxz @ oz)],
        [float(ox @ mxy @ oy), float(my @ (oy * oy)), float(oy @ myz @ oz)],
        [float(ox @ mxz @ oz), float(oy @ myz @ oz), float(mz @ (oz * oz))],
    ]) / w_sum
    evals = np.linalg.eigvalsh(cov)
    return float(np.sqrt(max(evals[-1], 1e-15) / max(evals[0], 1e-15)))


def _read_npy_header(fp):
    ver = npfmt.read_magic(fp)
    if ver == (1, 0):
        return npfmt.read_array_header_1_0(fp)
    return npfmt.read_array_header_2_0(fp)


def _read_exact_bytes(fp, nbytes: int) -> bytes:
    chunks = []
    rem = nbytes
    while rem > 0:
        chunk = fp.read(rem)
        if not chunk:
            raise EOFError('Unexpected EOF while streaming .npy array')
        chunks.append(chunk)
        rem -= len(chunk)
    return b''.join(chunks)


def stream_phase_moments(ckpt_path: Path):
    """Stream 64-cell phase fields one cell at a time (<180 MB peak RSS vs ~16 GB)."""
    with zipfile.ZipFile(ckpt_path, 'r') as zf:
        names = set(zf.namelist())

        def load_small(key: str):
            with zf.open(key + '.npy') as fp:
                return npfmt.read_array(fp, allow_pickle=False)

        ids = load_small('ids').astype(int)
        meta = json.loads(str(load_small('metadata')))
        reg_v = load_small('reg_v').astype(float)
        reg_g = load_small('reg_g').astype(float)
        fb = json.loads(str(load_small('feedback_spec'))) if 'feedback_spec.npy' in names else None
        n_conc = (load_small('reg_amounts_1')[0, 0] / reg_v) if 'reg_amounts_1.npy' in names else None
        g_conc = (load_small('reg_amounts_1')[0, 1] / reg_v) if 'reg_amounts_1.npy' in names else None
        reg_meta = json.loads(str(load_small('reg_metadata'))) if 'reg_metadata.npy' in names else None
        reg_q = load_small('reg_q').astype(float) if 'reg_q.npy' in names else None
        reg_u = load_small('reg_u').astype(float) if 'reg_u.npy' in names else None
        f_init = float(load_small('reg_initial_ligand')[0]) if 'reg_initial_ligand.npy' in names else None

        n_cells = len(ids)
        ngrid = int(meta['config']['grid'])
        ext = float(meta['config']['extent'])
        dx = 2.0 * ext / ngrid
        dx3 = dx ** 3
        coords1d = -ext + (np.arange(ngrid) + 0.5) * dx

        sum_ph = np.zeros((ngrid, ngrid, ngrid), dtype=np.float64)
        occ_tot = np.zeros((ngrid, ngrid, ngrid), dtype=np.float64)
        vols = np.zeros(n_cells, dtype=np.float64)
        sites = np.zeros((n_cells, 3), dtype=np.float64)
        sha = hashlib.sha256()

        with zf.open('phi.npy') as fp_phi, zf.open('phase_carry.npy') as fp_car:
            _, fortran_p, dt_p = _read_npy_header(fp_phi)
            _, fortran_c, dt_c = _read_npy_header(fp_car)
            if fortran_p or fortran_c:
                raise ValueError('Fortran-ordered phase arrays unsupported in streaming reader')
            vox = ngrid * ngrid * ngrid
            b_phi = vox * dt_p.itemsize
            b_car = vox * dt_c.itemsize
            for i in range(n_cells):
                raw_p = _read_exact_bytes(fp_phi, b_phi)
                sha.update(raw_p)
                ph_i = np.frombuffer(raw_p, dtype=dt_p).reshape((ngrid, ngrid, ngrid)).astype(np.float64)
                raw_c = _read_exact_bytes(fp_car, b_car)
                ph_i += np.frombuffer(raw_c, dtype=dt_c).reshape((ngrid, ngrid, ngrid))
                sum_ph += ph_i
                occ_i = ph_i * ph_i
                ph_i *= -2.0
                ph_i += 3.0
                occ_i *= ph_i
                occ_tot += occ_i
                v_i = float(occ_i.sum()) * dx3
                vols[i] = v_i
                sites[i, 0] = float(occ_i.sum(axis=(1, 2)) @ coords1d) * dx3 / v_i
                sites[i, 1] = float(occ_i.sum(axis=(0, 2)) @ coords1d) * dx3 / v_i
                sites[i, 2] = float(occ_i.sum(axis=(0, 1)) @ coords1d) * dx3 / v_i

    solid_mask = sum_ph > 0.20
    _, n_shell_components = ndimage.label(solid_mask)
    interior_holes = int(np.count_nonzero(ndimage.binary_fill_holes(solid_mask) & ~solid_mask))
    del sum_ph, solid_mask
    ext_axis_ratio = occupancy_axis_ratio_grid(occ_tot, coords1d)
    del occ_tot
    return dict(
        ids=ids,
        meta=meta,
        reg_v=reg_v,
        reg_g=reg_g,
        fb=fb,
        n_conc=n_conc,
        g_conc=g_conc,
        reg_meta=reg_meta,
        reg_q=reg_q,
        reg_u=reg_u,
        f_init=f_init,
        phi_sha=sha.hexdigest(),
        dx=dx,
        vols=vols,
        sites=sites,
        n_shell_components=int(n_shell_components),
        interior_holes=interior_holes,
        ext_axis_ratio=ext_axis_ratio,
    )


def reconstruct_power_embryo(ckpt_path: Path):
    st = stream_phase_moments(ckpt_path)
    ids = st['ids']
    meta = st['meta']
    reg_v = st['reg_v']
    reg_g = st['reg_g']
    fb = st['fb']
    n_conc = st['n_conc']
    g_conc = st['g_conc']
    phi_sha = st['phi_sha']
    dx = st['dx']
    vols = st['vols']
    sites = st['sites']
    n_shell_components = st['n_shell_components']
    interior_holes = st['interior_holes']
    ext_axis_ratio = st['ext_axis_ratio']

    n_cells = len(ids)
    vol_match_err = float(np.max(np.abs(vols - reg_v) / reg_v))
    center0 = np.average(sites, axis=0, weights=vols)

    dmat = np.linalg.norm(sites[:, None] - sites[None, :], axis=2)
    dmat[np.diag_indices(n_cells)] = np.inf
    r_nn = 0.5 * float(np.median(dmat.min(axis=1))) * np.cbrt(vols / vols.mean())
    env_offsets = center0 @ ENV_NORMALS.T + np.max((sites - center0) @ ENV_NORMALS.T + r_nn[:, None], axis=0)
    env_hs = HalfspaceIntersection(np.column_stack((ENV_NORMALS, -env_offsets)), center0)
    env_verts = env_hs.intersections
    v_env = float(ConvexHull(env_verts).volume)
    interior_void_fraction = float(interior_holes * (dx ** 3) / v_env)
    targets = v_env * (vols / vols.sum())

    def evaluate_weights(weights: np.ndarray):
        vols_out = np.zeros(n_cells)
        wall_areas = np.zeros(n_cells)
        side_areas = np.zeros((n_cells, n_cells))
        polys = {}
        c_lp = np.array([0.0, 0.0, 0.0, -1.0])
        for i in range(n_cells):
            others = np.array([j for j in range(n_cells) if j != i])
            raw_n = 2.0 * (sites[others] - sites[i])
            lens = np.linalg.norm(raw_n, axis=1)
            u_n = raw_n / lens[:, None]
            offs = (np.sum(sites[others] ** 2, axis=1) - sites[i] @ sites[i] - weights[others] + weights[i]) / lens
            A_n = np.vstack((u_n, ENV_NORMALS))
            b_o = np.r_[offs, env_offsets]
            labels = np.r_[others, np.full(M_ENV, -1, dtype=int)]
            if np.min(b_o - A_n @ sites[i]) > 1e-7:
                pt = sites[i]
            else:
                res = linprog(
                    c_lp,
                    A_ub=np.column_stack((A_n, np.ones(len(b_o)))),
                    b_ub=b_o,
                    bounds=[(None, None)] * 3 + [(0.0, 10.0)],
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
            vols_out[i] = hull.volume
            resids = np.abs(verts @ A_n.T - b_o)
            for k_f, (nm, lb) in enumerate(zip(A_n, labels)):
                idx_v = np.flatnonzero(resids[:, k_f] <= 1e-7)
                if len(idx_v) >= 3:
                    ar, poly = polygon_area(verts[idx_v], nm)
                    if ar > 1e-10:
                        if lb >= 0:
                            side_areas[i, lb] = ar
                            polys[i, lb] = poly
                        else:
                            wall_areas[i] += ar
        return dict(
            volumes=vols_out,
            side_areas=side_areas,
            areas=0.5 * (side_areas + side_areas.T),
            wall_areas=wall_areas,
            polys=polys,
        )

    w = np.zeros(n_cells)
    geom = evaluate_weights(w)
    if geom is None:
        raise RuntimeError(f'Initial unweighted partition infeasible on {ckpt_path}')
    dists = dmat.copy()
    dists[np.diag_indices(n_cells)] = 1.0
    for n_iter in range(25):
        res_v = geom['volumes'] - targets
        rel_err = float(np.max(np.abs(res_v) / targets))
        if rel_err < 1e-10:
            break
        cond = geom['areas'] / (2.0 * dists)
        cond[np.diag_indices(n_cells)] = 0.0
        jac = _diagonal_matrix(cond.sum(axis=1)) - cond
        delta = np.r_[np.linalg.solve(jac[:-1, :-1], -res_v[:-1]), 0.0]
        for bt in range(20):
            cand = w + delta * (0.5 ** bt)
            g_new = evaluate_weights(cand)
            if g_new is not None and np.linalg.norm(g_new['volumes'] - targets) < np.linalg.norm(res_v):
                w, geom = cand, g_new
                break
        else:
            raise RuntimeError(f'Newton line search failed on {ckpt_path}')
    else:
        raise RuntimeError(f'Newton limit exceeded on {ckpt_path}')

    recip_err = float(np.max(np.abs(geom['side_areas'] - geom['side_areas'].T)))
    inner_mask = geom['wall_areas'] == 0.0
    pairs = [(i, j) for i in range(n_cells) for j in range(i + 1, n_cells) if geom['areas'][i, j] > 1e-6]
    pair_idx = {p: k for k, p in enumerate(pairs)}
    n_p = len(pairs)
    pos = np.array([geom['polys'][p].mean(axis=0) for p in pairs])
    areas_p = np.array([geom['areas'][p] for p in pairs])
    exposed = np.array([np.min(env_offsets[None, :] - geom['polys'][p] @ ENV_NORMALS.T) <= 1e-6 for p in pairs])

    # Interior 3-cell triple junctions (line-graph edges)
    triples = []
    line_edge_len = {}
    for i in range(n_cells):
        nbrs = [j for j in range(i + 1, n_cells) if (i, j) in pair_idx]
        for j, k in combinations(nbrs, 2):
            if (j, k) not in pair_idx:
                continue
            vj, vk = geom['polys'][i, j], geom['polys'][i, k]
            shared = vj[np.linalg.norm(vj[:, None, :] - vk[None, :, :], axis=2).min(axis=1) <= 1e-5]
            if len(shared) >= 2:
                seg_l = float(np.max(np.linalg.norm(shared[:, None, :] - shared[None, :, :], axis=2)))
                if seg_l > 1e-5:
                    triples.append((i, j, k, seg_l))
                    for a, b in combinations([pair_idx[i, j], pair_idx[i, k], pair_idx[j, k]], 2):
                        e = (min(a, b), max(a, b))
                        line_edge_len[e] = line_edge_len.get(e, 0.0) + seg_l

    line_edges = np.array(sorted(line_edge_len.keys()), dtype=int)
    line_lengths = np.array([line_edge_len[tuple(e)] for e in line_edges])

    # Global deduplicated foam vertices & 1-skeleton Plateau-border segments
    all_pts = np.vstack([geom['polys'][p] for p in pairs])
    uniq_verts = []
    for pt in all_pts:
        if not uniq_verts or np.min(np.linalg.norm(np.asarray(uniq_verts) - pt, axis=1)) > 1e-5:
            uniq_verts.append(pt)
    uniq_verts = np.asarray(uniq_verts)
    tree = cKDTree(uniq_verts)
    vert_exposed = np.min(env_offsets[None, :] - uniq_verts @ ENV_NORMALS.T, axis=1) <= 1e-5

    pj_edges = {}
    pocket_verts = []
    for p in pairs:
        v_ids = tree.query(geom['polys'][p])[1]
        u_vids = np.unique(v_ids)
        pocket_verts.append(u_vids)
        for a, b in zip(v_ids, np.roll(v_ids, -1)):
            if a != b:
                e = (min(int(a), int(b)), max(int(a), int(b)))
                pj_edges[e] = float(np.linalg.norm(uniq_verts[e[0]] - uniq_verts[e[1]]))

    n_v = len(uniq_verts)
    L_pj = np.zeros((n_v, n_v))
    mean_pj_len = float(np.mean(list(pj_edges.values())))
    for (u, v_n), seg_l in pj_edges.items():
        g_seg = G_PJ * (mean_pj_len / max(seg_l, 1e-3))
        L_pj[u, u] += g_seg
        L_pj[v_n, v_n] += g_seg
        L_pj[u, v_n] -= g_seg
        L_pj[v_n, u] -= g_seg

    B_pv = np.zeros((n_p, n_v))
    for k_p, vids in enumerate(pocket_verts):
        B_pv[k_p, vids] = 1.0 / len(vids)

    # Canonical 6-pocket BFS mixed buried-to-exposed patch (cell IDs)
    adj_p = {k: set() for k in range(n_p)}
    for u, v_n in line_edges:
        adj_p[int(u)].add(int(v_n))
        adj_p[int(v_n)].add(int(u))
    mixed_candidates = sorted(
        ((int(ids[pairs[u][0]]), int(ids[pairs[u][1]])), (int(ids[pairs[v_n][0]]), int(ids[pairs[v_n][1]])), u, v_n)
        for u in range(n_p) if not exposed[u]
        for v_n in adj_p[u] if exposed[v_n]
    )
    patch_net = None
    if mixed_candidates:
        _, _, seed_u, vent_v = mixed_candidates[0]
        ordered = [seed_u, vent_v]
        queue = deque(ordered)
        while queue and len(ordered) < 6:
            cur = queue.popleft()
            for nb in sorted(adj_p[cur], key=lambda idx: (int(ids[pairs[idx][0]]), int(ids[pairs[idx][1]]))):
                if nb not in ordered and len(ordered) < 6:
                    ordered.append(nb)
                    queue.append(nb)
        p_edges = [(a, b) for a, b in combinations(range(len(ordered)), 2) if ordered[b] in adj_p[ordered[a]]]
        p_names = [[int(ids[pairs[idx][0]]), int(ids[pairs[idx][1]])] for idx in ordered]
        patch_net = Network(
            p_names,
            pos[ordered],
            p_edges,
            np.linspace(1.0, -1.0, len(ordered)),
            1,
        )

    upper = np.triu_indices(n_cells, 1)
    r_chem = float(np.corrcoef(geom['areas'][upper], reg_g[upper])[0, 1])

    return dict(
        seed=int(meta['config']['seed']),
        time=float(meta['time']),
        phi_sha256=phi_sha,
        ids=ids,
        sites=sites,
        center0=center0,
        v_env=v_env,
        r_env=float(np.cbrt(3.0 * v_env / (4.0 * np.pi))),
        exterior_axis_ratio=ext_axis_ratio,
        n_shell_components=int(n_shell_components),
        interior_holes=interior_holes,
        interior_void_fraction=interior_void_fraction,
        vol_match_err=vol_match_err,
        newton_iters=n_iter,
        newton_vol_err=rel_err,
        reciprocal_area_err=recip_err,
        inner_mask=inner_mask,
        n_inner=int(inner_mask.sum()),
        pairs=pairs,
        positions=pos,
        areas_p=areas_p,
        exposed=exposed,
        n_contacts=n_p,
        n_buried=int((~exposed).sum()),
        n_exposed=int(exposed.sum()),
        n_triples=len(triples),
        line_edges=line_edges,
        line_lengths=line_lengths,
        n_foam_vertices=n_v,
        vert_exposed=vert_exposed,
        n_pj_segments=len(pj_edges),
        L_pj=L_pj,
        B_pv=B_pv,
        r_chem=r_chem,
        n_mixed_candidates=len(mixed_candidates),
        patch_net=patch_net,
        feedback_spec=fb,
        n_conc=n_conc,
        g_conc=g_conc,
    )


def pv_laws(v: np.ndarray, gamma_p: np.ndarray):
    u = np.maximum(v / VSTAR, 1e-4)
    rc = np.cbrt(u)
    den = rc * (u + U_CORE)
    press = gamma_p * (u - U_MIN) / den
    dden_du = (u + U_CORE) / (3.0 * rc * rc) + rc
    dpress = np.where(
        v / VSTAR > 1e-4,
        (gamma_p / VSTAR) * (den - (u - U_MIN) * dden_du) / (den * den),
        0.0,
    )
    du = u - U_MIN
    gf = (du * du) / (du * du + U_MIN * U_MIN)
    dgf = 2.0 * du * (U_MIN * U_MIN) / ((du * du + U_MIN * U_MIN) ** 2)
    area_s = 4.0 * np.pi * rc * rc
    darea_s = 4.0 * np.pi * (2.0 / 3.0) / rc
    pump_f = area_s * gf
    dpump_dv = np.where(v / VSTAR > 1e-4, (darea_s * gf + area_s * dgf) / VSTAR, 0.0)
    return press, dpress, pump_f, dpump_dv


def solve_whole_embryo(emb: dict, topology_mode: str, vented: bool, sign: int, ng_tension: bool, blocked: bool, clock: str):
    method, rtol, atol = CLOCKS[clock]
    n_p = emb['n_contacts']
    areas_p = emb['areas_p']
    z_a = (areas_p - areas_p.mean()) / areas_p.std()
    z_a /= np.max(np.abs(z_a))
    r0 = 1.0 + 0.01 * sign * z_a
    v_init = n_p * VSTAR * (r0 ** 3) / np.sum(r0 ** 3)

    if ng_tension:
        fb = emb['feedback_spec']
        rho = np.tanh(np.log(emb['n_conc'] / fb['n_star']))
        gamma_p = np.array([2.0 + fb['cg'] * (rho[i] + rho[j]) for i, j in emb['pairs']])
    else:
        gamma_p = np.full(n_p, 2.0)

    if topology_mode == 'backbone':
        if blocked:
            K_eff = np.zeros((n_p, n_p))
            leak_w = np.zeros(n_p)
        else:
            n_v = emb['n_foam_vertices']
            lv = (2.0 * emb['vert_exposed'].astype(float)) if vented else np.zeros(n_v)
            A_v = emb['L_pj'].copy()
            A_v[np.diag_indices(n_v)] += G_PORT * (emb['B_pv'].T @ np.ones(n_p)) + lv
            M = np.linalg.solve(A_v, emb['B_pv'].T * G_PORT)
            K_raw = G_PORT * (np.eye(n_p) - emb['B_pv'] @ M)
            K_eff = 0.5 * (K_raw + K_raw.T)
            leak_w = lv @ M
            np.fill_diagonal(K_eff, 0.0)
            K_eff[np.diag_indices(n_p)] = leak_w - K_eff.sum(axis=1)

        def rhs(t, y):
            v = y[:n_p]
            press, _, pump_f, _ = pv_laws(v, gamma_p)
            q_pump = pump_f * J_PUMP
            p_ref = float(press[0])
            q_out = K_eff @ (press - p_ref) + p_ref * leak_w
            q_leak = float(leak_w @ press)
            return np.r_[q_pump - q_out, float(q_pump.sum()), q_leak]

        def jac(t, y):
            v = y[:n_p]
            _, dpress, _, dpump_dv = pv_laws(v, gamma_p)
            J = np.zeros((n_p + 2, n_p + 2))
            J[:n_p, :n_p] = -K_eff * dpress[None, :]
            J[np.diag_indices(n_p)] += dpump_dv * J_PUMP
            J[n_p, :n_p] = dpump_dv * J_PUMP
            J[n_p + 1, :n_p] = leak_w * dpress
            return J

    elif topology_mode == 'pinched':
        u_idx, v_idx = emb['line_edges'].T
        lengths = emb['line_lengths']
        g_line = 12.0 * np.pi * (lengths / lengths.mean())
        w_pinch2 = 0.05 ** 2

        def pinch_gate(v):
            du = np.maximum(v / VSTAR, 1e-4) - U_MIN
            den = du * du + w_pinch2
            return (du * du) / den, (2.0 * du * w_pinch2 / (den * den)) / VSTAR

        def rhs(t, y):
            v = y[:n_p]
            press, _, pump_f, _ = pv_laws(v, gamma_p)
            gt, _ = pinch_gate(v)
            q_e = g_line * gt[u_idx] * gt[v_idx] * (press[u_idx] - press[v_idx])
            dv_net = np.bincount(v_idx, weights=q_e, minlength=n_p) - np.bincount(u_idx, weights=q_e, minlength=n_p)
            q_pump = pump_f * J_PUMP
            return np.r_[dv_net + q_pump, float(q_pump.sum()), 0.0]

        def jac(t, y):
            v = y[:n_p]
            press, dpress, _, dpump_dv = pv_laws(v, gamma_p)
            gt, dgt = pinch_gate(v)
            gu, gv = gt[u_idx], gt[v_idx]
            dp = press[u_idx] - press[v_idx]
            dq_du = g_line * gv * (dgt[u_idx] * dp + gu * dpress[u_idx])
            dq_dv = g_line * gu * (dgt[v_idx] * dp - gv * dpress[v_idx])
            J = np.zeros((n_p + 2, n_p + 2))
            np.add.at(J, (u_idx, u_idx), -dq_du)
            np.add.at(J, (u_idx, v_idx), -dq_dv)
            np.add.at(J, (v_idx, u_idx), dq_du)
            np.add.at(J, (v_idx, v_idx), dq_dv)
            J[np.diag_indices(n_p)] += dpump_dv * J_PUMP
            J[n_p, :n_p] = dpump_dv * J_PUMP
            return J
    else:
        raise ValueError(f'Unknown topology_mode: {topology_mode}')

    y0 = np.r_[v_init, 0.0, 0.0]
    sol = solve_ivp(rhs, (0.0, HORIZON), y0, method=method, jac=jac, rtol=rtol, atol=atol, dense_output=True)
    if not sol.success:
        raise RuntimeError(f'Solver {clock} failed: {sol.message}')

    samples = sol.sol(SAMPLE_TIMES).T
    vols = samples[:, :n_p]
    cum_pump = samples[:, n_p]
    cum_leak = samples[:, n_p + 1]
    totals = vols.sum(axis=1)
    shares = vols / totals[:, None]

    budget_err = float(np.max(np.abs(totals - totals[0] - (cum_pump - cum_leak))) / totals[0])
    min_vol = float(vols.min() / VSTAR)
    v_end = vols[-1]
    win = int(np.argmax(v_end))
    win_pair = [int(emb['ids'][emb['pairs'][win][0]]), int(emb['ids'][emb['pairs'][win][1]])]
    i_loc, j_loc = emb['pairs'][win]

    # Score dominance: >=80% share for 3 consecutive 0.2-unit observations and total >= 0.5 * V_tot(0)
    qual = (shares >= 0.80) & ((totals >= 0.5 * totals[0])[:, None])
    runs = qual[:-2] & qual[1:-1] & qual[2:]
    hits = np.argwhere(runs)
    dom_time = float(SAMPLE_TIMES[hits[0, 0]]) if len(hits) else None

    w_ex = np.maximum(v_end - 0.03 * VSTAR, 0.0)
    cav_ctr = np.average(emb['positions'], axis=0, weights=w_ex if w_ex.sum() > 0.0 else np.ones(n_p))
    ecc = float(np.linalg.norm(cav_ctr - emb['center0']) / emb['r_env'])

    icm_ctr = emb['sites'][emb['inner_mask']].mean(axis=0) if emb['n_inner'] > 0 else emb['center0']
    dist_icm = float(np.linalg.norm(cav_ctr - icm_ctr) / emb['r_env'])

    ng_metrics = None
    if emb['n_conc'] is not None:
        fb = emb['feedback_spec']
        rho = np.tanh(np.log(emb['n_conc'] / fb['n_star']))
        n_pole = np.average(emb['sites'], axis=0, weights=np.maximum(rho, 0.0) + 1e-12)
        g_pole = np.average(emb['sites'], axis=0, weights=np.maximum(-rho, 0.0) + 1e-12)
        ng_metrics = dict(
            winner_mean_N=float(0.5 * (emb['n_conc'][i_loc] + emb['n_conc'][j_loc])),
            winner_mean_G=float(0.5 * (emb['g_conc'][i_loc] + emb['g_conc'][j_loc])),
            winner_tension_sum=float(2.0 + fb['cg'] * (rho[i_loc] + rho[j_loc])),
            dist_to_N_pole_over_R=float(np.linalg.norm(cav_ctr - n_pole) / emb['r_env']),
            dist_to_G_pole_over_R=float(np.linalg.norm(cav_ctr - g_pole) / emb['r_env']),
        )

    stats = dict(
        winner_index=win,
        winner_cell_ids=win_pair,
        winner_local_pair=[int(i_loc), int(j_loc)],
        winner_buried=bool(not emb['exposed'][win]),
        largest_share=float(shares[-1].max()),
        open_pockets=int(np.sum(v_end > 0.05 * VSTAR)),
        total_water_ratio=float(totals[-1] / totals[0]),
        bath_loss_ratio=float(cum_leak[-1] / totals[0]),
        dominance_from=dom_time,
        cavity_center=cav_ctr.tolist(),
        cavity_eccentricity=ecc,
        dist_to_icm_center_over_R=dist_icm,
        water_budget_error=budget_err,
        min_volume_over_Vstar=min_vol,
        ng_metrics=ng_metrics,
    )
    track = dict(
        time=SAMPLE_TIMES,
        largest_share=shares.max(axis=1),
        total_water=totals,
        end_volume=v_end,
    )
    return track, stats


def plot_summary(out_root: Path, whole_results: dict, topo_summary: dict):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(13.2, 4.4), layout='constrained')
    FigureCanvasAgg(fig)
    ax1, ax2, ax3 = fig.subplots(1, 3)

    curves = [
        ('h1307_zero_backbone_sealed_unif_+1', '#0072B2', '-', 'Sealed + backbone (unif, +1%)'),
        ('h1307_zero_backbone_sealed_NG_+1', '#D55E00', '--', 'Sealed + backbone (N/G, +1%)'),
        ('h1307_zero_backbone_sealed_NG_0', '#009E73', '-.', 'Equal start + N/G (0% bias)'),
        ('h1307_zero_pinched_sealed_unif_+1', '#CC79A7', ':', 'Pinched contacts (no backbone)'),
        ('h1307_zero_backbone_leaky_unif_+1', '#333333', '--', 'Unsealed outer rims (leaky)'),
        ('h1307_zero_backbone_sealed_unif_0', '0.55', ':', 'Equal start + unif (0% bias)'),
    ]
    for key, col, ls, lbl in curves:
        with np.load(out_root / 'whole_embryo' / f'{key}_fine.npz') as tr:
            ax1.plot(tr['time'], 100.0 * tr['largest_share'], color=col, ls=ls, lw=1.8, label=lbl)
            ax2.plot(tr['time'], tr['total_water'] / tr['total_water'][0], color=col, ls=ls, lw=1.8)
    ax1.axhline(80.0, color='0.35', ls='--', lw=1.0)
    ax1.set(
        title='h1307 (328 contacts): Dominant Share',
        xlabel='Model time',
        ylabel='Largest pocket (% of retained water)',
        ylim=(-2, 102),
    )
    ax1.legend(frameon=False, fontsize=7.0, loc='center right')

    ax2.set(
        title='h1307: Retained Embryo Lumen Water',
        xlabel='Model time',
        ylabel='Total lumen water / initial water',
        ylim=(-0.05, 3.85),
    )

    histories = [f'h{h}' for h in range(1301, 1307)] + ['h1307_zero']
    labels_x = [f'130{k}' for k in range(1, 8)]
    x = np.arange(len(histories))
    ext_ar = [topo_summary[h]['exterior_axis_ratio'] - 1.0 for h in histories]
    int_ecc = [whole_results[f'{h}_backbone_sealed_unif_+1']['fine']['cavity_eccentricity'] for h in histories]
    ax3.bar(x - 0.18, ext_ar, width=0.35, color='#56B4E9', label='Exterior axis excess (AR − 1)')
    ax3.bar(x + 0.18, int_ecc, width=0.35, color='#D55E00', label='Internal cavity eccentricity')
    ax3.set(
        title='Histories 1301–1307: Exterior vs Cavity',
        xticks=x,
        xticklabels=labels_x,
        xlabel='Archived 64-cell history',
        ylabel='Dimensionless asymmetry',
        ylim=(0, 0.85),
    )
    ax3.legend(frameon=False, fontsize=7.5, loc='upper left')

    for ax in (ax1, ax2, ax3):
        ax.grid(axis='y', alpha=0.25)
        ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(out_root / 'power_network_summary.png', dpi=180)


def run(benchmark_root: Path, out_root: Path):
    out_root.mkdir(parents=True, exist_ok=True)
    frozen_proto = out_root / 'protocol.md'
    if not frozen_proto.exists():
        frozen_proto.write_bytes(PROTOCOL.read_bytes())
    elif frozen_proto.read_bytes() != PROTOCOL.read_bytes():
        raise ValueError('Protocol differs from frozen copy')
    if (out_root / 'summary.json').exists():
        raise FileExistsError(out_root / 'summary.json')

    two_pocket = reference_check()
    if not two_pocket['passed']:
        raise RuntimeError(two_pocket)

    ckpts = {
        f'h{h}': benchmark_root / 'fresh-spatial-cue-inheritance-v1' / f'h{h}' / 'latest.npz'
        for h in range(1301, 1307)
    }
    for branch in ('zero', 'plus', 'minus'):
        ckpts[f'h1307_{branch}'] = benchmark_root / 'zygote-to-tissue-v2' / branch / 'latest.npz'

    embryos = {}
    topo_summary = {}
    checks = {'two_pocket_reference': bool(two_pocket['passed'])}

    (out_root / 'topology').mkdir(exist_ok=True)
    for tag, path in ckpts.items():
        emb = reconstruct_power_embryo(path)
        embryos[tag] = emb
        checks[f'{tag}_compact_shell'] = emb['n_shell_components'] == 1 and emb['interior_void_fraction'] < 0.01
        checks[f'{tag}_vol_match_reg_v'] = emb['vol_match_err'] < 1e-8
        checks[f'{tag}_power_vol_err'] = emb['newton_vol_err'] < 1e-10
        checks[f'{tag}_reciprocal_area'] = emb['reciprocal_area_err'] < 1e-12
        checks[f'{tag}_has_inner_and_buried'] = emb['n_inner'] >= 8 and emb['n_buried'] >= 100
        checks[f'{tag}_chem_area_corr'] = emb['r_chem'] > 0.70
        checks[f'{tag}_has_mixed_patch'] = emb['patch_net'] is not None

        t_info = {
            k: emb[k] for k in (
                'seed', 'time', 'phi_sha256', 'v_env', 'r_env', 'exterior_axis_ratio',
                'n_shell_components', 'interior_holes', 'interior_void_fraction',
                'vol_match_err', 'newton_iters', 'newton_vol_err',
                'reciprocal_area_err', 'n_inner', 'n_contacts', 'n_buried', 'n_exposed',
                'n_triples', 'n_foam_vertices', 'n_pj_segments', 'r_chem', 'n_mixed_candidates',
            )
        }
        topo_summary[tag] = t_info
        write_json(out_root / 'topology' / f'{tag}.json', t_info)
        print(
            f"Topology {tag:11s}: inner={emb['n_inner']:2d} contacts={emb['n_contacts']:3d} "
            f"(buried={emb['n_buried']:3d}, rim={emb['n_exposed']:3d}) PJ={emb['n_pj_segments']:3d} r_G={emb['r_chem']:.3f}",
            flush=True,
        )

    # 1. Stage 2 six-pocket mixed patch completion across all 7 histories 1301-1307
    patch_dir = out_root / 'six_pocket_patches'
    patch_dir.mkdir(exist_ok=True)
    patch_results = {}
    for tag in [f'h{h}' for h in range(1301, 1307)] + ['h1307_zero']:
        res_p = run_network(embryos[tag]['patch_net'], patch_dir / tag)
        checks[f'{tag}_six_pocket_patch_panel'] = bool(res_p['passed'])
        patch_results[tag] = dict(
            passed=bool(res_p['passed']),
            n_checks=len(res_p['checks']),
            sealed_plus_share=float(res_p['cases']['sealed_+1']['fine']['largest_share']),
            sealed_plus_dom=res_p['cases']['sealed_+1']['fine']['first_dominant_time'],
            leaky_plus_remaining=float(res_p['cases']['leaky_+1']['fine']['remaining_fraction']),
        )
        print(f"Patch {tag:11s}: passed={res_p['passed']} ({len(res_p['checks'])} checks) sealed_share={100*patch_results[tag]['sealed_plus_share']:.2f}%", flush=True)

    # 2 & 3. Whole-embryo ~330-pocket runs across 1301-1307 and h1307 N/G cue branches
    whole_dir = out_root / 'whole_embryo'
    whole_dir.mkdir(exist_ok=True)
    whole_specs = []
    for tag in [f'h{h}' for h in range(1301, 1307)] + ['h1307_zero']:
        whole_specs.extend([
            (tag, 'backbone', False, 1, False, False),
            (tag, 'backbone', True, 1, False, False),
            (tag, 'pinched', False, 1, False, False),
        ])
    # Controls on h1307_zero
    whole_specs.extend([
        ('h1307_zero', 'backbone', False, 0, False, False),
        ('h1307_zero', 'backbone', False, -1, False, False),
        ('h1307_zero', 'backbone', False, 1, False, True),
    ])
    # N/G modulated tension across zero, plus, minus (both area-seeded +1 and equal 0)
    for branch in ('zero', 'plus', 'minus'):
        tag = f'h1307_{branch}'
        if branch != 'zero':
            whole_specs.append((tag, 'backbone', False, 1, False, False))
        whole_specs.append((tag, 'backbone', False, 1, True, False))
        whole_specs.append((tag, 'backbone', False, 0, True, False))

    whole_results = {}
    lsoda_targets = {
        'h1307_zero_backbone_sealed_unif_+1',
        'h1307_zero_backbone_sealed_NG_+1',
        'h1307_zero_pinched_sealed_unif_+1',
    }
    for tag, tmode, vented, sign, ng_on, blocked in whole_specs:
        seal_lbl = 'blocked' if blocked else ('leaky' if vented else 'sealed')
        mech_lbl = 'NG' if ng_on else 'unif'
        sign_lbl = f'{sign:+d}' if sign != 0 else '0'
        run_key = f'{tag}_{tmode}_{seal_lbl}_{mech_lbl}_{sign_lbl}'
        clks = ['coarse', 'fine'] + (['lsoda'] if run_key in lsoda_targets else [])
        row_out = {}
        tracks = {}
        for clk in clks:
            tr, st = solve_whole_embryo(embryos[tag], tmode, vented, sign, ng_on, blocked, clk)
            row_out[clk] = st
            tracks[clk] = tr
            np.savez_compressed(whole_dir / f'{run_key}_{clk}.npz', **tr)
            checks[f'{run_key}_{clk}_water_budget'] = st['water_budget_error'] < 1e-7
            checks[f'{run_key}_{clk}_positive_vol'] = st['min_volume_over_Vstar'] > 0.005

        share_diff = float(np.max(np.abs(tracks['coarse']['largest_share'] - tracks['fine']['largest_share'])))
        checks[f'{run_key}_coarse_vs_fine'] = share_diff < 5e-3
        row_out['coarse_fine_max_share_diff'] = share_diff
        if 'lsoda' in tracks:
            lsoda_diff = abs(row_out['lsoda']['largest_share'] - row_out['fine']['largest_share'])
            checks[f'{run_key}_lsoda_vs_fine'] = lsoda_diff < 1e-3
            row_out['lsoda_fine_end_share_diff'] = lsoda_diff
        if sign == 0 and not ng_on and not vented:
            checks[f'{run_key}_equal_stationary_symmetry'] = float( np.ptp(tracks['fine']['end_volume']) / VSTAR ) < 1e-9

        whole_results[run_key] = row_out
        fst = row_out['fine']
        print(
            f"{run_key:40s} max={100*fst['largest_share']:6.2f}% open={fst['open_pockets']:3d} "
            f"dom={str(fst['dominance_from']):5s} win={fst['winner_cell_ids']} ecc={fst['cavity_eccentricity']:.3f}",
            flush=True,
        )

    # Compute N/G vs uniform cavity shift summary on h1307 (zero, plus, minus)
    ng_comparisons = {}
    for branch in ('zero', 'plus', 'minus'):
        tag = f'h1307_{branch}'
        u_st = whole_results[f'{tag}_backbone_sealed_unif_+1']['fine']
        ng_st = whole_results[f'{tag}_backbone_sealed_NG_+1']['fine']
        ng0_st = whole_results[f'{tag}_backbone_sealed_NG_0']['fine']
        c_u = np.array(u_st['cavity_center'])
        c_ng = np.array(ng_st['cavity_center'])
        shift = float(np.linalg.norm(c_ng - c_u) / embryos[tag]['r_env'])
        ng_comparisons[branch] = dict(
            uniform_winner=u_st['winner_cell_ids'],
            ng_area_winner=ng_st['winner_cell_ids'],
            ng_equal_winner=ng0_st['winner_cell_ids'],
            cavity_shift_over_R_env=shift,
            uniform_winner_mean_N=u_st['ng_metrics']['winner_mean_N'],
            ng_winner_mean_N=ng_st['ng_metrics']['winner_mean_N'],
            uniform_winner_mean_G=u_st['ng_metrics']['winner_mean_G'],
            ng_winner_mean_G=ng_st['ng_metrics']['winner_mean_G'],
            ng_dist_to_N_pole_over_R=ng_st['ng_metrics']['dist_to_N_pole_over_R'],
            ng_dist_to_G_pole_over_R=ng_st['ng_metrics']['dist_to_G_pole_over_R'],
        )

    plot_summary(out_root, whole_results, topo_summary)

    sources = [
        PROTOCOL,
        Path(__file__),
        Path(__file__).with_name('blastocyst_contact_network.py'),
        Path(__file__).with_name('blastocyst_hydraulics.py'),
    ]
    summary = dict(
        two_pocket_reference=two_pocket,
        topology=topo_summary,
        six_pocket_patches=patch_results,
        whole_embryo=whole_results,
        ng_identity_comparison_h1307=ng_comparisons,
        checks=checks,
        passed=all(checks.values()),
        n_passed=int(sum(checks.values())),
        n_checks=len(checks),
        hashes={str(p.resolve()): hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
    )
    write_json(out_root / 'summary.json', summary)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('benchmark_root', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    out = run(args.benchmark_root, args.output)
    print(f"Passed {out['n_passed']} of {out['n_checks']} checks")
    if not out['passed']:
        raise SystemExit(1)
