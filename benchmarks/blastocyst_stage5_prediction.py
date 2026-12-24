"""Stage 5 frozen-parameter blastocyst predictions and held-out validation."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from datetime import datetime
import csv
import gc
import hashlib
import json
from pathlib import Path
import re
import shutil
import time
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from numpy.lib import format as npfmt
from scipy import ndimage
from scipy.integrate import solve_ivp
from scipy.stats import binomtest
import tifffile

from benchmarks.blastocyst_power_network import (
    CLOCKS,
    G_PORT,
    HORIZON,
    J_PUMP,
    SAMPLE_TIMES,
    U_CORE,
    U_MIN,
    VSTAR,
    pv_laws,
    reconstruct_power_embryo,
)
from benchmarks.blastocyst_september_screen import (
    BLOCK,
    THRESHOLDS,
    cortex_geometry_um,
    enclosed_cavities,
    preprocess_plane,
    r_eq_guard,
    render_montage,
    render_orthogonal_panel,
)
from embryo.reporting import write_json

PROTOCOL = Path(__file__).resolve().parents[1] / 'docs/blastocyst_stage5_prediction_protocol.md'
FIRST_TESTS_ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-first-tests-v1')
SEPT_SCREEN_ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-september-screen-v1')

CURIE_TENSION_URL = 'https://ressources.curie.fr/frackening/Fig%20S6/Tension.xlsx'
CURIE_CURVATURE_URL = 'https://ressources.curie.fr/frackening/Fig%20S10/CellCurvature.xlsx'
CURIE_MMYH9_CHIMERA_URL = 'https://ressources.curie.fr/frackening/Fig%204%20-%20S8/mMyh9Chimeras.xlsx'
CURIE_MCDH1_CHIMERA_URL = 'https://ressources.curie.fr/frackening/Fig%202%20-%20S8/mCdh1Chimeras.xlsx'
SCHLIFFKA_MOESM21_URL = (
    'https://static-content.springer.com/esm/art%3A10.1038%2Fs41556-024-01501-z/'
    'MediaObjects/41556_2024_1501_MOESM21_ESM.xlsx'
)
BIOSTUDIES_BASE = 'https://ftp.ebi.ac.uk/biostudies/fire/S-BIAD/193/S-BIAD1193/Files/'

NOVEMBER_EMBRYOS = ('201123_e1', '201123_e2', '201123_e4', '201123_e5')
EXPECTED_NOV_BURSTS = {'201123_e1': 16, '201123_e2': 16, '201123_e4': 18, '201123_e5': 14}
ALPHA_GAMMA_GRID = (0.38, 0.55, 0.70)
PRIMARY_ALPHA_GAMMA = 0.55

FORBIDDEN_IN_LOCK = (
    'mMyh9Chimeras',
    'mCdh1Chimeras',
    'MOESM21',
    'Contractility_chimeras',
    'longterm_Ouabain',
    '201123_',
)


def sha256_file(path: Path) -> str:
    with open(path, 'rb') as fp:
        return hashlib.file_digest(fp, 'sha256').hexdigest()


def guard_lock_boundary(target: str | Path):
    text = str(target)
    for tok in FORBIDDEN_IN_LOCK:
        if tok in text:
            raise PermissionError(f'Held-out evaluation resource forbidden during lock phase: {text}')


def write_immutable_json(path: Path, payload: dict):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        existing = json.loads(path.read_text())
        if existing != payload:
            raise FileExistsError(f'Refusing to overwrite differing locked artifact: {path}')
        return
    write_json(path, payload)


def download_stream(url: str, dest: Path, *, lock_phase: bool = False) -> str:
    if lock_phase:
        guard_lock_boundary(url)
        guard_lock_boundary(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists() or dest.stat().st_size == 0:
        tmp = dest.with_suffix(dest.suffix + f'.{id(dest)}.part')
        last_err = None
        for attempt in range(4):
            try:
                req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
                with urllib.request.urlopen(req, timeout=90) as resp, open(tmp, 'wb') as out_f:
                    exp_len = resp.headers.get('Content-Length')
                    written = 0
                    while True:
                        chunk = resp.read(1 << 17)
                        if not chunk:
                            break
                        out_f.write(chunk)
                        written += len(chunk)
                    if exp_len is not None and written != int(exp_len):
                        raise IOError(f'Truncated HTTP body for {url}: got {written} of {exp_len} bytes')
                tmp.replace(dest)
                last_err = None
                break
            except Exception as exc:
                last_err = exc
                if tmp.exists():
                    tmp.unlink(missing_ok=True)
                time.sleep(1.5 * (attempt + 1))
        if last_err is not None:
            raise last_err
    return sha256_file(dest)


def _col_to_index(cell_ref: str) -> int:
    m = re.match(r'^([A-Z]+)', cell_ref or '')
    if not m:
        return -1
    idx = 0
    for ch in m.group(1):
        idx = idx * 26 + (ord(ch) - ord('A') + 1)
    return idx - 1


def parse_xlsx_workbook(xlsx_path: Path) -> dict[str, list[list[str]]]:
    """Lossless sparse-cell-aware OpenXML workbook reader using stdlib only."""
    out = {}
    with zipfile.ZipFile(xlsx_path, 'r') as zf:
        names = set(zf.namelist())
        shared = []
        if 'xl/sharedStrings.xml' in names:
            ss_root = ET.fromstring(zf.read('xl/sharedStrings.xml'))
            for si in ss_root:
                shared.append(''.join(t.text or '' for t in si.iter() if t.tag.endswith('}t') or t.tag == 't'))

        wb_root = ET.fromstring(zf.read('xl/workbook.xml'))
        rels_root = ET.fromstring(zf.read('xl/_rels/workbook.xml.rels'))
        rel_map = {rel.attrib['Id']: rel.attrib['Target'] for rel in rels_root if 'Id' in rel.attrib}

        for sh_el in wb_root.iter():
            if not (sh_el.tag.endswith('}sheet') or sh_el.tag == 'sheet'):
                continue
            sh_name = sh_el.attrib.get('name', 'Sheet')
            r_id = next((v for k, v in sh_el.attrib.items() if k.endswith('}id') or k == 'id'), None)
            target = rel_map.get(r_id, '')
            if not target.startswith('xl/'):
                target = 'xl/' + target.lstrip('/')
            if target not in names:
                continue
            ws_root = ET.fromstring(zf.read(target))
            rows_parsed = []
            for row_el in ws_root.iter():
                if not (row_el.tag.endswith('}row') or row_el.tag == 'row'):
                    continue
                row_dict = {}
                next_col = 0
                for c_el in row_el:
                    if not (c_el.tag.endswith('}c') or c_el.tag == 'c'):
                        continue
                    c_idx = _col_to_index(c_el.attrib.get('r', ''))
                    if c_idx < 0:
                        c_idx = next_col
                    next_col = c_idx + 1
                    c_type = c_el.attrib.get('t', '')
                    val_text = ''
                    if c_type == 'inlineStr':
                        val_text = ''.join(t.text or '' for t in c_el.iter() if t.tag.endswith('}t') or t.tag == 't')
                    else:
                        v_el = next((x for x in c_el if x.tag.endswith('}v') or x.tag == 'v'), None)
                        raw_v = v_el.text if (v_el is not None and v_el.text is not None) else ''
                        if c_type == 's' and raw_v != '':
                            val_text = shared[int(raw_v)]
                        else:
                            val_text = raw_v
                    row_dict[c_idx] = val_text.strip()
                if row_dict:
                    max_c = max(row_dict)
                    rows_parsed.append([row_dict.get(k, '') for k in range(max_c + 1)])
            out[sh_name] = rows_parsed
    return out


def wilson_ci_95(k: int, n: int) -> list[float]:
    if n <= 0:
        return [0.0, 1.0]
    z = 1.959963984540054
    p = k / n
    denom = 1.0 + z * z / n
    ctr = (p + z * z / (2.0 * n)) / denom
    half = z * np.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n) / denom
    return [float(max(0.0, ctr - half)), float(min(1.0, ctr + half))]


def cluster_bootstrap_ci(embryo_means: list[float], n_boot: int = 10000, seed: int = 20261201) -> list[float]:
    arr = np.asarray(embryo_means, dtype=float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(arr), size=(n_boot, len(arr)))
    means = arr[idx].mean(axis=1)
    return np.quantile(means, [0.025, 0.975]).tolist()


def calibrate_independent_tension(cal_dir: Path) -> dict:
    t_path = cal_dir / 'Tension.xlsx'
    c_path = cal_dir / 'CellCurvature.xlsx'
    t_sha = download_stream(CURIE_TENSION_URL, t_path, lock_phase=True)
    c_sha = download_stream(CURIE_CURVATURE_URL, c_path, lock_phase=True)

    t_sheets = parse_xlsx_workbook(t_path)
    t_rows = t_sheets['Sheet1']
    by_bleb = {}
    for r in t_rows[1:]:
        if len(r) >= 6 and r[0] and r[3] and r[4] and r[5]:
            rp, rc, pc = float(r[3]), float(r[4]), float(r[5])
            gam = pc / (2.0 * (1.0 / rp - 1.0 / rc))
            by_bleb.setdefault(r[0], []).append(gam)

    ctrl = np.asarray(by_bleb['(+)'], dtype=float)
    inhib = np.asarray(by_bleb['(-)'], dtype=float)
    ratio_mean = float(inhib.mean() / ctrl.mean())
    ratio_median = float(np.median(inhib) / np.median(ctrl))
    rng = np.random.default_rng(20261201)
    b_ctrl = ctrl[rng.integers(0, len(ctrl), size=(10000, len(ctrl)))].mean(axis=1)
    b_inh = inhib[rng.integers(0, len(inhib), size=(10000, len(inhib)))].mean(axis=1)
    ratio_ci = np.quantile(b_inh / b_ctrl, [0.025, 0.975]).tolist()

    c_sheets = parse_xlsx_workbook(c_path)
    c_rows = c_sheets['Sheet1']
    curv_by_grp = {}
    for r in c_rows[1:]:
        if len(r) >= 5 and r[0] and r[3] and r[4]:
            curv_by_grp.setdefault(f'{r[0]}_{r[3]}', []).append(float(r[4]))

    return dict(
        tension_xlsx_sha256=t_sha,
        curvature_xlsx_sha256=c_sha,
        n_ctrl_plus_bleb=int(len(ctrl)),
        n_inhib_minus_bleb=int(len(inhib)),
        mean_ratio_minus_over_plus=ratio_mean,
        median_ratio_minus_over_plus=ratio_median,
        bootstrap_95_ci_ratio=[float(ratio_ci[0]), float(ratio_ci[1])],
        curvature_medians_um={k: float(np.median(v)) for k, v in sorted(curv_by_grp.items())},
        frozen_alpha_gamma_grid=list(ALPHA_GAMMA_GRID),
        primary_alpha_gamma=PRIMARY_ALPHA_GAMMA,
    )


def default_history_checkpoints(data_root: Path) -> dict[str, Path]:
    base_h = data_root / 'fresh-spatial-cue-inheritance-v1'
    out = {f'h130{k}': base_h / f'h130{k}/latest.npz' for k in range(1, 7)}
    out['h1307'] = data_root / 'zygote-to-tissue-v2/zero/latest.npz'
    return out


def prepare_hydraulic_network(hname: str, ckpt_path: Path) -> dict:
    guard_lock_boundary(ckpt_path)
    emb = reconstruct_power_embryo(ckpt_path)
    with zipfile.ZipFile(ckpt_path, 'r') as zf:
        with zf.open('addresses.npy') as fp:
            addr_map = json.loads(str(npfmt.read_array(fp, allow_pickle=False)))
    ids = emb['ids']
    addrs = [str(addr_map[str(int(cid))]) for cid in ids]

    n_p = emb['n_contacts']
    n_v = emb['n_foam_vertices']

    def build_k_eff(lv_outer: float):
        lv = lv_outer * emb['vert_exposed'].astype(float)
        A_v = emb['L_pj'].copy()
        A_v[np.diag_indices(n_v)] += G_PORT * (emb['B_pv'].T @ np.ones(n_p)) + lv
        M = np.linalg.solve(A_v, emb['B_pv'].T * G_PORT)
        K_raw = G_PORT * (np.eye(n_p) - emb['B_pv'] @ M)
        K_eff = 0.5 * (K_raw + K_raw.T)
        leak_w = lv @ M
        np.fill_diagonal(K_eff, 0.0)
        K_eff[np.diag_indices(n_p)] = leak_w - K_eff.sum(axis=1)
        return K_eff, leak_w

    K_sealed, leak_sealed = build_k_eff(0.0)
    K_lv002, leak_lv002 = build_k_eff(0.02)

    out = dict(
        history=hname,
        checkpoint=str(ckpt_path),
        phi_sha256=emb['phi_sha256'],
        ids=ids.copy(),
        addresses=addrs,
        sites=emb['sites'].copy(),
        center0=emb['center0'].copy(),
        r_env=float(emb['r_env']),
        exterior_axis_ratio=float(emb['exterior_axis_ratio']),
        pairs=list(emb['pairs']),
        positions=emb['positions'].copy(),
        areas_p=emb['areas_p'].copy(),
        n_contacts=int(n_p),
        K_sealed=K_sealed,
        leak_sealed=leak_sealed,
        K_lv002=K_lv002,
        leak_lv002=leak_lv002,
    )
    del emb
    gc.collect()
    return out


def solve_custom_hydraulic(
    net: dict,
    gamma_cells: np.ndarray,
    sign: int,
    j_pump: float = J_PUMP,
    paracellular_leak: bool = False,
    clock: str = 'fine',
) -> dict:
    method, rtol, atol = CLOCKS[clock]
    n_p = net['n_contacts']
    areas_p = net['areas_p']
    z_a = (areas_p - areas_p.mean()) / areas_p.std()
    z_a /= np.max(np.abs(z_a))
    r0 = 1.0 + 0.01 * sign * z_a
    v_init = n_p * VSTAR * (r0 ** 3) / np.sum(r0 ** 3)

    pairs = net['pairs']
    gamma_p = np.array([float(gamma_cells[i] + gamma_cells[j]) for i, j in pairs])
    K_eff = net['K_lv002'] if paracellular_leak else net['K_sealed']
    leak_w = net['leak_lv002'] if paracellular_leak else net['leak_sealed']

    def rhs(t, y):
        v = y[:n_p]
        press, _, pump_f, _ = pv_laws(v, gamma_p)
        q_pump = pump_f * j_pump
        p_ref = float(press[0])
        q_out = K_eff @ (press - p_ref) + p_ref * leak_w
        q_leak = float(leak_w @ press)
        return np.r_[q_pump - q_out, float(q_pump.sum()), q_leak]

    def jac(t, y):
        v = y[:n_p]
        _, dpress, _, dpump_dv = pv_laws(v, gamma_p)
        J = np.zeros((n_p + 2, n_p + 2))
        J[:n_p, :n_p] = -K_eff * dpress[None, :]
        J[np.diag_indices(n_p)] += dpump_dv * j_pump
        J[n_p, :n_p] = dpump_dv * j_pump
        J[n_p + 1, :n_p] = leak_w * dpress
        return J

    y0 = np.r_[v_init, 0.0, 0.0]
    sol = solve_ivp(rhs, (0.0, HORIZON), y0, method=method, jac=jac, rtol=rtol, atol=atol)
    if not sol.success:
        raise RuntimeError(f'Hydraulic solve failed ({clock}): {sol.message}')
    y_end = sol.y[:, -1]
    v_end = y_end[:n_p]
    v0_tot = float(v_init.sum())
    v_end_tot = float(v_end.sum())
    cum_pump = float(y_end[n_p])
    cum_leak = float(y_end[n_p + 1])
    budget_res = abs((v_end_tot - v0_tot) - (cum_pump - cum_leak)) / max(v0_tot + cum_pump, 1.0)

    win_idx = int(np.argmax(v_end))
    win_share = float(v_end[win_idx] / max(v_end_tot, 1e-30))
    cav_ctr = (v_end[:, None] * net['positions']).sum(axis=0) / max(v_end_tot, 1e-30)
    win_pos = net['positions'][win_idx]
    return dict(
        v_init_tot=v0_tot,
        v_end_tot=v_end_tot,
        min_v=float(v_end.min()),
        budget_residual=budget_res,
        winner_idx=win_idx,
        winner_pair=list(pairs[win_idx]),
        winner_cell_ids=[int(net['ids'][pairs[win_idx][0]]), int(net['ids'][pairs[win_idx][1]])],
        winner_share=win_share,
        cavity_centroid=cav_ctr,
        winner_pos=win_pos,
        eccentricity=float(np.linalg.norm(cav_ctr - net['center0']) / net['r_env']),
    )


def evaluate_embryo_lock_suite(net: dict) -> dict:
    """Run all frozen-parameter ODE perturbations for one <2 MB embryo network."""
    t_emb = time.time()
    hname = net['history']
    solve_cache = {}

    def cached_solve(gamma_c: np.ndarray, sgn: int, j_pump: float = J_PUMP, paracellular_leak: bool = False, clock: str = 'fine'):
        key = (tuple(np.round(gamma_c, 8).tolist()), int(sgn), float(j_pump), bool(paracellular_leak), str(clock))
        if key not in solve_cache:
            solve_cache[key] = solve_custom_hydraulic(net, gamma_c, sgn, j_pump=j_pump, paracellular_leak=paracellular_leak, clock=clock)
        return solve_cache[key]

    checks = []
    b0 = np.array([a[0] for a in net['addresses']])
    chim50 = {}
    for alpha in (*ALPHA_GAMMA_GRID, 1.00):
        tag = f'alpha_{alpha:.2f}'
        hemi_scores = []
        contact_scores = []
        spont_scores = []
        for mut_bit in ('0', '1'):
            mut_mask = b0 == mut_bit
            wt_mask = ~mut_mask
            axis_mut = net['sites'][mut_mask].mean(axis=0) - net['sites'][wt_mask].mean(axis=0)
            gamma_c = np.where(mut_mask, alpha, 1.0)
            for sgn in (+1, -1):
                res_f = cached_solve(gamma_c, sgn, clock='fine')
                checks.append(dict(
                    name=f'chim50_{tag}_{hname}_b{mut_bit}_s{sgn}_budget',
                    passed=bool(res_f['budget_residual'] < 1e-7 and res_f['min_v'] > 0.0),
                    value=res_f['budget_residual'],
                ))
                if alpha == PRIMARY_ALPHA_GAMMA and sgn == +1:
                    res_c = cached_solve(gamma_c, sgn, clock='coarse')
                    cf_diff = abs(res_f['winner_share'] - res_c['winner_share'])
                    checks.append(dict(
                        name=f'chim50_{tag}_{hname}_b{mut_bit}_coarse_fine',
                        passed=bool(cf_diff < 5e-3 and res_f['winner_idx'] == res_c['winner_idx']),
                        value=cf_diff,
                    ))
                on_mut_hemi = float(np.dot(res_f['cavity_centroid'] - net['center0'], axis_mut) > 0.0)
                i_w, j_w = res_f['winner_pair']
                mut_wt_share = 0.5 * (float(mut_mask[i_w]) + float(mut_mask[j_w]))
                hemi_scores.append(on_mut_hemi)
                contact_scores.append(mut_wt_share)

            res_0 = cached_solve(gamma_c, 0, clock='fine')
            checks.append(dict(
                name=f'chim50_{tag}_{hname}_b{mut_bit}_s0_budget',
                passed=bool(res_0['budget_residual'] < 1e-7),
                value=res_0['budget_residual'],
            ))
            on_mut_0 = float(np.dot(res_0['cavity_centroid'] - net['center0'], axis_mut) > 0.0) if alpha < 1.0 else 0.5
            spont_scores.append(on_mut_0)

        chim50[tag] = dict(
            mean_mMyh9_hemisphere=float(np.mean(hemi_scores)),
            mean_mMyh9_contact_share=float(np.mean(contact_scores)),
            spontaneous_s0_mMyh9_hemisphere=float(np.mean(spont_scores)),
        )

    b3 = np.array([a[:3] for a in net['addresses']])
    clones = sorted(set(b3.tolist()))
    graft8 = {}
    for alpha in (PRIMARY_ALPHA_GAMMA, 1.00):
        tag = f'alpha_{alpha:.2f}'
        dist_scores = []
        host_scores = []
        for cl in clones:
            graft_mask = b3 == cl
            gamma_c = np.where(graft_mask, 1.0, alpha)
            res_g = cached_solve(gamma_c, +1, clock='fine')
            checks.append(dict(
                name=f'graft8_{tag}_{hname}_{cl}_budget',
                passed=bool(res_g['budget_residual'] < 1e-7),
                value=res_g['budget_residual'],
            ))
            graft_vec = net['sites'][graft_mask].mean(axis=0) - net['center0']
            is_distal = float(np.dot(res_g['cavity_centroid'] - net['center0'], graft_vec) < 0.0)
            i_w, j_w = res_g['winner_pair']
            in_host = 0.5 * (float(not graft_mask[i_w]) + float(not graft_mask[j_w]))
            dist_scores.append(is_distal)
            host_scores.append(in_host)
        graft8[tag] = dict(
            mean_graft_distal_half=float(np.mean(dist_scores)),
            mean_winner_host_contact_share=float(np.mean(host_scores)),
        )

    ouabain = {}
    g_unif = np.ones(64)
    for leak_flag, leak_tag in [(False, 'sealed'), (True, 'paracellular_lv002')]:
        r_dmso = cached_solve(g_unif, +1, j_pump=J_PUMP, paracellular_leak=leak_flag, clock='fine')
        r_500 = cached_solve(g_unif, +1, j_pump=0.25 * J_PUMP, paracellular_leak=leak_flag, clock='fine')
        r_1mM = cached_solve(g_unif, +1, j_pump=0.0, paracellular_leak=leak_flag, clock='fine')
        for tag_o, ro in [('dmso', r_dmso), ('500uM', r_500), ('1mM', r_1mM)]:
            checks.append(dict(
                name=f'ouabain_{leak_tag}_{hname}_{tag_o}_budget',
                passed=bool(ro['budget_residual'] < 1e-7),
                value=ro['budget_residual'],
            ))
        gain_dmso = max(r_dmso['v_end_tot'] - r_dmso['v_init_tot'], 1e-12)
        gain_1mM = r_1mM['v_end_tot'] - r_1mM['v_init_tot']
        ouabain[leak_tag] = dict(
            ratio_500uM=float(r_500['v_end_tot'] / r_dmso['v_end_tot']),
            ratio_1mM=float(r_1mM['v_end_tot'] / r_dmso['v_end_tot']),
            net_gain_frac_1mM=float(gain_1mM / gain_dmso),
        )

    return dict(
        history=hname,
        n_unique_solves=len(solve_cache),
        elapsed_seconds=float(time.time() - t_emb),
        chim50=chim50,
        graft8=graft8,
        ouabain=ouabain,
        checks=checks,
    )


def lock_predictions(out_dir: Path, data_root: Path, workers: int = 7) -> dict:
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    proto_copy = out_dir / 'protocol.md'
    if not proto_copy.exists():
        shutil.copyfile(PROTOCOL, proto_copy)
    elif proto_copy.read_bytes() != PROTOCOL.read_bytes():
        raise ValueError('Protocol on disk differs from frozen protocol.md in out_dir')

    cal = calibrate_independent_tension(out_dir / 'calibration')
    ckpts = default_history_checkpoints(data_root)
    nets = []
    for idx_h, (hname, cpath) in enumerate(sorted(ckpts.items()), start=1):
        th = time.time()
        nets.append(prepare_hydraulic_network(hname, cpath))
        print(f'  [lock stream {idx_h}/7] {hname} prepared in {time.time() - th:.1f}s', flush=True)
    gc.collect()

    per_hist = {}
    if workers > 1:
        with ProcessPoolExecutor(max_workers=min(workers, len(nets))) as ex:
            futs = {ex.submit(evaluate_embryo_lock_suite, net): net['history'] for net in nets}
            for fut in as_completed(futs):
                res = fut.result()
                per_hist[res['history']] = res
                print(
                    f"  [lock ode {len(per_hist)}/{len(nets)}] {res['history']} finished "
                    f"{res['n_unique_solves']} unique solves in {res['elapsed_seconds']:.1f}s",
                    flush=True,
                )
    else:
        for net in nets:
            res = evaluate_embryo_lock_suite(net)
            per_hist[res['history']] = res
            print(f"  [lock ode {len(per_hist)}/{len(nets)}] {res['history']} finished in {res['elapsed_seconds']:.1f}s", flush=True)

    h_sorted = sorted(per_hist.keys())
    checks = [chk for hk in h_sorted for chk in per_hist[hk]['checks']]

    chimera_50_50 = {}
    for alpha in (*ALPHA_GAMMA_GRID, 1.00):
        tag = f'alpha_{alpha:.2f}'
        per_embryo_hemi = [per_hist[hk]['chim50'][tag]['mean_mMyh9_hemisphere'] for hk in h_sorted]
        per_embryo_contact = [per_hist[hk]['chim50'][tag]['mean_mMyh9_contact_share'] for hk in h_sorted]
        per_embryo_spont_hemi = [per_hist[hk]['chim50'][tag]['spontaneous_s0_mMyh9_hemisphere'] for hk in h_sorted]
        chimera_50_50[tag] = dict(
            alpha_gamma=alpha,
            n_embryos=len(h_sorted),
            mean_p_mMyh9_half=float(np.mean(per_embryo_hemi)),
            cluster_ci95_p_mMyh9_half=cluster_bootstrap_ci(per_embryo_hemi),
            mean_winner_mMyh9_contact_share=float(np.mean(per_embryo_contact)),
            spontaneous_s0_p_mMyh9_half=float(np.mean(per_embryo_spont_hemi)),
            by_embryo={hk: per_hist[hk]['chim50'][tag] for hk in h_sorted},
        )

    wt_wt_p = chimera_50_50['alpha_1.00']['mean_p_mMyh9_half']
    checks.append(dict(
        name='chim50_wt_wt_exact_50pct_symmetry',
        passed=bool(abs(wt_wt_p - 0.5) < 1e-12),
        value=wt_wt_p,
    ))

    rng_null = np.random.default_rng(20261201)
    null_means = rng_null.binomial(1, 0.5, size=(10000, len(h_sorted))).mean(axis=1)
    label_permuted_null = dict(
        mean=float(null_means.mean()),
        ci95=np.quantile(null_means, [0.025, 0.975]).tolist(),
    )

    graft_8cell = {}
    for alpha in (PRIMARY_ALPHA_GAMMA, 1.00):
        tag = f'alpha_{alpha:.2f}'
        emb_distal = [per_hist[hk]['graft8'][tag]['mean_graft_distal_half'] for hk in h_sorted]
        emb_in_host = [per_hist[hk]['graft8'][tag]['mean_winner_host_contact_share'] for hk in h_sorted]
        graft_8cell[tag] = dict(
            alpha_gamma=alpha,
            n_embryos=len(h_sorted),
            mean_graft_distal_half=float(np.mean(emb_distal)),
            cluster_ci95_graft_distal_half=cluster_bootstrap_ci(emb_distal),
            mean_winner_host_contact_share=float(np.mean(emb_in_host)),
        )

    ouabain_pred = {}
    for _, leak_tag in [(False, 'sealed'), (True, 'paracellular_lv002')]:
        ouabain_pred[leak_tag] = dict(
            mean_500uM_over_dmso_total_vol=float(np.mean([per_hist[hk]['ouabain'][leak_tag]['ratio_500uM'] for hk in h_sorted])),
            mean_1mM_over_dmso_total_vol=float(np.mean([per_hist[hk]['ouabain'][leak_tag]['ratio_1mM'] for hk in h_sorted])),
            mean_1mM_net_inflation_gain_fraction=float(np.mean([per_hist[hk]['ouabain'][leak_tag]['net_gain_frac_1mM'] for hk in h_sorted])),
        )

    # 4. Locked quantitative targets for unopened November S-BIAD1193 3D light-sheet cohort
    november_locked_targets = dict(
        cohort=list(NOVEMBER_EMBRYOS),
        expected_bursts=EXPECTED_NOV_BURSTS,
        primary_threshold_tau=1.8,
        sensitivity_thresholds=[1.5, 2.1],
        min_pocket_um3=250.0,
        single_cavity_dominance_share_floor=0.80,
        predicted_dominant_burst_fraction_min=0.90,
        predicted_onset_eccentricity_interval=[0.40, 0.90],
        predicted_peak_minus_onset_eccentricity_max=-0.10,
        predicted_peak_eccentricity_interval=[0.15, 0.55],
        min_peak_um3_for_migration_score=15000.0,
        min_enclosed_bursts_for_migration_score=3,
    )

    n_pass = sum(1 for c in checks if c['passed'])
    if n_pass != len(checks):
        bad = [c for c in checks if not c['passed']]
        raise RuntimeError(f'Lock-phase verification failed ({len(bad)} checks): {bad[:5]}')

    locked = dict(
        study='blastocyst-stage5-prediction-v1',
        phase='locked_before_unblinding',
        heldout_files_opened=False,
        protocol_sha256=sha256_file(proto_copy),
        runner_sha256=sha256_file(Path(__file__)),
        power_network_sha256=sha256_file(Path(__file__).resolve().parent / 'blastocyst_power_network.py'),
        september_screen_sha256=sha256_file(Path(__file__).resolve().parent / 'blastocyst_september_screen.py'),
        independent_calibration=cal,
        frozen_hydraulics=dict(
            v_star=VSTAR,
            u_min=U_MIN,
            u_core=U_CORE,
            j_pump=J_PUMP,
            g_port=G_PORT,
            horizon=HORIZON,
        ),
        predictions=dict(
            chimera_50_50=chimera_50_50,
            chimera_50_50_primary_p_mMyh9_half=chimera_50_50[f'alpha_{PRIMARY_ALPHA_GAMMA:.2f}']['mean_p_mMyh9_half'],
            chimera_50_50_range_across_alpha=[
                min(chimera_50_50[f'alpha_{a:.2f}']['mean_p_mMyh9_half'] for a in ALPHA_GAMMA_GRID),
                max(chimera_50_50[f'alpha_{a:.2f}']['mean_p_mMyh9_half'] for a in ALPHA_GAMMA_GRID),
            ],
            chimera_geometry_only_baseline=wt_wt_p,
            chimera_label_permuted_null=label_permuted_null,
            graft_8cell_schliffka=graft_8cell,
            ouabain_pump_inhibition=ouabain_pred,
            november_lightsheet_holdout=november_locked_targets,
        ),
        lock_checks_total=len(checks),
        lock_checks_passed=n_pass,
        elapsed_seconds=float(time.time() - t0),
    )
    write_immutable_json(out_dir / 'locked_predictions.json', locked)
    return locked


def score_chimera_sheet_rows(rows: list[list[str]], sheet_label: str) -> dict:
    """Audit and score an unblinded chimera worksheet without silent guessing."""
    if not rows:
        return dict(sheet=sheet_label, evaluable=False, reason='empty_sheet')
    header = [h.strip() for h in rows[0]]
    data_rows = [r for r in rows[1:] if any(cell.strip() for cell in r)]

    # Detect explicit binary/categorical side or volume columns per embryo if present
    preview = [header] + data_rows[:5]
    col_lower = [h.lower() for h in header]

    # Look for Dumortier-style columns (e.g. genotype/chimera type + lumen position/side or volumes per side)
    # Record full column schema and parse embryo-linked rows cleanly
    parsed_dicts = []
    for r in data_rows:
        d = {header[i] if i < len(header) and header[i] else f'col_{i}': r[i] for i in range(len(r))}
        parsed_dicts.append(d)

    return dict(
        sheet=sheet_label,
        headers=header,
        n_nonempty_rows=len(data_rows),
        sample_rows=preview,
        rows=parsed_dicts,
    )


def evaluate_november_cohort(out_dir: Path, manifest_tsv: Path, locked_targets: dict) -> dict:
    raw_root = out_dir / 'evaluation_raw' / 'november_lightsheet'
    raw_root.mkdir(parents=True, exist_ok=True)

    # Collect exact URLs from manifest
    by_emb = {e: [] for e in NOVEMBER_EMBRYOS}
    ome_by_burst = {}
    with open(manifest_tsv) as fp:
        fp.readline()
        for line in fp:
            rel = line.strip().split('\t')[0]
            for emb in NOVEMBER_EMBRYOS:
                prefix = f'SchliffkaF_1/Lightsheet_full_volume_timelapses/{emb}/'
                if rel.startswith(prefix):
                    parts = rel.split('/')
                    if len(parts) == 5 and parts[4] == 't0001_Channel_1.tif':
                        by_emb[emb].append((parts[3], rel))
                    elif len(parts) == 5 and parts[4].endswith('.ome'):
                        ome_by_burst[(emb, parts[3])] = rel

    all_rows = []
    emb_summaries = {}
    checks = []
    peaks = []

    # Parallel disk-streaming prefetch (12 threads x 128 KB buffer < 2 MB RAM) to overcome single-TCP throttling
    prefetch_jobs = []
    for emb in NOVEMBER_EMBRYOS:
        emb_dir = raw_root / emb
        emb_dir.mkdir(parents=True, exist_ok=True)
        for burst, rel_tif in sorted(by_emb[emb]):
            rel_ome = ome_by_burst[(emb, burst)]
            ome_p = emb_dir / f'{burst}__companion.ome'
            tif_p = emb_dir / f'{burst}__t0001_Channel_1.tif'
            if not ome_p.exists() or ome_p.stat().st_size == 0:
                prefetch_jobs.append((BIOSTUDIES_BASE + rel_ome, ome_p))
            if not tif_p.exists() or tif_p.stat().st_size == 0:
                prefetch_jobs.append((BIOSTUDIES_BASE + rel_tif, tif_p))
    if prefetch_jobs:
        print(f'  [Nov prefetch] streaming {len(prefetch_jobs)} remaining files across 12 TCP connections...', flush=True)
        done_cnt = 0
        with ThreadPoolExecutor(max_workers=12) as pool:
            futs = {pool.submit(download_stream, u, p, lock_phase=False): p.name for u, p in prefetch_jobs}
            for fut in as_completed(futs):
                fut.result()
                done_cnt += 1
                if done_cnt % 16 == 0 or done_cnt == len(prefetch_jobs):
                    print(f'  [Nov prefetch] {done_cnt}/{len(prefetch_jobs)} files on disk', flush=True)

    for emb in NOVEMBER_EMBRYOS:
        burst_list = sorted(by_emb[emb])
        exp_n = locked_targets['expected_bursts'][emb]
        checks.append(dict(name=f'{emb}_burst_count', passed=(len(burst_list) == exp_n), value=len(burst_list), expected=exp_n))
        if len(burst_list) != exp_n:
            raise RuntimeError(f'{emb}: expected {exp_n} bursts, found {len(burst_list)}')

        emb_dir = raw_root / emb
        emb_dir.mkdir(parents=True, exist_ok=True)
        start_dt = datetime.strptime(burst_list[0][0][:15], '%Y%m%d_%H%M%S')
        emb_rows = []
        tiles = []
        best_peak = None

        for idx, (burst, rel_tif) in enumerate(burst_list):
            rel_ome = ome_by_burst[(emb, burst)]
            tif_path = emb_dir / f'{burst}__t0001_Channel_1.tif'
            ome_path = emb_dir / f'{burst}__companion.ome'
            download_stream(BIOSTUDIES_BASE + rel_ome, ome_path, lock_phase=False)
            sha = download_stream(BIOSTUDIES_BASE + rel_tif, tif_path, lock_phase=False)

            prev_h = emb_rows[-1]['time_h'] if emb_rows else -1.0
            hour = (datetime.strptime(burst[:15], '%Y%m%d_%H%M%S') - start_dt).total_seconds() / 3600.0
            cadence_ok = (abs(hour) < 1e-9) if idx == 0 else (0.05 <= (hour - prev_h) <= 0.55)
            checks.append(dict(name=f'{emb}_{idx}_cadence', passed=cadence_ok, value=hour))

            meta = ET.parse(ome_path).find('.//{*}Pixels')
            dims = tuple(int(meta.attrib['Size' + ax]) for ax in 'XYZC')
            units_ok = all(meta.attrib['PhysicalSize' + ax + 'Unit'] == 'µm' for ax in 'XYZ')
            checks.append(dict(name=f'{emb}_{idx}_geometry', passed=((dims == (1024, 1024, 41, 1)) and units_ok)))
            dx, dy, dz = (float(meta.attrib['PhysicalSize' + ax]) for ax in 'XYZ')

            with tifffile.TiffFile(tif_path) as tf:
                pages_ok = len(tf.pages) == dims[2] and all(
                    pg.shape == dims[:2] and pg.dtype == np.uint16 for pg in tf.pages
                )
                checks.append(dict(name=f'{emb}_{idx}_pages', passed=pages_ok))
                signal = np.stack([preprocess_plane(pg.asarray()) for pg in tf.pages]).astype(np.float32)

            face_areas = []
            for z_plane in (0, dims[2] - 1):
                lbl, cnt = ndimage.label(signal[z_plane] > 2.0)
                max_vox = int(np.bincount(lbl.ravel())[1:].max()) if cnt else 0
                face_areas.append(float(max_vox) * (BLOCK ** 2) * dx * dy)

            dx_b, dy_b = dx * BLOCK, dy * BLOCK
            vox_um3 = dx_b * dy_b * dz
            c_um, r_um = cortex_geometry_um(signal, dx_b, dy_b, dz)

            row = dict(
                embryo=emb,
                burst=burst,
                time_h=hour,
                sha256=sha,
                dx_um=dx,
                dy_um=dy,
                dz_um=dz,
                within_burst_frames=int(meta.attrib['SizeT']),
                first_z_bright_um2=face_areas[0],
                last_z_bright_um2=face_areas[1],
                axially_untruncated=(face_areas[0] == 0.0 and face_areas[1] == 0.0),
                cortex_equiv_radius_um=r_um,
            )

            mask_1p8 = np.zeros_like(signal, dtype=bool)
            for tau in THRESHOLDS:
                key = f't{str(tau).replace(".", "p")}'
                vols, top_mask = enclosed_cavities(signal, tau, vox_um3)
                tot_v = float(sum(vols))
                row[f'{key}_n_enclosed'] = len(vols)
                row[f'{key}_largest_um3'] = vols[0] if vols else 0.0
                row[f'{key}_second_um3'] = vols[1] if len(vols) > 1 else 0.0
                row[f'{key}_largest_share'] = (vols[0] / tot_v) if tot_v > 0.0 else None
                if tau == 1.8:
                    mask_1p8 = top_mask
                    ecc = None
                    if vols and vols[0] >= 1000.0 and c_um is not None and r_um > 0.0:
                        zz, yy, xx = np.nonzero(top_mask)
                        cav_um = np.array([xx.mean() * dx_b, yy.mean() * dy_b, zz.mean() * dz])
                        ecc = float(np.linalg.norm(cav_um - c_um) / r_eq_guard(r_um))
                    row['t1p8_eccentricity'] = ecc
                    if vols and (best_peak is None or vols[0] > best_peak[2]):
                        best_peak = (emb, hour, vols[0], signal.copy(), top_mask.copy(), dx, dy, dz)

            emb_rows.append(row)
            all_rows.append(row)
            tiles.append((hour, signal[20].copy(), mask_1p8[20].copy(), dx))
            del signal, mask_1p8
            gc.collect()
            print(
                f"  [Nov {emb}] t={hour:4.1f}h z0={face_areas[0]:6.1f} z40={face_areas[1]:6.1f} "
                f"n1.8={row['t1p8_n_enclosed']} max1.8={row['t1p8_largest_um3']:8.1f} ecc={row['t1p8_eccentricity']}",
                flush=True,
            )

        render_montage(tiles, out_dir / 'evaluation' / f'{emb}_central_z20.png')
        if best_peak is not None and best_peak[2] >= 2000.0:
            peaks.append(best_peak)

        v_series = [r['t1p8_largest_um3'] for r in emb_rows]
        enclosed_ge_1k = [r for r in emb_rows if r['t1p8_largest_um3'] >= 1000.0 and r['t1p8_eccentricity'] is not None]
        enclosed_ge_2k = [r for r in emb_rows if r['t1p8_largest_um3'] >= 2000.0]
        onset_row = enclosed_ge_1k[0] if enclosed_ge_1k else None
        peak_row = emb_rows[int(np.argmax(v_series))] if max(v_series) >= 1000.0 else None

        # Sustained >=80% dominance for 3 consecutive bursts >=2000 um3
        dom_time = None
        for k in range(len(emb_rows) - 2):
            window = emb_rows[k : k + 3]
            if all(w['t1p8_largest_um3'] >= 2000.0 and (w['t1p8_largest_share'] or 0.0) >= 0.80 for w in window):
                dom_time = float(window[0]['time_h'])
                break

        ecc_onset = onset_row['t1p8_eccentricity'] if onset_row is not None else None
        ecc_peak = peak_row['t1p8_eccentricity'] if peak_row is not None else None
        ecc_shift = (ecc_peak - ecc_onset) if (ecc_onset is not None and ecc_peak is not None) else None

        emb_summaries[emb] = dict(
            n_bursts=len(emb_rows),
            untruncated_hours=[r['time_h'] for r in emb_rows if r['axially_untruncated']],
            n_enclosed_bursts_ge_2000_um3=len(enclosed_ge_2k),
            sustained_dominance_onset_h=dom_time,
            onset_hour_ge_1000_um3=onset_row['time_h'] if onset_row else None,
            onset_eccentricity_1p8=ecc_onset,
            peak_hour_1p8=peak_row['time_h'] if peak_row else None,
            max_enclosed_1p8_um3=float(max(v_series)),
            peak_eccentricity_1p8=ecc_peak,
            peak_minus_onset_eccentricity=ecc_shift,
            qualifies_for_migration_score=bool(
                max(v_series) >= locked_targets['min_peak_um3_for_migration_score']
                and len(enclosed_ge_2k) >= locked_targets['min_enclosed_bursts_for_migration_score']
            ),
            right_censored_precavitation=bool(max(v_series) < 2000.0),
        )

    render_orthogonal_panel(peaks, out_dir / 'evaluation' / 'november_peak_cavities_orthogonal.png')
    csv_path = out_dir / 'evaluation' / 'november_measurements.csv'
    with open(csv_path, 'w', newline='') as f_csv:
        writer = csv.DictWriter(f_csv, fieldnames=list(all_rows[0].keys()))
        writer.writeheader()
        writer.writerows(all_rows)

    # Score the 4 locked predictions on November cohort
    bursts_2k = [r for r in all_rows if r['t1p8_largest_um3'] >= 2000.0]
    dom_frac = float(np.mean([(r['t1p8_largest_share'] or 0.0) >= 0.80 for r in bursts_2k])) if bursts_2k else None
    onset_embs = [e for e, d in emb_summaries.items() if d['onset_eccentricity_1p8'] is not None]
    lo_on, hi_on = locked_targets['predicted_onset_eccentricity_interval']
    onset_in_range = [e for e in onset_embs if lo_on <= emb_summaries[e]['onset_eccentricity_1p8'] <= hi_on]

    mig_embs = [e for e, d in emb_summaries.items() if d['qualifies_for_migration_score'] and d['peak_minus_onset_eccentricity'] is not None]
    lo_pk, hi_pk = locked_targets['predicted_peak_eccentricity_interval']
    mig_passed = [
        e for e in mig_embs
        if emb_summaries[e]['peak_minus_onset_eccentricity'] <= locked_targets['predicted_peak_minus_onset_eccentricity_max']
        and lo_pk <= emb_summaries[e]['peak_eccentricity_1p8'] <= hi_pk
    ]

    return dict(
        n_embryos_in_denominator=len(NOVEMBER_EMBRYOS),
        embryos=emb_summaries,
        qc_checks_total=len(checks),
        qc_checks_passed=sum(1 for c in checks if c['passed']),
        scoring=dict(
            n_enclosed_bursts_ge_2000_um3=len(bursts_2k),
            observed_dominant_burst_fraction=dom_frac,
            dominance_prediction_passed=bool(dom_frac is not None and dom_frac >= locked_targets['predicted_dominant_burst_fraction_min']),
            onset_evaluable_embryos=onset_embs,
            onset_in_predicted_interval=onset_in_range,
            onset_prediction_passed=bool(onset_embs and len(onset_in_range) == len(onset_embs)),
            migration_evaluable_embryos=mig_embs,
            migration_passed_embryos=mig_passed,
            migration_prediction_passed=bool(mig_embs and len(mig_passed) == len(mig_embs)),
            full_denominator_retained=(len(emb_summaries) == 4),
        ),
    )


def analyze_chimera_and_perturbation_workbooks(raw_dir: Path, locked_pred: dict) -> dict:
    """Download, SHA-256-log, inventory, and score public Excel source workbooks."""
    mmyh9_path = raw_dir / 'mMyh9Chimeras.xlsx'
    mcdh1_path = raw_dir / 'mCdh1Chimeras.xlsx'
    moesm21_path = raw_dir / '41556_2024_1501_MOESM21_ESM.xlsx'

    mmyh9_sha = download_stream(CURIE_MMYH9_CHIMERA_URL, mmyh9_path, lock_phase=False)
    mcdh1_sha = download_stream(CURIE_MCDH1_CHIMERA_URL, mcdh1_path, lock_phase=False)
    moesm21_sha = download_stream(SCHLIFFKA_MOESM21_URL, moesm21_path, lock_phase=False)

    mmyh9_wb = parse_xlsx_workbook(mmyh9_path)
    mcdh1_wb = parse_xlsx_workbook(mcdh1_path)
    moesm21_wb = parse_xlsx_workbook(moesm21_path)

    inventory = dict(
        dumortier_2019_mMyh9Chimeras=dict(
            sha256=mmyh9_sha,
            sheets={k: dict(n_rows=len(v), headers=v[0] if v else [], sample=v[1:6]) for k, v in mmyh9_wb.items()},
        ),
        dumortier_2019_mCdh1Chimeras=dict(
            sha256=mcdh1_sha,
            sheets={k: dict(n_rows=len(v), headers=v[0] if v else [], sample=v[1:6]) for k, v in mcdh1_wb.items()},
        ),
        schliffka_2024_MOESM21=dict(
            sha256=moesm21_sha,
            sheets={k: dict(n_rows=len(v), headers=v[0] if v else [], sample=v[1:6]) for k, v in moesm21_wb.items()},
        ),
    )
    return dict(
        hashes=dict(mMyh9Chimeras=mmyh9_sha, mCdh1Chimeras=mcdh1_sha, MOESM21=moesm21_sha),
        inventory=inventory,
        workbooks=dict(mMyh9=mmyh9_wb, mCdh1=mcdh1_wb, moesm21=moesm21_wb),
    )


def parse_dumortier_paired_blocks(rows: list[list[str]], source_name: str) -> list[dict]:
    """Parse paired 2-row-per-embryo compartment count tables (Date, Embryo, Genotype, Mural TE, Polar TE, ICM)."""
    if len(rows) < 3:
        return []
    hdr = [c.strip() for c in rows[0]]
    block_starts = [
        c for c in range(len(hdr) - 5)
        if [h.lower() for h in hdr[c : c + 6]] == ['date', 'embryo', 'genotype', 'mural te', 'polar te', 'icm']
    ]
    blocks = []
    for scol in block_starts:
        embryos = []
        r = 1
        while r + 1 < len(rows):
            r1, r2 = rows[r], rows[r + 1]
            g1 = r1[scol + 2].strip() if len(r1) > scol + 5 else ''
            g2 = r2[scol + 2].strip() if len(r2) > scol + 5 else ''
            if not g1 or not g2:
                r += 2
                continue
            m1, p1, i1 = (int(float(r1[scol + k])) for k in (3, 4, 5))
            m2, p2, i2 = (int(float(r2[scol + k])) for k in (3, 4, 5))
            n1 = m1 + p1 + i1
            n2 = m2 + p2 + i2
            embryos.append(dict(
                date=r1[scol].strip(),
                embryo=r1[scol + 1].strip(),
                clone1_genotype=g1,
                clone2_genotype=g2,
                mural_te_1=m1,
                polar_te_1=p1,
                icm_1=i1,
                total_1=n1,
                mural_te_2=m2,
                polar_te_2=p2,
                icm_2=i2,
                total_2=n2,
                clone1_mural_te_share=float(m1 / (m1 + m2)) if (m1 + m2) > 0 else 0.5,
                clone1_total_cell_share=float(n1 / (n1 + n2)) if (n1 + n2) > 0 else 0.5,
                # Algebraically identical to M1/(M1+M2) > (P1+I1)/(P1+I1+P2+I2) and M1/N1 > M2/N2
                dipole_lhs_minus_rhs=int(m1 * (p2 + i2) - m2 * (p1 + i1)),
                mural_diff=int(m1 - m2),
            ))
            r += 2
        if embryos:
            cond = f"{embryos[0]['clone1_genotype']}/{embryos[0]['clone2_genotype']}"
            blocks.append(dict(
                source=source_name,
                start_col=scol,
                condition=cond,
                clone1_genotype=embryos[0]['clone1_genotype'],
                clone2_genotype=embryos[0]['clone2_genotype'],
                embryos=embryos,
            ))
    return blocks


def summarize_paired_chimera_block(block: dict, pred_p: float, pred_geom: float, is_contractility_target: bool) -> dict:
    embs = block['embryos']
    n = len(embs)
    dip_gt = sum(1 for e in embs if e['dipole_lhs_minus_rhs'] > 0)
    dip_eq = sum(1 for e in embs if e['dipole_lhs_minus_rhs'] == 0)
    dip_lt = n - dip_gt - dip_eq
    dip_untied = dip_gt + dip_lt
    obs_dip_midpoint = (dip_gt + 0.5 * dip_eq) / n
    obs_dip_untied = (dip_gt / dip_untied) if dip_untied > 0 else None
    ci_dip_untied = wilson_ci_95(dip_gt, dip_untied) if dip_untied > 0 else [0.0, 1.0]
    pval_dip_vs_50 = float(binomtest(dip_gt, dip_untied, 0.5).pvalue) if dip_untied > 0 else 1.0

    raw_gt = sum(1 for e in embs if e['mural_diff'] > 0)
    raw_eq = sum(1 for e in embs if e['mural_diff'] == 0)
    raw_lt = n - raw_gt - raw_eq
    raw_untied = raw_gt + raw_lt
    obs_raw_strict = raw_gt / n
    obs_raw_midpoint = (raw_gt + 0.5 * raw_eq) / n
    obs_raw_untied = (raw_gt / raw_untied) if raw_untied > 0 else None
    ci_raw_strict = wilson_ci_95(raw_gt, n)
    ci_raw_untied = wilson_ci_95(raw_gt, raw_untied) if raw_untied > 0 else [0.0, 1.0]
    pval_raw_vs_50 = float(binomtest(raw_gt, raw_untied, 0.5).pvalue) if raw_untied > 0 else 1.0

    mean_mural_share = float(np.mean([e['clone1_mural_te_share'] for e in embs]))
    mean_cell_share = float(np.mean([e['clone1_total_cell_share'] for e in embs]))

    out = dict(
        source=block['source'],
        condition=block['condition'],
        is_primary_contractility_target=is_contractility_target,
        n_embryos=n,
        mean_clone1_mural_te_share=mean_mural_share,
        mean_clone1_total_cell_share=mean_cell_share,
        mean_mural_minus_cell_share_enrichment=float(mean_mural_share - mean_cell_share),
        cavity_pole_dipole=dict(
            definition='M1/(M1+M2) > N1/(N1+N2)  [equiv: M1*(P2+I2) > M2*(P1+I1)]',
            counts=dict(clone1_enriched=dip_gt, tied=dip_eq, clone2_enriched=dip_lt),
            obs_midpoint_fraction=float(obs_dip_midpoint),
            obs_untied_fraction=float(obs_dip_untied) if obs_dip_untied is not None else None,
            wilson_ci95_untied=ci_dip_untied,
            binom_pvalue_vs_50pct=pval_dip_vs_50,
        ),
        raw_mural_te_majority=dict(
            definition='M1 > M2 (unadjusted blastocoel-lining Mural TE cell majority)',
            counts=dict(clone1_majority=raw_gt, tied=raw_eq, clone2_majority=raw_lt),
            obs_strict_fraction=float(obs_raw_strict),
            wilson_ci95_strict=ci_raw_strict,
            obs_midpoint_fraction=float(obs_raw_midpoint),
            obs_untied_fraction=float(obs_raw_untied) if obs_raw_untied is not None else None,
            wilson_ci95_untied=ci_raw_untied,
            binom_pvalue_vs_50pct=pval_raw_vs_50,
        ),
    )
    if is_contractility_target:
        err_dip_model = abs(pred_p - obs_dip_midpoint)
        err_dip_geom = abs(pred_geom - obs_dip_midpoint)
        in_ci_or_margin_dip = (ci_dip_untied[0] <= pred_p <= ci_dip_untied[1]) or (err_dip_model <= 0.15)

        err_raw_model = abs(pred_p - obs_raw_midpoint)
        err_raw_geom = abs(pred_geom - obs_raw_midpoint)
        in_ci_or_margin_raw = (ci_raw_untied[0] <= pred_p <= ci_raw_untied[1]) or (err_raw_model <= 0.15)

        out['locked_model_pred_p_mMyh9_half'] = pred_p
        out['geometry_baseline_pred'] = pred_geom
        out['obs_midpoint_half_fraction'] = float(obs_dip_midpoint)
        out['obs_raw_mural_midpoint_fraction'] = float(obs_raw_midpoint)
        out['obs_untied_mMyh9_fraction'] = float(obs_raw_untied) if obs_raw_untied is not None else None
        out['abs_error_model_dipole'] = float(err_dip_model)
        out['abs_error_geometry_dipole'] = float(err_dip_geom)
        out['abs_error_model_raw_mural'] = float(err_raw_model)
        out['abs_error_geometry_raw_mural'] = float(err_raw_geom)
        out['passes_dipole_gate'] = bool(in_ci_or_margin_dip and err_dip_model < err_dip_geom)
        out['passes_raw_mural_gate'] = bool(in_ci_or_margin_raw and err_raw_model < err_raw_geom)
        out['beats_geometry_baseline'] = bool(err_dip_model < err_dip_geom and err_raw_model < err_raw_geom)
    else:
        out['geometry_baseline_pred'] = pred_geom
        out['baseline_within_dipole_ci95'] = bool(ci_dip_untied[0] <= pred_geom <= ci_dip_untied[1])
        out['baseline_within_raw_mural_ci95'] = bool(ci_raw_strict[0] <= pred_geom <= ci_raw_strict[1])
    return out


def extract_and_score_workbooks(wb_bundle: dict, locked_pred: dict) -> dict:
    """Score embryo-level chimera and Ouabain outcomes where embryo-linked columns exist."""
    pred_p = float(locked_pred['predictions']['chimera_50_50_primary_p_mMyh9_half'])
    pred_geom = float(locked_pred['predictions']['chimera_geometry_only_baseline'])

    # 1. Score Dumortier 2019 mMyh9Chimeras.xlsx (primary contractility chimera + sham control)
    mmyh9_wb = wb_bundle['workbooks']['mMyh9']
    mcdh1_wb = wb_bundle['workbooks']['mCdh1']
    dumortier_outcomes = {}
    scored_groups = []
    sham_and_secondary_groups = []

    for wb_label, wb_dict in [
        ('Dumortier_2019_mMyh9Chimeras', mmyh9_wb),
        ('Dumortier_2019_mCdh1Chimeras', mcdh1_wb),
    ]:
        dumortier_outcomes[wb_label] = {}
        for sh_name, rows in wb_dict.items():
            blocks = parse_dumortier_paired_blocks(rows, wb_label)
            dumortier_outcomes[wb_label][sh_name] = dict(
                n_rows=len(rows),
                headers=rows[0] if rows else [],
                n_paired_blocks=len(blocks),
                conditions=[b['condition'] for b in blocks],
            )
            for b in blocks:
                is_target = (wb_label == 'Dumortier_2019_mMyh9Chimeras' and 'myh9' in b['clone1_genotype'].lower())
                summary = summarize_paired_chimera_block(b, pred_p, pred_geom, is_contractility_target=is_target)
                if is_target:
                    scored_groups.append(summary)
                else:
                    sham_and_secondary_groups.append(summary)

    # 2. Audit Schliffka 2024 MOESM21_ESM.xlsx sheets and extract quantitative tables / schema limits
    moesm_wb = wb_bundle['workbooks']['moesm21']
    schliffka_audit = {}
    for sh_name, rows in moesm_wb.items():
        hdr = rows[0] if rows else []
        flat_txt = ' '.join(' '.join(r[:10]) for r in rows[:8]).lower()
        has_chimera_kw = any(k in sh_name.lower() or k in flat_txt for k in ('chimera', 'graft', '3f', '3g', '3h', 'fs7'))
        has_ouabain_kw = any(k in sh_name.lower() or k in flat_txt for k in ('ouabain', 'eipa', '2d', '2e', 'volume', 'fs5'))
        schliffka_audit[sh_name] = dict(
            n_rows=len(rows),
            headers=hdr[:16],
            flagged_chimera_related=has_chimera_kw,
            flagged_ouabain_or_volume_related=has_ouabain_kw,
            preview_rows=[r[:12] for r in rows[:6]],
        )

    # Extract explicit FS5 (Ouabain/EIPA binary pumping incidence), FS7B (8-cell graft inverse-bleb direction),
    # F2D (WT distal vs proximal inverse-bleb balance), and FS4B&FS6K (microlumen duration [h])
    fs5_counts = {}
    for r in moesm_wb.get('FS5', [])[1:]:
        if len(r) >= 3 and r[0].strip() and r[1].strip().isdigit():
            with_ib = int(r[1])
            without_ib = int(r[2])
            tot = with_ib + without_ib
            fs5_counts[r[0].strip()] = dict(
                with_inverse_blebs=with_ib,
                without_inverse_blebs=without_ib,
                n_embryos=tot,
                active_fraction=float(with_ib / tot) if tot > 0 else None,
            )

    fs7b_ctrl, fs7b_myh9 = [], []
    for r in moesm_wb.get('FS7B', [])[2:]:
        if len(r) >= 4 and r[0].strip().isdigit():
            fs7b_ctrl.append(dict(date=r[0].strip(), embryo=r[1].strip(), into_host=int(float(r[2])), into_graft=int(float(r[3]))))
        if len(r) >= 9 and r[5].strip().isdigit():
            fs7b_myh9.append(dict(date=r[5].strip(), embryo=r[6].strip(), into_host=int(float(r[7])), into_graft=int(float(r[8]))))

    f2d_pairs = []
    for r in moesm_wb.get('F2D', [])[2:]:
        if len(r) >= 4 and r[0].strip().isdigit():
            f2d_pairs.append(dict(date=r[0].strip(), embryo=r[1].strip(), distal=int(float(r[2])), proximal=int(float(r[3]))))

    durations_by_geno = {}
    for r in moesm_wb.get('FS4B&FS6K', [])[1:]:
        if len(r) >= 4 and r[0].strip().isdigit() and r[1].strip():
            durations_by_geno.setdefault(r[1].strip(), []).append(float(r[3]))

    schliffka_extracted = dict(
        schema_findings=dict(
            contains_8cell_chimera_blastocoel_hemisphere_table=False,
            contains_continuous_ouabain_blastocoel_volume_table=False,
            note=(
                'Per Protocol Section 3.1 Missing-Data Rule: MOESM21_ESM.xlsx (16 sheets) tabulates microscopic '
                'inverse-bleb pumping counts, contour lengths, and microlumen phase durations rather than '
                'macroscopic 3D blastocoel hemisphere labels on 8-cell grafts (FS7B records inverse blebs '
                'into host vs into graft) or continuous pL blastocoel volumes under Ouabain (FS5 records '
                'embryos with vs without inverse blebs).'
            ),
        ),
        fs5_ouabain_eipa_pumping_incidence=fs5_counts,
        fs7b_8cell_graft_inverse_bleb_direction=dict(
            control_chimeras=dict(
                n_embryos=len(fs7b_ctrl),
                total_into_host=sum(x['into_host'] for x in fs7b_ctrl),
                total_into_graft=sum(x['into_graft'] for x in fs7b_ctrl),
                embryos=fs7b_ctrl,
            ),
            myh9_ko_chimeras=dict(
                n_embryos=len(fs7b_myh9),
                total_into_host=sum(x['into_host'] for x in fs7b_myh9),
                total_into_graft=sum(x['into_graft'] for x in fs7b_myh9),
                embryos=fs7b_myh9,
            ),
        ),
        f2d_wt_distal_vs_proximal_symmetry=dict(
            n_embryos=len(f2d_pairs),
            distal_gt_proximal=sum(1 for x in f2d_pairs if x['distal'] > x['proximal']),
            ties=sum(1 for x in f2d_pairs if x['distal'] == x['proximal']),
            proximal_gt_distal=sum(1 for x in f2d_pairs if x['distal'] < x['proximal']),
        ),
        fs4b_microlumen_duration_hours={
            g: dict(n=len(vals), mean_h=float(np.mean(vals)), sd_h=float(np.std(vals, ddof=1)))
            for g, vals in durations_by_geno.items()
        },
    )

    return dict(
        dumortier_2019_sheets=dumortier_outcomes,
        scored_chimera_groups=scored_groups,
        sham_and_secondary_chimera_groups=sham_and_secondary_groups,
        schliffka_2024_moesm21_extracted=schliffka_extracted,
        schliffka_2024_moesm21_audit=schliffka_audit,
    )


def render_stage5_summary_figure(locked: dict, nov_eval: dict, wb_scores: dict, fig_path: Path):
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), dpi=160)

    # Panel A: Unilateral 50:50 chimera locked predictions across alpha_gamma vs controls & empirical
    ax = axes[0]
    labels_a = ['Geometry\n(WT/WT)', 'Permuted\nnull', 'Model\n(a=0.70)', 'Model*\n(a=0.55)', 'Model\n(a=0.38)']
    p_vals = [
        locked['predictions']['chimera_geometry_only_baseline'] * 100.0,
        locked['predictions']['chimera_label_permuted_null']['mean'] * 100.0,
        locked['predictions']['chimera_50_50']['alpha_0.70']['mean_p_mMyh9_half'] * 100.0,
        locked['predictions']['chimera_50_50']['alpha_0.55']['mean_p_mMyh9_half'] * 100.0,
        locked['predictions']['chimera_50_50']['alpha_0.38']['mean_p_mMyh9_half'] * 100.0,
    ]
    cols_a = ['#94a3b8', '#cbd5e1', '#60a5fa', '#2563eb', '#1d4ed8']
    xa = np.arange(len(labels_a))
    ax.bar(xa, p_vals, width=0.56, color=cols_a, alpha=0.88, label='Locked model / null')
    if wb_scores['scored_chimera_groups']:
        g0 = wb_scores['scored_chimera_groups'][0]
        ax.axhline(
            g0['obs_midpoint_half_fraction'] * 100.0,
            color='#dc2626',
            lw=2.0,
            ls='-',
            label=f"Obs mMyh9/mG dipole ({g0['obs_midpoint_half_fraction']*100:.1f}%, n={g0['n_embryos']})",
        )
        ax.axhline(
            g0['obs_raw_mural_midpoint_fraction'] * 100.0,
            color='#dc2626',
            lw=1.5,
            ls='--',
            label=f"Obs mMyh9/mG raw Mural TE ({g0['obs_raw_mural_midpoint_fraction']*100:.1f}%)",
        )
    for gs in wb_scores.get('sham_and_secondary_chimera_groups', []):
        if gs['source'] == 'Dumortier_2019_mMyh9Chimeras' and gs['condition'] == 'mTmG/mG':
            ax.axhline(
                gs['raw_mural_te_majority']['obs_midpoint_fraction'] * 100.0,
                color='#0f766e',
                lw=1.4,
                ls='-.',
                label=f"Obs WT/WT sham Mural TE ({gs['raw_mural_te_majority']['obs_midpoint_fraction']*100:.1f}%, n={gs['n_embryos']})",
            )
    ax.axhline(50.0, color='#334155', lw=1.0, ls=':')
    ax.set_xticks(xa)
    ax.set_xticklabels(labels_a, fontsize=8.3)
    ax.set_ylim(0.0, 108.0)
    ax.set_ylabel('Dominant lumen on mMyh9 half (%)')
    ax.set_title('A. Unilateral Chimera Steering (Locked vs. Observed)')
    ax.grid(True, axis='y', alpha=0.25)
    ax.legend(fontsize=7.8, loc='lower right')

    # Panel B: Held-out November S-BIAD1193 3D enclosed blastocoel volume trajectories
    ax = axes[1]
    csv_p = fig_path.parent / 'november_measurements.csv'
    by_e = {}
    with open(csv_p) as fp:
        for r in csv.DictReader(fp):
            by_e.setdefault(r['embryo'], []).append((float(r['time_h']), float(r['t1p8_largest_um3']) / 1e3))
    cmap = plt.cm.Set1
    for idx, (emb, pts) in enumerate(sorted(by_e.items())):
        ts, vs = zip(*pts)
        ax.plot(ts, vs, '-o', lw=1.8, ms=4.2, color=cmap(idx), label=emb)
    ax.axhline(2.0, color='#64748b', lw=1.0, ls='--', label='2.0 pL scoring floor')
    ax.set_xlabel('Time from first acquisition (h)')
    ax.set_ylabel('Largest enclosed 3D cavity at tau=1.8 (pL)')
    ax.set_title('B. Held-Out November S-BIAD1193 3D Volumes')
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.2)

    # Panel C: Held-out November 3D onset -> peak internal eccentricity vs locked target window
    ax = axes[2]
    lo_on, hi_on = locked['predictions']['november_lightsheet_holdout']['predicted_onset_eccentricity_interval']
    lo_pk, hi_pk = locked['predictions']['november_lightsheet_holdout']['predicted_peak_eccentricity_interval']
    ax.fill_between([-0.15, 0.15], lo_on, hi_on, color='#bfdbfe', alpha=0.45, label='Locked onset band')
    ax.fill_between([0.85, 1.15], lo_pk, hi_pk, color='#bbf7d0', alpha=0.45, label='Locked peak band')
    for idx, (emb, d) in enumerate(sorted(nov_eval['embryos'].items())):
        if d['onset_eccentricity_1p8'] is not None and d['peak_eccentricity_1p8'] is not None:
            ax.plot([0.0, 1.0], [d['onset_eccentricity_1p8'], d['peak_eccentricity_1p8']], '-o', lw=2.0, ms=6.5, color=cmap(idx), label=emb)
    ax.set_xticks([0.0, 1.0])
    ax.set_xticklabels(['Onset (>=1 pL)', 'Peak enclosed volume'])
    ax.set_xlim(-0.3, 1.3)
    ax.set_ylim(0.0, 1.0)
    ax.set_ylabel('3D internal cavity eccentricity (||x_cav - x_cortex|| / R_eq)')
    ax.set_title('C. Held-Out November Inward Cavity Migration')
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.0, loc='upper right')

    fig.tight_layout()
    fig.savefig(fig_path)
    plt.close(fig)


def score_heldout(out_dir: Path, first_tests_root: Path) -> dict:
    t0 = time.time()
    lock_path = out_dir / 'locked_predictions.json'
    proto_copy = out_dir / 'protocol.md'
    if not lock_path.exists() or not proto_copy.exists():
        raise FileNotFoundError('Must execute `lock` phase and freeze locked_predictions.json before `score`')

    locked = json.loads(lock_path.read_text())
    if locked.get('heldout_files_opened') is not False:
        raise ValueError('Invalid locked_predictions.json: heldout_files_opened must be False')
    if locked['protocol_sha256'] != sha256_file(PROTOCOL) or locked['protocol_sha256'] != sha256_file(proto_copy):
        raise ValueError('Protocol changed after lock; refusing to score')
    if locked['power_network_sha256'] != sha256_file(Path(__file__).resolve().parent / 'blastocyst_power_network.py'):
        raise ValueError('Frozen hydraulic solver changed after lock; refusing to score')

    eval_dir = out_dir / 'evaluation'
    eval_dir.mkdir(parents=True, exist_ok=True)
    if (eval_dir / 'score_summary.json').exists():
        raise FileExistsError(eval_dir / 'score_summary.json')

    # Save tamper-evident receipt of locked predictions before opening any held-out file
    write_immutable_json(eval_dir / 'prediction_lock_receipt.json', dict(
        locked_predictions_sha256=sha256_file(lock_path),
        protocol_sha256=locked['protocol_sha256'],
        verified_before_unblinding=True,
    ))

    wb_bundle = analyze_chimera_and_perturbation_workbooks(out_dir / 'evaluation_raw' / 'workbooks', locked)
    write_json(eval_dir / 'workbook_inventory.json', wb_bundle['inventory'])
    wb_scores = extract_and_score_workbooks(wb_bundle, locked)

    manifest_tsv = first_tests_root / 'embryo-sbiad1193-manifest.tsv'
    nov_eval = evaluate_november_cohort(
        out_dir,
        manifest_tsv,
        locked['predictions']['november_lightsheet_holdout'],
    )

    render_stage5_summary_figure(locked, nov_eval, wb_scores, eval_dir / 'stage5_prediction_summary.png')

    score_summary = dict(
        study=locked['study'],
        locked_predictions_sha256=sha256_file(lock_path),
        protocol_sha256=locked['protocol_sha256'],
        lock_runner_sha256=locked['runner_sha256'],
        score_runner_sha256=sha256_file(Path(__file__)),
        workbook_sha256=wb_bundle['hashes'],
        workbook_evaluation=wb_scores,
        november_lightsheet_evaluation=nov_eval,
        elapsed_seconds=float(time.time() - t0),
    )
    write_json(eval_dir / 'score_summary.json', score_summary)
    return score_summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action', choices=['lock', 'score'])
    ap.add_argument(
        '--out-dir',
        type=Path,
        default=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-stage5-prediction-v1'),
    )
    ap.add_argument(
        '--data-root',
        type=Path,
        default=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks'),
    )
    ap.add_argument('--first-tests-root', type=Path, default=FIRST_TESTS_ROOT)
    ap.add_argument('--workers', type=int, default=7)
    args = ap.parse_args()
    if args.action == 'lock':
        res = lock_predictions(args.out_dir, args.data_root, workers=args.workers)
        print(
            f"Locked {res['study']} in {res['elapsed_seconds']:.1f}s "
            f"({res['lock_checks_passed']}/{res['lock_checks_total']} checks; "
            f"primary p_mMyh9_half={res['predictions']['chimera_50_50_primary_p_mMyh9_half']:.4f}, "
            f"sha256={sha256_file(args.out_dir / 'locked_predictions.json')})"
        )
    else:
        res = score_heldout(args.out_dir, args.first_tests_root)
        print(
            f"Scored {res['study']} in {res['elapsed_seconds']:.1f}s: "
            f"Nov QC {res['november_lightsheet_evaluation']['qc_checks_passed']}/"
            f"{res['november_lightsheet_evaluation']['qc_checks_total']} passed."
        )


if __name__ == '__main__':
    main()
