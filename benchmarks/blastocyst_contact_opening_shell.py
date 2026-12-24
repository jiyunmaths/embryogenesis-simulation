"""Contact opening and a pressure limit on the 64-cell power network.

Claude session, 2 December 2026.  Protocol: docs/blastocyst_contact_opening_shell_protocol.md
(the DRAFT copy until registration).  This runner imports the unchanged
``benchmarks.blastocyst_power_network`` and ``benchmarks.blastocyst_resolved_conductance_noise``
and never edits them.

Subcommands
-----------
register         pin protocol, code and inputs; writes registration.json.  Runs no dynamics.
run              requires a matching registration.json; runs arms A and B once and scores G1-G9.
reduction-gate   build check only: with opening and stall switched off, reproduce one known v3 row.
time-control     build check only: time condition A0 on one history; prints no outcome.

Model
-----
Pocket i has port conductance g_i = min(G_slit * u_i**m, G_PORT), u_i = v_i / VSTAR.  Vertex
pressures pi solve (L_pj + diag(B^T g)) pi = B^T (g * p), and the flux out of pocket i is
g_i (p_i - (B pi)_i).  With every g_i = G_PORT this equals the K_eff of the published sealed
backbone.  The pump is J_PUMP * area * gate * phi with phi = 1 - (p_i + P_sh) / P_stall,
P_sh = kappa * max(0, W / W0 - 1) and kappa = P_stall / (R_inf - 1).  The one-way pump clips
phi at zero; the two-way pump does not.
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import lu_factor, lu_solve

from benchmarks import blastocyst_power_network as pn
from benchmarks import blastocyst_resolved_conductance_noise as rc
from benchmarks.blastocyst_hydraulics import VSTAR

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / 'docs/blastocyst_contact_opening_shell_protocol.md'
STUDY = 'blastocyst-contact-opening-shell-v1'
BENCH_ROOT = rc.BENCH_ROOT
PREVIOUS_SUMMARY = BENCH_ROOT / rc.STUDY / 'summary.json'

HORIZON = 720.0
READ_TIMES = (36.0, 360.0, 720.0)
DT_SAMPLE = 0.2
P_STALL = 8.0
N_SEEDS = 16
SEED_BASE = 20261203
SIGMA = 1e-2
HISTORIES = rc.HISTORIES

CLOCKS = {
    'coarse': ('BDF', 1e-6, 1e-8),
    'fine': ('BDF', 1e-8, 1e-10),
    'lsoda': ('LSODA', 1e-9, 1e-11),
}


def cond(m, slit, r_inf, two_way=False, pj_scale=1.0, p_stall=P_STALL) -> dict:
    return dict(m=float(m), slit=float(slit), r_inf=r_inf, two_way=bool(two_way),
                pj_scale=float(pj_scale), p_stall=float(p_stall))


CONDITIONS = {
    'A0': cond(0.0, rc.S_WIDE, 16),                      # control: ports fixed at the slit value
    'A1': cond(2.11, rc.S_WIDE, 16),                     # primary
    'A2': cond(2.11, rc.S_WIDE, 64),
    'A3': cond(3.0, rc.S_WIDE, 16),
    'A4': cond(3.0, rc.S_WIDE, 64),                      # best case
    'A5': cond(0.70, rc.S_WIDE, 16),
    'A6': cond(2.11, rc.S_NARROW, 16),
    'A7': cond(2.11, rc.S_WIDE, 4),
    'A8': cond(2.11, rc.S_WIDE, 16, two_way=True),
    'A9': cond(3.0, rc.S_WIDE, 64, pj_scale=rc.S_WIDE),  # control: backbone also at slit scale
}
ENSEMBLE_CONDITIONS = ('A4', 'A8')
# Opening and stall switched off: the published sealed backbone.
REDUCTION = cond(0.0, 1.0, None, p_stall=np.inf)

FORECASTS = {'G1': 0.90, 'G2': 0.85, 'G3': 0.65, 'G4': 0.45, 'G5': 0.55,
             'G6': 0.70, 'G7': 0.85, 'G8': 0.75, 'G9': 0.60}


# ----------------------------------------------------------------------------- model
def noise_volumes(n_p: int, history_index: int, seed: int, sigma: float = SIGMA) -> np.ndarray:
    """Independent Gaussian relative volume noise, renormalized to the original total water."""
    rng = np.random.default_rng(SEED_BASE + 1000 * history_index + seed)
    v = 1.0 + sigma * rng.standard_normal(n_p)
    if np.any(v <= 0.0):
        raise ValueError('noise produced a non-positive volume')
    return n_p * VSTAR * v / v.sum()


def port_conductance(v: np.ndarray, c: dict):
    """g_i = min(G_slit * u**m, G_PORT) and dg/dv."""
    ratio = v / VSTAR
    u = np.maximum(ratio, 1e-4)
    g0 = c['slit'] * pn.G_PORT
    if c['m'] == 0.0:
        return np.full(len(v), min(g0, pn.G_PORT)), np.zeros(len(v))
    raw = g0 * u ** c['m']
    g = np.minimum(raw, pn.G_PORT)
    dg = np.where((raw < pn.G_PORT) & (ratio > 1e-4), g0 * c['m'] * u ** (c['m'] - 1.0) / VSTAR, 0.0)
    return g, dg


def port_flux(b_pv: np.ndarray, l_pj: np.ndarray, g: np.ndarray, press: np.ndarray):
    """Flux out of each pocket, vertex pressures and the factorized vertex matrix."""
    a_v = l_pj.copy()
    a_v[np.diag_indices(len(a_v))] += b_pv.T @ g
    lu = lu_factor(a_v)
    pi = lu_solve(lu, b_pv.T @ (g * press))
    return g * (press - b_pv @ pi), pi, lu


def pump_terms(v: np.ndarray, press, dpress, pump_f, dpump_dv, c: dict, w0: float):
    """Pump flux and its Jacobian pieces: diagonal part and the shell (rank-one) column factor."""
    base = pn.J_PUMP * pump_f
    if not np.isfinite(c['p_stall']):
        return base, pn.J_PUMP * dpump_dv, np.zeros(len(v))
    kappa = c['p_stall'] / (c['r_inf'] - 1.0)
    w = float(v.sum())
    over = w > w0
    p_sh = kappa * (w / w0 - 1.0) if over else 0.0
    phi = 1.0 - (press + p_sh) / c['p_stall']
    active = np.ones(len(v), bool) if c['two_way'] else phi > 0.0
    q = np.where(active, base * phi, 0.0)
    diag = np.where(active, pn.J_PUMP * dpump_dv * phi - base * dpress / c['p_stall'], 0.0)
    shell = np.where(active, -base * (kappa / w0 if over else 0.0) / c['p_stall'], 0.0)
    return q, diag, shell


def make_system(b_pv: np.ndarray, l_pj: np.ndarray, gamma_p: np.ndarray, c: dict, w0: float):
    """rhs and jac for y = [pocket volumes, cumulative net pumped water]."""
    n_p = b_pv.shape[0]
    l_use = c['pj_scale'] * l_pj

    def rhs(t, y):
        v = y[:n_p]
        press, dpress, pump_f, dpump_dv = pn.pv_laws(v, gamma_p)
        g, _ = port_conductance(v, c)
        q_out, _, _ = port_flux(b_pv, l_use, g, press)
        q_pump, _, _ = pump_terms(v, press, dpress, pump_f, dpump_dv, c, w0)
        return np.r_[q_pump - q_out, float(q_pump.sum())]

    def jac(t, y):
        v = y[:n_p]
        press, dpress, pump_f, dpump_dv = pn.pv_laws(v, gamma_p)
        g, dg = port_conductance(v, c)
        _, pi, lu = port_flux(b_pv, l_use, g, press)
        # d q_out / d p = K = diag(g) - diag(g) B A^-1 B^T diag(g)
        k = -(g[:, None] * (b_pv @ lu_solve(lu, b_pv.T * g[None, :])))
        k[np.diag_indices(n_p)] += g
        j_out = k * dpress[None, :]
        if np.any(dg != 0.0):
            # d q_out / d g_j = delta_ij (p_i - (B pi)_i) - g_i (B A^-1 D)_ij, D[v, j] = B[j, v] (p_j - pi_v)
            d = (b_pv * (press[:, None] - pi[None, :])).T
            dq_dg = -(g[:, None] * (b_pv @ lu_solve(lu, d)))
            dq_dg[np.diag_indices(n_p)] += press - b_pv @ pi
            j_out += dq_dg * dg[None, :]
        _, diag, shell = pump_terms(v, press, dpress, pump_f, dpump_dv, c, w0)
        j_pump = np.repeat(shell[:, None], n_p, axis=1)
        j_pump[np.diag_indices(n_p)] += diag
        j = np.zeros((n_p + 1, n_p + 1))
        j[:n_p, :n_p] = j_pump - j_out
        j[n_p, :n_p] = j_pump.sum(axis=0)
        return j

    return rhs, jac


def solve(b_pv, l_pj, gamma_p, c: dict, v_init: np.ndarray, clock: str, horizon: float = HORIZON) -> dict:
    """Integrate and return the sampled trajectory with the water budget."""
    method, rtol, atol = CLOCKS[clock]
    n_p = len(v_init)
    w0 = float(v_init.sum())
    rhs, jac = make_system(b_pv, l_pj, gamma_p, c, w0)
    times = np.round(np.arange(0.0, horizon + 1e-12, DT_SAMPLE), 10)
    t0 = time.time()
    sol = solve_ivp(rhs, (0.0, horizon), np.r_[v_init, 0.0], method=method, rtol=rtol, atol=atol,
                    t_eval=times, jac=jac)
    if not sol.success:
        raise RuntimeError(f'{clock} failed: {sol.message}')
    vols = sol.y[:n_p].T
    totals = vols.sum(axis=1)
    return dict(times=times, vols=vols, totals=totals,
                water_budget_error=float(np.max(np.abs(totals - totals[0] - sol.y[n_p])) / totals[0]),
                nfev=int(sol.nfev), njev=int(sol.njev), seconds=time.time() - t0)


# ----------------------------------------------------------------------------- measures
def read_at(traj: dict, t_read: float, geo: dict, v_init: np.ndarray, c: dict, dom_from) -> dict:
    """Outcomes at one read time."""
    k = int(np.argmin(np.abs(traj['times'] - t_read)))
    v = traj['vols'][k]
    order = np.argsort(-v)
    w = int(order[0])
    total = float(v.sum())
    g, _ = port_conductance(v, c)
    return dict(
        winner=w,
        largest_share=float(v[w] / total),
        second_share=float(v[order[1]] / total),
        dominant=bool(dom_from is not None and dom_from <= t_read),
        total_water_ratio=float(total / traj['totals'][0]),
        open_pockets=int(np.sum(v > 0.05 * VSTAR)),
        water_outside_winner_over_start=float((total - v[w]) / traj['totals'][0]),
        winner_eccentricity=float(geo['ecc'][w]),
        winner_buried=bool(geo['buried'][w]),
        winner_rank_initial_volume=rc.rank_of(v_init, w),
        winner_port_over_g_port=float(g[w] / pn.G_PORT),
    )


def measure(traj: dict, geo: dict, v_init: np.ndarray, c: dict) -> dict:
    shares = traj['vols'] / traj['totals'][:, None]
    dom = rc.dominance_time(traj['times'], shares, traj['totals'])
    reads = {f'T={t:g}': read_at(traj, t, geo, v_init, c, dom) for t in READ_TIMES if t <= traj['times'][-1] + 1e-9}
    return dict(dominance_from=dom, reads=reads,
                max_total_water_ratio=float(traj['totals'].max() / traj['totals'][0]),
                min_volume_over_vstar=float(traj['vols'].min() / VSTAR),
                water_budget_error=traj['water_budget_error'],
                nfev=traj['nfev'], njev=traj['njev'], seconds=traj['seconds'])


def final(row: dict) -> dict:
    return row['reads'][f'T={READ_TIMES[-1]:g}']


def paired(emb: dict, geo: dict, gamma_p, c: dict, v_init: np.ndarray, lsoda: bool = False) -> dict:
    """Coarse and fine clocks (plus optional LSODA) with the numerical gates, applied at T = 720."""
    run = lambda clock: measure(solve(emb['B_pv'], emb['L_pj'], gamma_p, c, v_init, clock), geo, v_init, c)
    lo, hi = run('coarse'), run('fine')
    f_lo, f_hi = final(lo), final(hi)
    close_race = (f_hi['largest_share'] - f_hi['second_share']) < 0.01
    same = f_lo['winner'] == f_hi['winner']
    gates = dict(
        budget=max(lo['water_budget_error'], hi['water_budget_error']) < 1e-7,
        share=abs(f_lo['largest_share'] - f_hi['largest_share']) < 0.005,
        winner=bool(same or close_race),
    )
    out = dict(primary=hi, check=lo, gates=gates, winner_unresolved=bool(close_race and not same),
               dominance_call_agrees=(lo['dominance_from'] is None) == (hi['dominance_from'] is None))
    if lsoda:
        ls = run('lsoda')
        f_ls = final(ls)
        out['lsoda'] = ls
        gates['lsoda'] = bool((f_ls['winner'] == f_hi['winner'] or close_race)
                              and abs(f_ls['largest_share'] - f_hi['largest_share']) < 0.005
                              and ls['water_budget_error'] < 1e-7)
    out['qualified'] = bool(all(gates.values()))
    return out


def construction_check(row: dict, c: dict) -> dict:
    """The shell law's built-in bound: water never exceeds R_inf, and reaches 0.75 R_inf when R_inf <= 16."""
    hi = row['primary']
    bounded = hi['max_total_water_ratio'] <= c['r_inf'] * (1.0 + 1e-6)
    reached = final(hi)['total_water_ratio'] >= 0.75 * c['r_inf'] if c['r_inf'] <= 16 else None
    return dict(bounded=bool(bounded), reached=reached)


# ----------------------------------------------------------------------------- workers
def _load(tag: str):
    emb = pn.reconstruct_power_embryo(rc.checkpoint_paths()[tag])
    ecc = np.linalg.norm(emb['positions'] - emb['center0'], axis=1) / emb['r_env']
    geo = dict(ecc=ecc, buried=~np.asarray(emb['exposed'], bool))
    return emb, geo


def work_a(tag: str) -> dict:
    """Arm A: the ten conditions on one history."""
    emb, geo = _load(tag)
    gam = rc.tension(emb, 'uniform')
    v0 = rc.area_seed_volumes(emb, +1)
    rows = {}
    for label, c in CONDITIONS.items():
        r = paired(emb, geo, gam, c, v0, lsoda=tag.startswith('h1307'))
        r['construction'] = construction_check(r, c)
        rows[label] = r
    return dict(tag=tag, n_contacts=int(emb['n_contacts']), median_ecc_all=float(np.median(geo['ecc'])),
                median_ecc_buried=float(np.median(geo['ecc'][geo['buried']])), rows=rows)


def work_b(args) -> dict:
    """Arm B: one ensemble (16 noise seeds) for one history and one condition."""
    tag, hidx, label = args
    emb, geo = _load(tag)
    gam = rc.tension(emb, 'uniform')
    rows = [dict(seed=seed, **paired(emb, geo, gam, CONDITIONS[label], noise_volumes(emb['n_contacts'], hidx, seed)))
            for seed in range(N_SEEDS)]
    return dict(tag=tag, condition=label, rows=rows)


# ----------------------------------------------------------------------------- scoring
def _cond_summary(a: dict, label: str) -> dict:
    rows = [a[t]['rows'][label] for t in HISTORIES]
    fin = [final(r['primary']) for r in rows]
    return dict(ok=all(r['qualified'] for r in rows),
                n_dominant=sum(f['dominant'] for f in fin),
                max_share=max(f['largest_share'] for f in fin),
                open_pockets=[f['open_pockets'] for f in fin])


def _ensemble_summary(rows: list) -> dict:
    fin = [final(r['primary']) for r in rows]
    return dict(ok=all(r['qualified'] for r in rows),
                frac_dominant=float(np.mean([f['dominant'] for f in fin])),
                distinct=len({f['winner'] for f in fin}),
                median_ecc=float(np.median([f['winner_eccentricity'] for f in fin])),
                frac_top3=float(np.mean([f['winner_rank_initial_volume'] <= 3 for f in fin])),
                frac_buried=float(np.mean([f['winner_buried'] for f in fin])))


def score(a: dict, b: dict) -> dict:
    """Hit/miss/void for G1-G9.  ``b`` maps (tag, condition) -> ensemble rows."""
    out = {}

    def put(key, hit, ok, detail):
        out[key] = dict(probability=FORECASTS[key], outcome=None if not ok else bool(hit), detail=detail)

    s = {label: _cond_summary(a, label) for label in CONDITIONS}
    put('G1', s['A0']['n_dominant'] == 0 and s['A0']['max_share'] < 0.02, s['A0']['ok'], s['A0'])
    put('G2', s['A1']['n_dominant'] <= 1, s['A1']['ok'], s['A1'])
    g3 = ('A2', 'A3', 'A5', 'A6', 'A7')
    put('G3', all(s[k]['n_dominant'] <= 1 for k in g3), all(s[k]['ok'] for k in g3),
        {k: s[k]['n_dominant'] for k in g3})
    put('G4', s['A4']['n_dominant'] >= 4, s['A4']['ok'], s['A4'])
    put('G5', sum(n >= 20 for n in s['A4']['open_pockets']) >= 5, s['A4']['ok'], s['A4']['open_pockets'])
    put('G6', s['A8']['n_dominant'] <= 1, s['A8']['ok'], s['A8'])
    put('G7', s['A9']['n_dominant'] == 0, s['A9']['ok'], s['A9'])

    ens = {label: {t: _ensemble_summary(b[(t, label)]) for t in HISTORIES} for label in ENSEMBLE_CONDITIONS}
    e4 = ens['A4']
    ok4 = all(e['ok'] for e in e4.values()) and sum(e['frac_dominant'] >= 0.5 for e in e4.values()) >= 5
    put('G8', float(np.median([e['distinct'] for e in e4.values()])) >= 8, ok4, {t: e['distinct'] for t, e in e4.items()})
    put('G9', sum(a[t]['median_ecc_all'] - e4[t]['median_ecc'] >= 0.05 for t in HISTORIES) >= 5, ok4,
        {t: [e4[t]['median_ecc'], a[t]['median_ecc_all']] for t in HISTORIES})

    scored = [(v['probability'], v['outcome']) for v in out.values() if v['outcome'] is not None]
    brier = float(np.mean([(p - float(o)) ** 2 for p, o in scored])) if scored else None
    return dict(forecasts=out, n_scored=len(scored), n_hit=sum(o for _, o in scored), brier=brier,
                conditions=s, ensembles=ens)


# ----------------------------------------------------------------------------- commands
def pins() -> dict:
    files = [Path(__file__).resolve(), Path(pn.__file__).resolve(), Path(rc.__file__).resolve(),
             rc.V3_SUMMARY, PREVIOUS_SUMMARY, PROTOCOL]
    out = {str(p): rc.sha256_file(p) for p in files}
    out.update({f'checkpoint:{t}': rc.sha256_file(rc.checkpoint_paths()[t]) for t in HISTORIES})
    return out


def cmd_register(out_root: Path) -> None:
    if not PROTOCOL.exists():
        raise FileNotFoundError(f'{PROTOCOL} (promote the DRAFT before registering)')
    out_root.mkdir(parents=True, exist_ok=False)
    (out_root / 'protocol.md').write_bytes(PROTOCOL.read_bytes())
    rc.write_json(out_root / 'registration.json', dict(
        study=STUDY, registered_unix=time.time(), pins=pins(), forecasts=FORECASTS, conditions=CONDITIONS,
        ensemble_conditions=list(ENSEMBLE_CONDITIONS), horizon=HORIZON, read_times=list(READ_TIMES),
        p_stall=P_STALL, n_seeds=N_SEEDS, seed_base=SEED_BASE, sigma=SIGMA))
    print('registered', out_root)


def reduction_gate(tag: str) -> dict:
    """With opening and stall off, reproduce the known v3 row backbone_sealed_unif_+1 (no new outcome)."""
    v3 = json.loads(rc.V3_SUMMARY.read_text())['whole_embryo'][f'{tag}_backbone_sealed_unif_+1']['fine']
    emb, _ = _load(tag)
    v0 = rc.area_seed_volumes(emb, +1)
    traj = solve(emb['B_pv'], emb['L_pj'], rc.tension(emb, 'uniform'), REDUCTION, v0, 'fine', horizon=36.0)
    v_end = traj['vols'][-1]
    w = int(np.argmax(v_end))
    share = float(v_end[w] / v_end.sum())
    return dict(tag=tag, winner_match=w == v3['winner_index'], share_diff=abs(share - v3['largest_share']),
                water_budget_error=traj['water_budget_error'],
                passed=bool(w == v3['winner_index'] and abs(share - v3['largest_share']) < 1e-6))


def time_control(tag: str) -> dict:
    """Wall time of condition A0 on one history.  Reports cost only, never an outcome."""
    emb, _ = _load(tag)
    v0 = rc.area_seed_volumes(emb, +1)
    out = {}
    for clock in ('coarse', 'fine'):
        traj = solve(emb['B_pv'], emb['L_pj'], rc.tension(emb, 'uniform'), CONDITIONS['A0'], v0, clock)
        out[clock] = dict(seconds=traj['seconds'], nfev=traj['nfev'], njev=traj['njev'])
    return out


def cmd_run(out_root: Path, workers: int) -> None:
    reg = json.loads((out_root / 'registration.json').read_text())
    now = pins()
    bad = [k for k, v in reg['pins'].items() if now.get(k) != v]
    if bad:
        raise RuntimeError(f'pins changed since registration: {bad}')
    if (out_root / 'reduction_gate.json').exists():
        raise FileExistsError('this study runs once')
    t0 = time.time()
    with mp.Pool(workers) as pool:
        gate = pool.map(reduction_gate, HISTORIES)
        rc.write_json(out_root / 'reduction_gate.json', gate)
        if not all(g['passed'] for g in gate):
            raise RuntimeError('reduction gate failed; see reduction_gate.json')
        a = {r['tag']: r for r in pool.map(work_a, HISTORIES, chunksize=1)}
        rc.write_json(out_root / 'arm_a.json', a)
        tasks = [(t, i, label) for label in ENSEMBLE_CONDITIONS for i, t in enumerate(HISTORIES)]
        b_list = pool.map(work_b, tasks, chunksize=1)
        rc.write_json(out_root / 'arm_b.json', b_list)
    b = {(r['tag'], r['condition']): r['rows'] for r in b_list}
    sc = score(a, b)
    rc.write_json(out_root / 'summary.json', dict(
        study=STUDY, pins=reg['pins'], reduction_gate=gate, score=sc,
        construction={t: {k: r['construction'] for k, r in a[t]['rows'].items()} for t in HISTORIES},
        elapsed_seconds=time.time() - t0))
    print(json.dumps({k: v['outcome'] for k, v in sc['forecasts'].items()}), 'brier', sc['brier'])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('command', choices=['register', 'run', 'reduction-gate', 'time-control'])
    ap.add_argument('--out', type=Path, default=BENCH_ROOT / STUDY)
    ap.add_argument('--workers', type=int, default=7)
    ap.add_argument('--history', default='h1304')
    a = ap.parse_args()
    if a.command == 'register':
        cmd_register(a.out)
    elif a.command == 'run':
        cmd_run(a.out, a.workers)
    elif a.command == 'reduction-gate':
        print(json.dumps(reduction_gate(a.history), indent=1))
    else:
        print(json.dumps(time_control(a.history), indent=1))


if __name__ == '__main__':
    main()
