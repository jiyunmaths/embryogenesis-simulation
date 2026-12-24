"""Resolved-conductance ladder, noise ensemble and sign-reversed tension on the 64-cell power network.

Claude session, 2 December 2026.  Protocol: docs/blastocyst_resolved_conductance_noise_protocol.md
(the DRAFT copy until registration).  This runner imports the unchanged
``benchmarks.blastocyst_power_network`` and never edits it.

Subcommands
-----------
register   pin protocol, code and inputs; writes registration.json.  Runs no dynamics.
run        requires a matching registration.json; runs arms A-D once and scores the forecasts.
v3-gate    build check only: reproduce one known v3 row (s = 1, +1% area seed) for one history.

Conductance scaling.  In the sealed backbone the junction Laplacian is linear in G_PJ and the
port terms are linear in G_PORT, so scaling both by ``s`` gives K_eff(s) = s * K_eff(1) exactly
(M = A_v^{-1} B^T G_PORT is invariant).  ``tests/test_blastocyst_resolved_conductance_noise.py``
checks this identity against a direct rebuild with rescaled constants.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import multiprocessing as mp
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

from benchmarks import blastocyst_power_network as pn
from benchmarks.blastocyst_hydraulics import VSTAR

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / 'docs/blastocyst_resolved_conductance_noise_protocol.md'
STUDY = 'blastocyst-resolved-conductance-noise-v1'
BENCH_ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
V3_SUMMARY = BENCH_ROOT / 'blastocyst-power-network-v3/summary.json'

S_WIDE = 6.88e-4 / 320.0     # wide resolved slit over G_PORT / pi
S_NARROW = 1.60e-4 / 320.0   # narrow resolved slit over G_PORT / pi
S_LADDER = (1.0, 1e-1, 1e-2, 1e-3, 1e-4, S_WIDE, S_NARROW)
HORIZONS = (36.0, 360.0)
SIGMAS = (1e-2, 1e-6)
N_SEEDS = 32
SEED_BASE = 20261202
N_LSODA_SEEDS = 4
DT_SAMPLE = 0.2

# (method, rtol, atol)
CLOCKS = {
    'coarse': ('BDF', 1e-6, 1e-8),
    'fine': ('BDF', 1e-8, 1e-10),
    'xfine': ('BDF', 1e-10, 1e-12),
    'lsoda': ('LSODA', 1e-9, 1e-11),
}
# The sigma = 1e-6 ensemble uses tighter clocks: a 1e-6 tolerance would be as large as the noise.
PAIR_DEFAULT = ('coarse', 'fine')
PAIR_TIGHT = ('fine', 'xfine')

HISTORIES = [f'h{h}' for h in range(1301, 1307)] + ['h1307_zero']
NG_BRANCHES = ['h1307_zero', 'h1307_plus', 'h1307_minus']

FORECASTS = {
    'F1': 0.97, 'F2': 0.93, 'F3': 0.75, 'F4': 0.45, 'F5': 0.80, 'F6': 0.70,
    'F7': 0.65, 'F8': 0.60, 'F9': 0.60, 'F10': 0.85, 'F11': 0.70,
}


# ----------------------------------------------------------------------------- utilities
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as fp:
        for chunk in iter(lambda: fp.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()


def write_json(path: Path, obj) -> None:
    def default(o):
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.floating):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError(type(o))
    path.write_text(json.dumps(obj, indent=1, default=default))


def checkpoint_paths(bench_root: Path = BENCH_ROOT) -> dict[str, Path]:
    ck = {f'h{h}': bench_root / 'fresh-spatial-cue-inheritance-v1' / f'h{h}' / 'latest.npz'
          for h in range(1301, 1307)}
    for branch in ('zero', 'plus', 'minus'):
        ck[f'h1307_{branch}'] = bench_root / 'zygote-to-tissue-v2' / branch / 'latest.npz'
    return ck


# ----------------------------------------------------------------------------- model pieces
def sealed_keff(emb: dict, g_port: float | None = None, l_pj: np.ndarray | None = None) -> np.ndarray:
    """Sealed-backbone effective pocket-pocket conductance, as in pn.solve_whole_embryo."""
    g_port = pn.G_PORT if g_port is None else g_port
    l_pj = emb['L_pj'] if l_pj is None else l_pj
    n_p, n_v = emb['n_contacts'], emb['n_foam_vertices']
    a_v = l_pj.copy()
    a_v[np.diag_indices(n_v)] += g_port * (emb['B_pv'].T @ np.ones(n_p))
    m = np.linalg.solve(a_v, emb['B_pv'].T * g_port)
    k_raw = g_port * (np.eye(n_p) - emb['B_pv'] @ m)
    k_eff = 0.5 * (k_raw + k_raw.T)
    np.fill_diagonal(k_eff, 0.0)
    k_eff[np.diag_indices(n_p)] = -k_eff.sum(axis=1)
    return k_eff


def area_seed_volumes(emb: dict, sign: int) -> np.ndarray:
    """The v3 deterministic +-1% contact-area seed (sign 0 gives equal volumes)."""
    n_p, areas = emb['n_contacts'], emb['areas_p']
    z = (areas - areas.mean()) / areas.std()
    z /= np.max(np.abs(z))
    r0 = 1.0 + 0.01 * sign * z
    return n_p * VSTAR * (r0 ** 3) / np.sum(r0 ** 3)


def noise_volumes(n_p: int, sigma: float, history_index: int, seed: int) -> np.ndarray:
    """Independent Gaussian relative volume noise, renormalized to the original total water."""
    rng = np.random.default_rng(SEED_BASE + 1000 * history_index + seed)
    v = 1.0 + sigma * rng.standard_normal(n_p)
    if np.any(v <= 0.0):
        raise ValueError('noise produced a non-positive volume')
    return n_p * VSTAR * v / v.sum()


def tension(emb: dict, law: str) -> np.ndarray:
    """Pocket tension sum: 'uniform', 'ng' (archived sign) or 'ng_reversed'."""
    n_p = emb['n_contacts']
    if law == 'uniform':
        return np.full(n_p, 2.0)
    fb = emb['feedback_spec']
    rho = np.tanh(np.log(emb['n_conc'] / fb['n_star']))
    cg = fb['cg'] * (1.0 if law == 'ng' else -1.0)
    if law not in ('ng', 'ng_reversed'):
        raise ValueError(law)
    return np.array([2.0 + cg * (rho[i] + rho[j]) for i, j in emb['pairs']])


def dominance_time(times: np.ndarray, shares: np.ndarray, totals: np.ndarray):
    """v3 rule: >= 80% share at 3 consecutive samples with total >= half the initial total."""
    qual = (shares >= 0.80) & ((totals >= 0.5 * totals[0])[:, None])
    runs = qual[:-2] & qual[1:-1] & qual[2:]
    hits = np.argwhere(runs)
    return float(times[hits[0, 0]]) if len(hits) else None


def solve(k1: np.ndarray, s: float, v_init: np.ndarray, gamma_p: np.ndarray, horizon: float, clock: str) -> dict:
    """Integrate the sealed network with conductance s * k1 and return raw end-state measures."""
    method, rtol, atol = CLOCKS[clock]
    n_p = len(v_init)
    k_eff = s * k1

    def rhs(t, y):
        v = y[:n_p]
        press, _, pump_f, _ = pn.pv_laws(v, gamma_p)
        q_pump = pump_f * pn.J_PUMP
        q_out = k_eff @ (press - press[0])
        return np.r_[q_pump - q_out, float(q_pump.sum())]

    def jac(t, y):
        v = y[:n_p]
        _, dpress, _, dpump_dv = pn.pv_laws(v, gamma_p)
        j = np.zeros((n_p + 1, n_p + 1))
        j[:n_p, :n_p] = -k_eff * dpress[None, :]
        j[np.diag_indices(n_p)] += dpump_dv * pn.J_PUMP
        j[n_p, :n_p] = dpump_dv * pn.J_PUMP
        return j

    times = np.round(np.arange(0.0, horizon + 1e-12, DT_SAMPLE), 10)
    kw = dict(jac=jac) if method == 'BDF' else {}
    sol = solve_ivp(rhs, (0.0, horizon), np.r_[v_init, 0.0], method=method, rtol=rtol, atol=atol,
                    t_eval=times, **kw)
    if not sol.success:
        raise RuntimeError(f'{clock} failed: {sol.message}')
    vols = sol.y[:n_p].T
    totals = vols.sum(axis=1)
    shares = vols / totals[:, None]
    v_end = vols[-1]
    order = np.argsort(-v_end)
    return dict(
        winner=int(order[0]),
        largest_share=float(shares[-1, order[0]]),
        second_share=float(shares[-1, order[1]]),
        dominance_from=dominance_time(times, shares, totals),
        open_pockets=int(np.sum(v_end > 0.05 * VSTAR)),
        total_water_ratio=float(totals[-1] / totals[0]),
        water_budget_error=float(np.max(np.abs(totals - totals[0] - sol.y[n_p])) / totals[0]),
        min_volume_over_vstar=float(vols.min() / VSTAR),
        end_volume=v_end,
    )


def geometry(emb: dict, k1: np.ndarray) -> dict:
    """Static per-contact descriptors used for ranks and reference distributions."""
    ecc = np.linalg.norm(emb['positions'] - emb['center0'], axis=1) / emb['r_env']
    return dict(ecc=ecc, buried=~np.asarray(emb['exposed'], bool), self_conductance=np.diag(k1).copy(),
                area=np.asarray(emb['areas_p'], float))


def rank_of(values: np.ndarray, index: int) -> int:
    """1 = largest value."""
    return int(1 + np.sum(values > values[index]))


def describe(emb: dict, geo: dict, v_init: np.ndarray, res: dict) -> dict:
    w = res['winner']
    i, j = emb['pairs'][w]
    w_ex = np.maximum(res['end_volume'] - 0.03 * VSTAR, 0.0)
    ctr = np.average(emb['positions'], axis=0, weights=w_ex if w_ex.sum() > 0 else np.ones(len(w_ex)))
    out = {k: v for k, v in res.items() if k != 'end_volume'}
    out.update(
        winner_cell_ids=[int(emb['ids'][i]), int(emb['ids'][j])],
        winner_local_pair=[int(i), int(j)],
        winner_position=emb['positions'][w].tolist(),
        winner_eccentricity=float(geo['ecc'][w]),
        cavity_eccentricity=float(np.linalg.norm(ctr - emb['center0']) / emb['r_env']),
        winner_buried=bool(geo['buried'][w]),
        winner_rank_initial_volume=rank_of(v_init, w),
        winner_rank_area=rank_of(geo['area'], w),
        winner_rank_self_conductance=rank_of(geo['self_conductance'], w),
    )
    return out


def paired(emb, geo, k1, s, v_init, gamma_p, horizon, clocks, lsoda=False) -> dict:
    """Run a clock pair (plus optional LSODA) and apply the numerical gates."""
    lo, hi = clocks
    r_lo = describe(emb, geo, v_init, solve(k1, s, v_init, gamma_p, horizon, lo))
    r_hi = describe(emb, geo, v_init, solve(k1, s, v_init, gamma_p, horizon, hi))
    close_race = (r_hi['largest_share'] - r_hi['second_share']) < 0.01
    same = r_lo['winner'] == r_hi['winner']
    gates = dict(
        budget=max(r_lo['water_budget_error'], r_hi['water_budget_error']) < 1e-7,
        share=abs(r_lo['largest_share'] - r_hi['largest_share']) < 0.005,
        winner=bool(same or close_race),
    )
    out = dict(primary=r_hi, check=r_lo, clocks=list(clocks), gates=gates,
               winner_unresolved=bool(close_race and not same), qualified=bool(all(gates.values())))
    if lsoda:
        r_ls = describe(emb, geo, v_init, solve(k1, s, v_init, gamma_p, horizon, 'lsoda'))
        out['lsoda'] = r_ls
        ok = (r_ls['winner'] == r_hi['winner'] or close_race) and abs(r_ls['largest_share'] - r_hi['largest_share']) < 0.005
        out['gates']['lsoda'] = bool(ok)
        out['qualified'] = bool(all(out['gates'].values()))
    return out


# ----------------------------------------------------------------------------- per-history workers
def _load(tag: str):
    emb = pn.reconstruct_power_embryo(checkpoint_paths()[tag])
    k1 = sealed_keff(emb)
    return emb, k1, geometry(emb, k1)


def _reference(emb, geo) -> dict:
    return dict(
        n_contacts=int(emb['n_contacts']),
        median_ecc_all=float(np.median(geo['ecc'])),
        median_ecc_buried=float(np.median(geo['ecc'][geo['buried']])),
        ecc_all=geo['ecc'], buried=geo['buried'],
    )


def work_ab(args) -> dict:
    """Arms A and B for one history."""
    tag, hidx = args
    emb, k1, geo = _load(tag)
    is_1307 = tag.startswith('h1307')
    gam = tension(emb, 'uniform')
    out = dict(tag=tag, reference=_reference(emb, geo), arm_a={}, arm_b={})
    v_area = area_seed_volumes(emb, +1)
    for s in S_LADDER:
        for hz in HORIZONS:
            out['arm_a'][f's={s:.3e}|T={hz:g}'] = dict(
                s=s, horizon=hz, **paired(emb, geo, k1, s, v_area, gam, hz, PAIR_DEFAULT, lsoda=is_1307))
    for sigma in SIGMAS:
        pair = PAIR_DEFAULT if sigma >= 1e-3 else PAIR_TIGHT
        rows = []
        for seed in range(N_SEEDS):
            v0 = noise_volumes(emb['n_contacts'], sigma, hidx, seed)
            rows.append(dict(seed=seed, **paired(emb, geo, k1, 1.0, v0, gam, 36.0, pair,
                                                 lsoda=is_1307 and seed < N_LSODA_SEEDS)))
        out['arm_b'][f'sigma={sigma:g}'] = rows
    return out


def work_c(args) -> dict:
    """Arm C: sigma = 1e-2 ensemble at the rule-selected intermediate conductance."""
    tag, hidx, s_c = args
    emb, k1, geo = _load(tag)
    gam = tension(emb, 'uniform')
    rows = []
    for seed in range(N_SEEDS):
        v0 = noise_volumes(emb['n_contacts'], 1e-2, hidx, seed)
        rows.append(dict(seed=seed, **paired(emb, geo, k1, s_c, v0, gam, 36.0, PAIR_DEFAULT,
                                             lsoda=tag.startswith('h1307') and seed < N_LSODA_SEEDS)))
    return dict(tag=tag, s=s_c, rows=rows)


def work_d(tag: str) -> dict:
    """Arm D: archived and sign-reversed N/G tension on one h1307 branch."""
    emb, k1, geo = _load(tag)
    n = np.asarray(emb['n_conc'], float)
    out = dict(tag=tag, median_N=float(np.median(n)), runs={})
    for law in ('ng', 'ng_reversed'):
        gam = tension(emb, law)
        for sign in (0, 1):
            r = paired(emb, geo, k1, 1.0, area_seed_volumes(emb, sign), gam, 36.0, PAIR_DEFAULT, lsoda=True)
            i, j = r['primary']['winner_local_pair']
            r['winner_N'] = [float(n[i]), float(n[j])]
            r['winner_tension_sum'] = float(gam[r['primary']['winner']])
            out['runs'][f'{law}|sign={sign}'] = r
    return out


# ----------------------------------------------------------------------------- scoring
def arm_c_conductance(arm_a_by_history: dict) -> float:
    """Largest s at which fewer than 4 of 7 histories dominate by T = 36; 1e-2 if none above the slits."""
    for s in sorted((x for x in S_LADDER if x > S_WIDE), reverse=True):
        n_dom = sum(h[f's={s:.3e}|T=36']['primary']['dominance_from'] is not None for h in arm_a_by_history.values())
        if n_dom < 4:
            return float(s)
    return 1e-2


def _n_dom(arm_a, s, hz):
    rows = [h[f's={s:.3e}|T={hz:g}'] for h in arm_a.values()]
    ok = all(r['qualified'] for r in rows)
    return sum(r['primary']['dominance_from'] is not None for r in rows), max(r['primary']['largest_share'] for r in rows), ok


def score(results: dict) -> dict:
    """Hit/miss/void for F1-F11.  A forecast with any unqualified contributing row is void."""
    a = {t: results['ab'][t]['arm_a'] for t in HISTORIES}
    b = {t: results['ab'][t]['arm_b'] for t in HISTORIES}
    ref = {t: results['ab'][t]['reference'] for t in HISTORIES}
    out = {}

    def put(key, hit, ok, detail):
        out[key] = dict(probability=FORECASTS[key], outcome=None if not ok else bool(hit), detail=detail)

    slit = [_n_dom(a, s, 36.0) for s in (S_WIDE, S_NARROW)]
    put('F1', all(n == 0 for n, _, _ in slit), all(ok for *_, ok in slit), dict(n_dominant=[n for n, _, _ in slit]))
    slit360 = [_n_dom(a, s, 360.0) for s in (S_WIDE, S_NARROW)]
    put('F2', all(n == 0 and mx < 0.02 for n, mx, _ in slit360), all(ok for *_, ok in slit360),
        dict(n_dominant=[n for n, _, _ in slit360], max_share=[mx for _, mx, _ in slit360]))
    n3, _, ok3 = _n_dom(a, 1e-2, 36.0)
    put('F3', n3 <= 1, ok3, dict(n_dominant=n3))
    n4, _, ok4 = _n_dom(a, 1e-1, 36.0)
    put('F4', n4 >= 4, ok4, dict(n_dominant=n4))

    def ens(t, sigma):
        rows = b[t][f'sigma={sigma:g}']
        ok = all(r['qualified'] for r in rows)
        prim = [r['primary'] for r in rows]
        return dict(
            ok=ok,
            frac_dom=float(np.mean([p['dominance_from'] is not None for p in prim])),
            distinct=len({p['winner'] for p in prim}),
            median_ecc=float(np.median([p['winner_eccentricity'] for p in prim])),
            frac_top3=float(np.mean([p['winner_rank_initial_volume'] <= 3 for p in prim])),
            frac_top8=float(np.mean([p['winner_rank_initial_volume'] <= 8 for p in prim])),
        )

    e2 = {t: ens(t, 1e-2) for t in HISTORIES}
    e6 = {t: ens(t, 1e-6) for t in HISTORIES}
    ok2, ok6 = all(e['ok'] for e in e2.values()), all(e['ok'] for e in e6.values())
    put('F5', sum(e['frac_dom'] >= 0.8 for e in e2.values()) >= 5, ok2, {t: e['frac_dom'] for t, e in e2.items()})
    put('F6', float(np.median([e['distinct'] for e in e2.values()])) >= 10, ok2, {t: e['distinct'] for t, e in e2.items()})
    put('F7', sum(abs(e2[t]['median_ecc'] - ref[t]['median_ecc_all']) <= 0.10 for t in HISTORIES) >= 5, ok2,
        {t: [e2[t]['median_ecc'], ref[t]['median_ecc_all']] for t in HISTORIES})
    put('F8', float(np.mean([e['frac_top3'] for e in e2.values()])) < 0.5, ok2, {t: e['frac_top3'] for t, e in e2.items()})
    put('F9', sum(e6[t]['distinct'] < e2[t]['distinct'] for t in HISTORIES) >= 5, ok2 and ok6,
        {t: [e6[t]['distinct'], e2[t]['distinct']] for t in HISTORIES})

    d = results['d']
    rev = {t: d[t]['runs']['ng_reversed|sign=0'] for t in NG_BRANCHES}
    org = {t: d[t]['runs']['ng|sign=0'] for t in NG_BRANCHES}
    okd = all(r['qualified'] for r in list(rev.values()) + list(org.values()))
    put('F10', all(min(rev[t]['winner_N']) > d[t]['median_N'] for t in NG_BRANCHES), okd,
        {t: dict(winner_N=rev[t]['winner_N'], median_N=d[t]['median_N']) for t in NG_BRANCHES})
    r_env = {t: results['d_r_env'][t] for t in NG_BRANCHES}
    sep = {t: float(np.linalg.norm(np.subtract(rev[t]['primary']['winner_position'], org[t]['primary']['winner_position'])) / r_env[t])
           for t in NG_BRANCHES}
    put('F11', all(v > 0.5 for v in sep.values()), okd, sep)

    scored = [(v['probability'], v['outcome']) for v in out.values() if v['outcome'] is not None]
    brier = float(np.mean([(p - float(o)) ** 2 for p, o in scored])) if scored else None
    return dict(forecasts=out, n_scored=len(scored), n_hit=sum(o for _, o in scored), brier=brier,
                ensembles=dict(sigma_1e_2=e2, sigma_1e_6=e6))


# ----------------------------------------------------------------------------- commands
def pins() -> dict:
    files = [Path(__file__).resolve(), Path(pn.__file__).resolve(), V3_SUMMARY, PROTOCOL]
    out = {str(p): sha256_file(p) for p in files}
    out.update({f'checkpoint:{t}': sha256_file(p) for t, p in checkpoint_paths().items()})
    return out


def cmd_register(out_root: Path) -> None:
    if not PROTOCOL.exists():
        raise FileNotFoundError(f'{PROTOCOL} (promote the DRAFT before registering)')
    out_root.mkdir(parents=True, exist_ok=False)
    (out_root / 'protocol.md').write_bytes(PROTOCOL.read_bytes())
    write_json(out_root / 'registration.json', dict(
        study=STUDY, registered_unix=time.time(), pins=pins(), forecasts=FORECASTS,
        s_ladder=list(S_LADDER), horizons=list(HORIZONS), sigmas=list(SIGMAS), n_seeds=N_SEEDS, seed_base=SEED_BASE))
    print('registered', out_root)


def v3_gate(tag: str, emb=None) -> dict:
    """Reproduce the known v3 row backbone_sealed_unif_+1 for one history (no new outcome)."""
    v3 = json.loads(V3_SUMMARY.read_text())['whole_embryo'][f'{tag}_backbone_sealed_unif_+1']['fine']
    if emb is None:
        emb, k1, geo = _load(tag)
    else:
        k1 = sealed_keff(emb)
        geo = geometry(emb, k1)
    r = describe(emb, geo, area_seed_volumes(emb, 1), solve(k1, 1.0, area_seed_volumes(emb, 1), tension(emb, 'uniform'), 36.0, 'fine'))
    return dict(tag=tag, winner_match=r['winner'] == v3['winner_index'],
                share_diff=abs(r['largest_share'] - v3['largest_share']),
                dom_match=r['dominance_from'] == v3['dominance_from'],
                passed=bool(r['winner'] == v3['winner_index'] and abs(r['largest_share'] - v3['largest_share']) < 1e-6))


def cmd_run(out_root: Path, workers: int) -> None:
    reg = json.loads((out_root / 'registration.json').read_text())
    now = pins()
    bad = [k for k, v in reg['pins'].items() if now.get(k) != v]
    if bad:
        raise RuntimeError(f'pins changed since registration: {bad}')
    if (out_root / 'summary.json').exists():
        raise FileExistsError('this study runs once')
    t0 = time.time()
    with mp.Pool(workers) as pool:
        gate = pool.map(v3_gate, HISTORIES)
        write_json(out_root / 'v3_gate.json', gate)
        if not all(g['passed'] for g in gate):
            raise RuntimeError('v3 reproduction gate failed; see v3_gate.json')
        ab = {r['tag']: r for r in pool.map(work_ab, [(t, i) for i, t in enumerate(HISTORIES)])}
        write_json(out_root / 'arms_ab.json', ab)
        s_c = arm_c_conductance({t: ab[t]['arm_a'] for t in HISTORIES})
        c = {r['tag']: r for r in pool.map(work_c, [(t, i, s_c) for i, t in enumerate(HISTORIES)])}
        write_json(out_root / 'arm_c.json', c)
        d = {r['tag']: r for r in pool.map(work_d, NG_BRANCHES)}
        write_json(out_root / 'arm_d.json', d)
    d_r_env = {t: float(json.loads(V3_SUMMARY.read_text())['topology'][t]['r_env']) for t in NG_BRANCHES}
    results = dict(ab=ab, c=c, d=d, d_r_env=d_r_env)
    sc = score(results)
    write_json(out_root / 'summary.json', dict(
        study=STUDY, pins=reg['pins'], v3_gate=gate, arm_c_conductance=s_c, score=sc,
        elapsed_seconds=time.time() - t0))
    print(json.dumps({k: v['outcome'] for k, v in sc['forecasts'].items()}), 'brier', sc['brier'])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('command', choices=['register', 'run', 'v3-gate'])
    ap.add_argument('--out', type=Path, default=BENCH_ROOT / STUDY)
    ap.add_argument('--workers', type=int, default=7)
    ap.add_argument('--history', default='h1304')
    a = ap.parse_args()
    if a.command == 'register':
        cmd_register(a.out)
    elif a.command == 'run':
        cmd_run(a.out, a.workers)
    else:
        print(json.dumps(v3_gate(a.history), indent=1))


if __name__ == '__main__':
    main()
