"""Unequal inflow at embryo-level conductance on the 64-cell power network.

Claude session, 3 December 2026.  Protocol: docs/blastocyst_inflow_selection_protocol.md
(the DRAFT copy until registration).  This runner imports the unchanged
``benchmarks.blastocyst_power_network``, ``benchmarks.blastocyst_resolved_conductance_noise`` and
``benchmarks.blastocyst_contact_opening_shell`` and never edits them.

Subcommands
-----------
register         pin protocol, code and inputs; writes registration.json.  Runs no dynamics.
run              requires a matching registration.json; runs arms A and B once and scores K1-K9.
reduction-gate   build check only: s = 1, rule I0, pump x1 reproduces one known v3 row.
ladder-check     build check only: s = 0.1, rule I0, pump x1 reproduces one saved row of the
                 conductance ladder (blastocyst-resolved-conductance-noise-v1).
time-control     build check only: wall time of one condition; prints no outcome.

Model
-----
Ports and backbone are both scaled by s, which scales the sealed pocket-pocket conductance by s.
Pocket i on the contact between cells j and k receives
    q_i = scale * J_PUMP * a_i * area_i * gate_i * phi_i,      a_i = (strength_j + strength_k) / 2,
with phi_i = max(0, 1 - (p_i + P_sh) / P_stall), P_sh = kappa * max(0, W / W0 - 1) and
kappa = P_stall / (R_inf - 1).  Rule I0 has phi = 1.
"""
from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import lu_solve
from scipy.stats import rankdata

from benchmarks import blastocyst_contact_opening_shell as cs
from benchmarks import blastocyst_power_network as pn
from benchmarks import blastocyst_resolved_conductance_noise as rc

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = ROOT / 'docs/blastocyst_inflow_selection_protocol.md'
STUDY = 'blastocyst-inflow-selection-v1'
BENCH_ROOT = rc.BENCH_ROOT
LADDER_ROWS = BENCH_ROOT / rc.STUDY / 'arms_ab.json'

HORIZON = 90.0
READ_TIMES = (36.0, 90.0)
DT_SAMPLE = 0.2
P_STALL = 8.0
R_INF = 16.0
CONDUCTANCES = (3e-2, 3e-3, 3e-4, 4e-5)
PRIMARY_S = 3e-3
PUMPS = (1.0, 13.0)
RULES = ('I0', 'I1', 'I2', 'I3', 'I4')
CV = 0.3
WEAK = 0.25
N_DRAWS = 16
SEED_BASE = 20261204
COEXIST = 0.25
HISTORIES = rc.HISTORIES
CLOCKS = {'coarse': ('BDF', 1e-6, 1e-8), 'fine': ('BDF', 1e-8, 1e-10)}

FORECASTS = {'K1': 0.85, 'K2': 0.80, 'K3': 0.65, 'K4': 0.55, 'K5': 0.80,
             'K6': 0.80, 'K7': 0.70, 'K8': 0.80, 'K9': 0.75}


# ----------------------------------------------------------------------------- model
def cell_strengths(rule: str, inner: np.ndarray, history_index: int, draw: int) -> np.ndarray:
    """Per-cell pump strength for one rule.  Only I2 uses the random draw."""
    n = len(inner)
    if rule in ('I0', 'I1'):
        return np.ones(n)
    if rule == 'I2':
        rng = np.random.default_rng(SEED_BASE + 1000 * history_index + draw)
        sig = np.sqrt(np.log(1.0 + CV * CV))
        return np.exp(rng.normal(-0.5 * sig * sig, sig, n))        # log-normal, mean 1, CV 0.3
    if rule == 'I3':
        return np.where(inner, WEAK, 1.0)
    if rule == 'I4':
        return np.where(inner, 1.0, WEAK)
    raise ValueError(rule)


def pocket_strengths(strength: np.ndarray, pairs) -> np.ndarray:
    return np.array([0.5 * (strength[i] + strength[j]) for i, j in pairs])


def pump(v, press, dpress, pump_f, dpump_dv, a, scale: float, stall: bool, w0: float):
    """Inflow per pocket and its Jacobian pieces (diagonal, and the shell column factor)."""
    base = scale * pn.J_PUMP * a * pump_f
    dbase = scale * pn.J_PUMP * a * dpump_dv
    if not stall:
        return base, dbase, np.zeros(len(v))
    kappa = P_STALL / (R_INF - 1.0)
    w = float(v.sum())
    over = w > w0
    p_sh = kappa * (w / w0 - 1.0) if over else 0.0
    phi = 1.0 - (press + p_sh) / P_STALL
    active = phi > 0.0
    q = np.where(active, base * phi, 0.0)
    diag = np.where(active, dbase * phi - base * dpress / P_STALL, 0.0)
    shell = np.where(active, -base * (kappa / w0 if over else 0.0) / P_STALL, 0.0)
    return q, diag, shell


def make_system(b_pv, l_pj, gamma_p, a, s: float, scale: float, stall: bool, w0: float):
    """rhs and jac for y = [pocket volumes, cumulative water pumped into each pocket]."""
    n_p = b_pv.shape[0]
    g = np.full(n_p, s * pn.G_PORT)
    l_use = s * l_pj

    def rhs(t, y):
        v = y[:n_p]
        press, dpress, pump_f, dpump_dv = pn.pv_laws(v, gamma_p)
        q_out, _, _ = cs.port_flux(b_pv, l_use, g, press)
        q_in, _, _ = pump(v, press, dpress, pump_f, dpump_dv, a, scale, stall, w0)
        return np.r_[q_in - q_out, q_in]

    def jac(t, y):
        v = y[:n_p]
        press, dpress, pump_f, dpump_dv = pn.pv_laws(v, gamma_p)
        _, _, lu = cs.port_flux(b_pv, l_use, g, press)
        k = -(g[:, None] * (b_pv @ lu_solve(lu, b_pv.T * g[None, :])))
        k[np.diag_indices(n_p)] += g
        _, diag, shell = pump(v, press, dpress, pump_f, dpump_dv, a, scale, stall, w0)
        j_pump = np.repeat(shell[:, None], n_p, axis=1)
        j_pump[np.diag_indices(n_p)] += diag
        j = np.zeros((2 * n_p, 2 * n_p))
        j[:n_p, :n_p] = j_pump - k * dpress[None, :]
        j[n_p:, :n_p] = j_pump
        return j

    return rhs, jac


def solve(b_pv, l_pj, gamma_p, a, s, scale, stall, v_init, clock: str, horizon: float = HORIZON) -> dict:
    """Integrate; return the sampled volumes, the per-pocket pumped water and the water budget."""
    method, rtol, atol = CLOCKS[clock]
    n_p = len(v_init)
    w0 = float(v_init.sum())
    rhs, jac = make_system(b_pv, l_pj, gamma_p, a, s, scale, stall, w0)
    times = np.round(np.arange(0.0, horizon + 1e-12, DT_SAMPLE), 10)
    t0 = time.time()
    sol = solve_ivp(rhs, (0.0, horizon), np.r_[v_init, np.zeros(n_p)], method=method, rtol=rtol, atol=atol,
                    t_eval=times, jac=jac)
    if not sol.success:
        raise RuntimeError(f'{clock} failed: {sol.message}')
    vols = sol.y[:n_p].T
    totals = vols.sum(axis=1)
    pumped = sol.y[n_p:].T
    return dict(times=times, vols=vols, totals=totals, pumped=pumped,
                water_budget_error=float(np.max(np.abs(totals - totals[0] - pumped.sum(axis=1))) / totals[0]),
                nfev=int(sol.nfev), njev=int(sol.njev), seconds=time.time() - t0)


# ----------------------------------------------------------------------------- measures
def spearman(x: np.ndarray, y: np.ndarray):
    if np.ptp(x) == 0.0 or np.ptp(y) == 0.0:
        return None
    rx, ry = rankdata(x), rankdata(y)
    return float(np.corrcoef(rx, ry)[0, 1])


def read_at(traj: dict, t_read: float, geo: dict, v_init: np.ndarray, a: np.ndarray, dom_from) -> dict:
    k = int(np.argmin(np.abs(traj['times'] - t_read)))
    v = traj['vols'][k]
    order = np.argsort(-v)
    w = int(order[0])
    total = float(v.sum())
    gain = float(v[w] - v_init[w])
    transfer = gain - float(traj['pumped'][k, w])
    return dict(
        leader=w,
        largest_share=float(v[w] / total),
        second_share=float(v[order[1]] / total),
        dominant=bool(dom_from is not None and round(dom_from / DT_SAMPLE) + 2 <= k),
        net_gain=gain, locally_pumped=float(traj['pumped'][k, w]), net_transfer=transfer,
        total_water_ratio=float(total / traj['totals'][0]),
        leader_started_largest=bool(w == int(np.argmax(v_init))),
        leader_rank_initial_volume=rc.rank_of(v_init, w),
        leader_rank_strength=rc.rank_of(a, w),
        leader_gain_over_start=float(gain / v_init[w]),
        transfer_fraction=(transfer / gain) if gain > 1e-9 * v_init[w] else None,
        coexisting=int(np.sum(v >= COEXIST * v[w])),
        rho_initial_volume=spearman(v, v_init),
        rho_strength=spearman(v, a),
        leader_eccentricity=float(geo['ecc'][w]),
        leader_buried=bool(geo['buried'][w]),
    )


def measure(traj: dict, geo: dict, v_init: np.ndarray, a: np.ndarray) -> dict:
    shares = traj['vols'] / traj['totals'][:, None]
    dom = rc.dominance_time(traj['times'], shares, traj['totals'])
    reads = {f'T={t:g}': read_at(traj, t, geo, v_init, a, dom) for t in READ_TIMES if t <= traj['times'][-1] + 1e-9}
    return dict(dominance_from=dom, reads=reads, water_budget_error=traj['water_budget_error'],
                min_volume_over_start=float(traj['vols'].min() / v_init.min()),
                nfev=traj['nfev'], njev=traj['njev'], seconds=traj['seconds'])


def final(row: dict) -> dict:
    return row['reads'][f'T={READ_TIMES[-1]:g}']


def paired(emb, geo, gamma_p, a, s, scale, stall, v_init) -> dict:
    """Coarse and fine clocks with the numerical gates, applied at T = 90."""
    run = lambda clock: measure(solve(emb['B_pv'], emb['L_pj'], gamma_p, a, s, scale, stall, v_init, clock),
                                geo, v_init, a)
    lo, hi = run('coarse'), run('fine')
    return qualify(lo, hi)


def qualify(lo, hi):
    same = all(lo['reads'][k]['leader'] == row['leader'] for k, row in hi['reads'].items())
    gates = dict(budget=max(lo['water_budget_error'], hi['water_budget_error']) < 1e-7,
                 positive=min(lo['min_volume_over_start'], hi['min_volume_over_start']) > 0,
                 share=all(abs(lo['reads'][k]['largest_share'] - row['largest_share']) < .005
                           for k,row in hi['reads'].items()),
                 dominance=all(lo['reads'][k]['dominant'] == row['dominant'] for k,row in hi['reads'].items()),
                 leader=bool(same))
    return dict(primary=hi, check=lo, gates=gates, leader_unresolved=not same, qualified=all(gates.values()))



# ----------------------------------------------------------------------------- workers
def key(rule: str, s: float, scale: float) -> str:
    return f'{rule}|s={s:g}|pump={scale:g}'


def conditions() -> list:
    return [(rule, s, scale) for rule in RULES for s in CONDUCTANCES for scale in PUMPS]


def _setup(tag: str):
    emb, geo = cs._load(tag)
    return emb, geo, rc.tension(emb, 'uniform'), rc.area_seed_volumes(emb, +1), np.asarray(emb['inner_mask'], bool)


def work_a(args) -> dict:
    """Arm A: the 40 conditions on one history.  I2 uses draw 0."""
    tag, hidx = args
    emb, geo, gam, v0, inner = _setup(tag)
    rows = {}
    for rule, s, scale in conditions():
        a = pocket_strengths(cell_strengths(rule, inner, hidx, 0), emb['pairs'])
        rows[key(rule, s, scale)] = paired(emb, geo, gam, a, s, scale, rule != 'I0', v0)
    return dict(tag=tag, n_contacts=int(emb['n_contacts']), n_inner=int(inner.sum()),
                median_ecc_all=float(np.median(geo['ecc'])), rows=rows)


def work_b(args) -> dict:
    """Arm B: rule I2 at the primary conductance, one history and pump rate, draws 1..16."""
    tag, hidx, scale = args
    emb, geo, gam, v0, inner = _setup(tag)
    rows = []
    for draw in range(1, N_DRAWS + 1):
        a = pocket_strengths(cell_strengths('I2', inner, hidx, draw), emb['pairs'])
        rows.append(dict(draw=draw, **paired(emb, geo, gam, a, PRIMARY_S, scale, True, v0)))
    return dict(tag=tag, pump=scale, rows=rows)


# ----------------------------------------------------------------------------- scoring
def score(a: dict, b: list) -> dict:
    """Hit/miss/void for K1-K9.  A forecast is void if more than 5% of the runs it needs are unqualified."""
    out = {}

    def rows_of(rule, s, scale):
        return [a[t]['rows'][key(rule, s, scale)] for t in HISTORIES]

    def put(name, needed: list, test, detail_of=None):
        ok = [r for r in needed if r['qualified']]
        void = (len(needed) - len(ok)) > 0.05 * len(needed)
        hit, detail = (None, None) if void else test(ok)
        out[name] = dict(probability=FORECASTS[name], outcome=hit, detail=detail,
                         n_needed=len(needed), n_qualified=len(ok))

    def n_dom(rows):
        return sum(final(r['primary'])['dominant'] for r in rows if r['qualified'])

    low = [s for s in CONDUCTANCES if s <= PRIMARY_S]
    k1 = [r for s in low for r in rows_of('I0', s, 1.0)]
    put('K1', k1, lambda ok: (all(final(r['primary'])['largest_share'] < 0.02 for r in ok),
                               max(final(r['primary'])['largest_share'] for r in ok)))
    put('K2', rows_of('I1', PRIMARY_S, 1.0), lambda ok: (n_dom(ok) <= 1, n_dom(ok)))
    put('K3', rows_of('I1', PRIMARY_S, 13.0), lambda ok: (n_dom(ok) <= 1, n_dom(ok)))

    by_cond = {key(*c): n_dom(rows_of(*c)) for c in conditions()}
    put('K4', [r for c in conditions() for r in rows_of(*c)],
        lambda ok: (max(by_cond.values()) < 4, {k: v for k, v in by_cond.items() if v > 0}))

    k5 = [r for rule in RULES for s in low for scale in PUMPS for r in rows_of(rule, s, scale)]

    def t5(ok):
        vals = [final(r['primary'])['transfer_fraction'] for r in ok]
        vals = [x for x in vals if x is not None]
        return (all(x < 0.32 for x in vals), max(vals) if vals else None)
    k5 = [dict(r, qualified=r['qualified'] and final(r['primary'])['transfer_fraction'] is not None) for r in k5]
    put('K5', k5, t5)

    k6 = [r for rule in RULES for scale in PUMPS for r in rows_of(rule, PRIMARY_S, scale)]
    put('K6', k6, lambda ok: (all(r['primary']['reads']['T=36']['coexisting'] >= 2 for r in ok),
                               min(r['primary']['reads']['T=36']['coexisting'] for r in ok)))

    ens = [r for e in b if e['pump'] == 13.0 for r in e['rows']]
    put('K7', ens, lambda ok: (np.mean([final(r['primary'])['leader_rank_strength'] <= 3 for r in ok]) >= 0.75,
                                float(np.mean([final(r['primary'])['leader_rank_strength'] <= 3 for r in ok]))))
    put('K8', ens, lambda ok: (np.mean([not final(r['primary'])['leader_started_largest'] for r in ok]) >= 0.75,
                                float(np.mean([not final(r['primary'])['leader_started_largest'] for r in ok]))))

    def t9(_ok):
        above = lambda rule: sum(final(a[t]['rows'][key(rule, PRIMARY_S, 13.0)]['primary'])['leader_eccentricity']
                                 > a[t]['median_ecc_all'] for t in HISTORIES)
        below = sum(final(a[t]['rows'][key('I4', PRIMARY_S, 13.0)]['primary'])['leader_eccentricity'] < a[t]['median_ecc_all'] for t in HISTORIES)
        return (above('I3') == 7 and below >= 6, dict(I3_above=above('I3'), I4_below=below))
    k9 = rows_of('I3', PRIMARY_S, 13.0) + rows_of('I4', PRIMARY_S, 13.0)
    put('K9', k9, t9)
    if out['K9']['n_qualified'] < out['K9']['n_needed']:      # needs every one of its 14 runs
        out['K9'].update(outcome=None, detail=None)

    for v in out.values():
        if v['outcome'] is not None:
            v['outcome'] = bool(v['outcome'])
    scored = [(v['probability'], v['outcome']) for v in out.values() if v['outcome'] is not None]
    brier = float(np.mean([(p - float(o)) ** 2 for p, o in scored])) if scored else None
    n_all = sum(len(a[t]['rows']) for t in HISTORIES) + sum(len(e['rows']) for e in b)
    n_q = (sum(r['qualified'] for t in HISTORIES for r in a[t]['rows'].values())
           + sum(r['qualified'] for e in b for r in e['rows']))
    return dict(forecasts=out, n_scored=len(scored), n_hit=sum(o for _, o in scored), brier=brier,
                dominant_by_condition=by_cond, n_runs=n_all, n_qualified=n_q)


# ----------------------------------------------------------------------------- commands
def pins() -> dict:
    files = [Path(__file__).resolve(), Path(pn.__file__).resolve(), Path(rc.__file__).resolve(),
             Path(cs.__file__).resolve(), rc.V3_SUMMARY, PROTOCOL]
    out = {str(p): rc.sha256_file(p) for p in files}
    out.update({f'checkpoint:{t}': rc.sha256_file(rc.checkpoint_paths()[t]) for t in HISTORIES})
    return out


def cmd_register(out_root: Path) -> None:
    if not PROTOCOL.exists():
        raise FileNotFoundError(f'{PROTOCOL} (promote the DRAFT before registering)')
    out_root.mkdir(parents=True, exist_ok=False)
    (out_root / 'protocol.md').write_bytes(PROTOCOL.read_bytes())
    rc.write_json(out_root / 'registration.json', dict(
        study=STUDY, registered_unix=time.time(), pins=pins(), forecasts=FORECASTS, rules=list(RULES),
        conductances=list(CONDUCTANCES), primary_s=PRIMARY_S, pumps=list(PUMPS), horizon=HORIZON,
        read_times=list(READ_TIMES), p_stall=P_STALL, r_inf=R_INF, cv=CV, weak=WEAK, n_draws=N_DRAWS,
        seed_base=SEED_BASE, coexist=COEXIST))
    print('registered', out_root)


def _unit_strength(emb) -> np.ndarray:
    return np.ones(emb['n_contacts'])


def reduction_gate(tag: str) -> dict:
    """s = 1, rule I0, pump x1 reproduces the known v3 row backbone_sealed_unif_+1 (no new outcome)."""
    v3 = json.loads(rc.V3_SUMMARY.read_text())['whole_embryo'][f'{tag}_backbone_sealed_unif_+1']['fine']
    emb, _ = cs._load(tag)
    v0 = rc.area_seed_volumes(emb, +1)
    traj = solve(emb['B_pv'], emb['L_pj'], rc.tension(emb, 'uniform'), _unit_strength(emb), 1.0, 1.0, False,
                 v0, 'fine', horizon=36.0)
    v_end = traj['vols'][-1]
    w = int(np.argmax(v_end))
    share = float(v_end[w] / v_end.sum())
    return dict(tag=tag, winner_match=w == v3['winner_index'], share_diff=abs(share - v3['largest_share']),
                water_budget_error=traj['water_budget_error'],
                passed=bool(w == v3['winner_index'] and abs(share - v3['largest_share']) < 1e-5))


def ladder_check(tag: str) -> dict:
    """s = 0.1, rule I0, pump x1 against the saved ladder row at T = 36.  Build check, no new outcome."""
    saved = json.loads(LADDER_ROWS.read_text())[tag]['arm_a']['s=1.000e-01|T=36']['primary']
    emb, _ = cs._load(tag)
    v0 = rc.area_seed_volumes(emb, +1)
    traj = solve(emb['B_pv'], emb['L_pj'], rc.tension(emb, 'uniform'), _unit_strength(emb), 0.1, 1.0, False,
                 v0, 'fine', horizon=36.0)
    v_end = traj['vols'][-1]
    share, w = float(v_end.max() / v_end.sum()), int(np.argmax(v_end))
    return dict(tag=tag, winner_match=w == saved['winner'], share_diff=abs(share - saved['largest_share']),
                passed=bool(w == saved['winner'] and abs(share - saved['largest_share']) < 1e-5))


def time_control(tag: str) -> dict:
    """Wall time of rule I1 at the primary conductance.  Reports cost only, never an outcome."""
    emb, _ = cs._load(tag)
    v0 = rc.area_seed_volumes(emb, +1)
    out = {}
    for scale in PUMPS:
        for clock in CLOCKS:
            traj = solve(emb['B_pv'], emb['L_pj'], rc.tension(emb, 'uniform'), _unit_strength(emb), PRIMARY_S,
                         scale, True, v0, clock)
            out[f'pump={scale:g}|{clock}'] = dict(seconds=traj['seconds'], nfev=traj['nfev'], njev=traj['njev'])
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
        a = {r['tag']: r for r in pool.map(work_a, list(zip(HISTORIES, range(len(HISTORIES)))), chunksize=1)}
        rc.write_json(out_root / 'arm_a.json', a)
        b = pool.map(work_b, [(t, i, scale) for scale in PUMPS for i, t in enumerate(HISTORIES)], chunksize=1)
        rc.write_json(out_root / 'arm_b.json', b)
    sc = score(a, b)
    rc.write_json(out_root / 'summary.json', dict(study=STUDY, pins=reg['pins'], reduction_gate=gate, score=sc,
                                                  elapsed_seconds=time.time() - t0))
    print(json.dumps({k: v['outcome'] for k, v in sc['forecasts'].items()}), 'brier', sc['brier'])


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument('command', choices=['register', 'run', 'reduction-gate', 'ladder-check', 'time-control'])
    ap.add_argument('--out', type=Path, default=BENCH_ROOT / STUDY)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--history', default='h1304')
    a = ap.parse_args()
    if a.command == 'register':
        cmd_register(a.out)
    elif a.command == 'run':
        cmd_run(a.out, a.workers)
    elif a.command == 'reduction-gate':
        print(json.dumps(reduction_gate(a.history), indent=1))
    elif a.command == 'ladder-check':
        print(json.dumps(ladder_check(a.history), indent=1, default=str))
    else:
        print(json.dumps(time_control(a.history), indent=1))


if __name__ == '__main__':
    main()
