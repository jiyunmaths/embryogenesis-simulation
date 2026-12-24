"""Calibrated nucleation on the live contact network: how many contacts open, and where?

Protocol: docs/blastocyst_calibrated_nucleation_protocol.md.

Geometry, pump gates and identity contrast are read from embryo/live_cavity.py (archived
physics, dt 0.25, uniform numerics) before the t = 18 activation.  On each snapshot a
quasi-static pressure network is solved in units of the reference opening pressure:

    unopened contact i:  K_i (Pi s_i - p_i) + sum_j G_ij (p_j - p_i) = 0
    opened contact o:    p_o = phi theta_o

with K_i = L_p A_i, G_ij = h^3 w_ij / (12 eta L_ij), s_i = seal x supply_i and
theta_i = 1 + 0.22 rho_i.  Pi (pump stall pressure / reference opening pressure) is ramped
and a contact opens when p_i reaches theta_i.

Commands: check, register, run, score.
"""
import argparse
import hashlib
import json
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags
from scipy.sparse.csgraph import connected_components, shortest_path
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-calibrated-nucleation-v1'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
PROTOCOL = ROOT / 'docs/blastocyst_calibrated_nucleation_protocol.md'
SEEDS = (1311, 1312, 1313, 1314, 1315)
STAGES = (12., 15., 17.75)
PRIMARY_STAGE = 17.75
GAPS_NM = (5., 10., 20., 50., 100., 200.)
PHIS = (.1, .5, 1.)
PRIMARY_PHI = .1
PI_GRID = (1.25, 1.5, 2., 4., 10., 25.)
PI_MAX = 25.
LP = 0.9e-12            # m s^-1 Pa^-1, measured embryo membrane permeability at 37 C
ETA = 1e-3              # Pa s
IDENTITY_TENSION = .22
UNIFORM = dict(grn_clock=('BDF', 1e-9, 1e-11), slit_intervals=512)
FORECASTS = dict(N1=.65, N2=.60, N3=.85, N4=.70, N5=.80, N6=.65, N7=.50)
MIN_SEAL = .99


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ----------------------------------------------------------------------------- network
def conductances(snap, gap_nm):
    """Membrane conductance K (per contact) and gap conductance G (per edge), m^3 s^-1 Pa^-1."""
    k = LP * snap['area_um2'] * 1e-12
    h = gap_nm * 1e-9
    a, b = snap['edge'].T
    distance = np.linalg.norm(snap['xyz_um'][a] - snap['xyz_um'][b], axis=1) * 1e-6
    g = h**3 * snap['length_um'] * 1e-6 / (12. * ETA * distance)
    return k, g


def nucleate(k, g, edge, source, theta, phi, pi_max=PI_MAX):
    """Event-driven ramp of Pi.  Returns the list of (Pi at opening, contact) in order."""
    n = len(k)
    a, b = edge.T
    lap = coo_matrix((np.r_[g, g], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()
    full = (diags(k + np.asarray(lap.sum(axis=1)).ravel()) - lap).tocsr()
    opened = np.zeros(n, bool)
    events, level = [], 0.
    while not opened.all():
        u = np.flatnonzero(~opened)
        o = np.flatnonzero(opened)
        matrix = full[u][:, u].tocsc()
        slope = spsolve(matrix, k[u] * source[u])
        if len(o):
            base = spsolve(matrix, lap[u][:, o] @ (phi * theta[o]))
        else:
            base = np.zeros(len(u))
        slope, base = np.atleast_1d(slope), np.atleast_1d(base)
        with np.errstate(divide='ignore', invalid='ignore'):
            need = np.where(slope > 1e-300, (theta[u] - base) / slope, np.inf)
        need = np.maximum(need, level)                 # already at threshold opens at the current level
        j = int(np.argmin(need))
        if not np.isfinite(need[j]) or need[j] > pi_max:
            break
        level = float(need[j])
        opened[u[j]] = True
        events.append((level, int(u[j])))
    return events


def pressures(k, g, edge, source, theta, phi, opened, level):
    """Network pressures at a given Pi and opened set (used by tests and the balance check)."""
    n = len(k)
    a, b = edge.T
    lap = coo_matrix((np.r_[g, g], (np.r_[a, b], np.r_[b, a])), shape=(n, n)).tocsr()
    full = (diags(k + np.asarray(lap.sum(axis=1)).ravel()) - lap).tocsr()
    p = np.zeros(n)
    o = np.flatnonzero(opened)
    u = np.flatnonzero(~opened)
    p[o] = phi * theta[o]
    if len(u):
        rhs = k[u] * source[u] * level + (lap[u][:, o] @ p[o] if len(o) else 0.)
        p[u] = np.atleast_1d(spsolve(full[u][:, u].tocsc(), rhs))
    return p


def hops(edge, n):
    a, b = edge.T
    graph = csr_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
    return shortest_path(graph, directed=False, unweighted=True)


def analyse(snap, gap_nm, phi):
    """One snapshot, one gap, one sink fraction."""
    k, g = conductances(snap, gap_nm)
    source = snap['seal_factor'] * snap['supply']
    theta = 1. + IDENTITY_TENSION * snap['rho']
    events = nucleate(k, g, snap['edge'], source, theta, phi)
    n = len(k)
    levels = np.array([e[0] for e in events])
    order = [e[1] for e in events]
    counts = {f'{x:g}': int((levels <= x).sum()) for x in PI_GRID}
    out = dict(gap_nm=gap_nm, phi=phi, n=n, coupling=float(np.median(g) / np.median(k)), counts=counts,
               first_level=float(levels[0]) if len(levels) else None)
    if order:
        first = order[0]
        out['first'] = dict(contact=list(snap['pairs'][first]), radius=float(snap['radius'][first]),
                            outer=bool(snap['rim'][first]), theta=float(theta[first]),
                            theta_quantile=float((theta < theta[first]).mean()),
                            source=float(source[first]),
                            ratio_quantile=float(((source / theta) > (source[first] / theta[first])).mean()))
    m = min(5, len(order))
    out['spacing'] = None
    if m >= 2:
        d = hops(snap['edge'], n)
        pick = np.array(order[:m])
        mine = d[np.ix_(pick, pick)][np.triu_indices(m, 1)]
        rng = np.random.default_rng(20261206)
        null = []
        for _ in range(2000):
            r = rng.choice(n, m, replace=False)
            null.append(np.mean(d[np.ix_(r, r)][np.triu_indices(m, 1)]))
        if np.isfinite(mine).all():
            out['spacing'] = dict(m=m, mean_hops=float(np.mean(mine)), random_mean=float(np.nanmean(null)),
                                  ratio=float(np.mean(mine) / np.nanmean(null)))
    return out


# ----------------------------------------------------------------------------- capture
def capture(seed, end=18., stages=STAGES):
    """Run the live model to ``end`` and return the contact network at each stage."""
    from embryo.live_cavity import LiveCavity, LiveCavityParams, ref
    params = LiveCavityParams.archived(seed=seed, dt=.25, end=end, **UNIFORM)
    model = LiveCavity(params)
    snaps = {}

    def observer(t, g, supply, load, rho, seal):
        if round(t, 9) in stages:
            scale = params.length_um_per_unit(g.dry_volume)
            snaps[round(t, 9)] = dict(
                t=float(t), area_um2=np.asarray(g.areas) * scale**2, xyz_um=np.asarray(g.xyz) * scale,
                edge=np.asarray(g.edge, int), length_um=np.asarray(g.length) * scale,
                rim=np.asarray(g.rim, bool), supply=np.asarray(supply, float), rho=np.asarray(rho, float),
                radius=np.linalg.norm(np.asarray(g.xyz), axis=1),
                seal_factor=float(ref.smoothstep01((seal - ref.S_SEAL) / ref.DELTA_S_SEAL)),
                pairs=[list(p) for p in g.pairs], cells=len(set(c for p in g.pairs for c in p)))
    model.observer = observer
    result = model.run()
    return snaps, dict(max_crossing=int(result['max_crossing']))


def qualify(snap):
    n = len(snap['area_um2'])
    a, b = snap['edge'].T
    parts = connected_components(csr_matrix((np.ones(len(a)), (a, b)), shape=(n, n)), directed=False)[0]
    return dict(contacts=n, edges=len(a), components=int(parts), seal_factor=snap['seal_factor'],
                passed=bool(n >= 30 and parts == 1 and snap['seal_factor'] >= MIN_SEAL))


def task(seed):
    path = OUT / 'runs' / f'{seed}.json'
    if path.exists():
        raise FileExistsError(path)
    begin = time.monotonic()
    saved = dict(seed=seed, stages={})
    try:
        snaps, info = capture(seed)
        saved.update(info)
        np.savez_compressed(OUT / 'snapshots' / f'{seed}.npz', **{
            f'{t:g}/{key}': np.asarray(value) for t, snap in snaps.items() for key, value in snap.items()
            if key != 'pairs'})
        for t in STAGES:
            snap = snaps.get(t)
            if snap is None:
                saved['stages'][f'{t:g}'] = dict(qualification=dict(passed=False, missing=True))
                continue
            q = qualify(snap)
            row = dict(qualification=q, cells=snap['cells'], pairs=snap['pairs'],
                       supply=[float(snap['supply'].min()), float(np.median(snap['supply'])), float(snap['supply'].max())],
                       rho=[float(snap['rho'].min()), float(np.median(snap['rho'])), float(snap['rho'].max())])
            if q['passed']:
                row['results'] = [analyse(snap, h, phi) for h in GAPS_NM for phi in PHIS]
            saved['stages'][f'{t:g}'] = row
    except Exception as error:                               # preserved as a failed run
        saved['error'] = repr(error)
    saved['wall'] = time.monotonic() - begin
    path.write_text(json.dumps(saved, indent=1))
    return seed, saved.get('error')


# ----------------------------------------------------------------------------- scoring
def pick(run, stage, gap, phi):
    row = (run or {}).get('stages', {}).get(f'{stage:g}')
    if not row or not row['qualification']['passed']:
        return None
    return next(r for r in row['results'] if r['gap_nm'] == gap and r['phi'] == phi)


def score(runs):
    """Forecast outcomes on the primary stage and sink fraction; None when fewer than 4 histories qualify."""
    def get(gap, phi=PRIMARY_PHI):
        return [r for r in (pick(runs.get(s), PRIMARY_STAGE, gap, phi) for s in SEEDS) if r is not None]
    usable = len(get(50.))
    out = dict.fromkeys(FORECASTS)
    if usable >= 4:
        need = usable - 1 if usable == 5 else usable          # "at least 4 of 5", or all when only 4 qualify
        out['N1'] = all(r['counts']['4'] <= 5 for r in get(50.))
        out['N2'] = all(r['counts']['4'] >= .5 * r['n'] for r in get(5.))
        ladders = list(zip(*(get(h) for h in GAPS_NM)))
        out['N3'] = all(all(x['counts']['4'] >= y['counts']['4'] for x, y in zip(l, l[1:])) for l in ladders)
        firsts = [r.get('first') for r in get(50.)]
        out['N4'] = sum(f is not None and f['radius'] >= .5 for f in firsts) >= need
        out['N5'] = all(f is not None and f['theta_quantile'] <= .25 for f in firsts)
        spaced = [r['spacing'] for r in get(20.)]
        out['N6'] = sum(s is not None and s['ratio'] > 1. for s in spaced) >= need
        out['N7'] = all(b['counts']['4'] >= 10 * max(a['counts']['4'], 1)
                        for a, b in zip(get(50., .1), get(50., 1.)))
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((FORECASTS[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    return dict(usable_histories=usable, outcomes=out, brier=brier,
                held=sum((FORECASTS[k] >= .5) == v for k, v in scored.items()), scored=len(scored))


def physical_table():
    """Pi = stall pressure / opening pressure for the calibration note's ranges (cap angle 35 degrees)."""
    stall = {'mean growth': 139., 'holds 2 kPa': 1990., 'peak pocket': 7400.}
    rows = []
    for gamma in (.2e-3, .5e-3, .8e-3):
        for a0 in (.25e-6, .5e-6, 1e-6, 2e-6):
            p_open = 2 * gamma * np.sin(np.deg2rad(35.)) / a0
            rows.append(dict(gamma_mN_m=gamma * 1e3, seed_um=a0 * 1e6, p_open_pa=p_open,
                             **{k: v / p_open for k, v in stall.items()}))
    return rows


# ----------------------------------------------------------------------------- commands
def pins():
    files = [Path(__file__), ROOT / 'embryo/live_cavity.py', PROTOCOL,
             ROOT / 'tests/test_blastocyst_calibrated_nucleation.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             ROOT / 'embryo/extracellular_amount.py']
    return {str(p): sha256(p) for p in files}


def cmd_register():
    if (OUT / 'registration.json').exists():
        raise FileExistsError('already registered')
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered=time.strftime('%Y-%m-%d %H:%M:%S %Z'), forecasts=FORECASTS, seeds=SEEDS,
        stages=STAGES, gaps_nm=GAPS_NM, phis=PHIS, pins=pins()), indent=1))
    print('registered', STUDY)


def load_runs():
    return {s: json.loads((OUT / 'runs' / f'{s}.json').read_text()) if (OUT / 'runs' / f'{s}.json').exists() else None
            for s in SEEDS}


def cmd_score():
    summary = json.loads((OUT / 'summary.json').read_text()) if (OUT / 'summary.json').exists() else {}
    summary['score'] = score(load_runs()) if (summary.get('gate') or {}).get('passed') else None
    summary['physical_table'] = physical_table()
    (OUT / 'summary.json').write_text(json.dumps(summary, indent=1))
    return summary


def gate():
    """The module, with the observer hook added, still reproduces the archived dt 0.25 run."""
    from benchmarks import blastocyst_live_cavity_timestep_convergence as tc
    return tc.gate('G-0.25')[1]


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'summary.json').exists():
        raise FileExistsError('this study has already been run')
    for folder in ('runs', 'snapshots'):
        (OUT / folder).mkdir(exist_ok=True)
    os.nice(19)
    with ProcessPoolExecutor(workers) as pool:
        gating = pool.submit(gate)
        jobs = [pool.submit(task, s) for s in SEEDS]
        for job in jobs:
            print('finished', *job.result(), flush=True)
        (OUT / 'summary.json').write_text(json.dumps(dict(gate=gating.result()), indent=1))
    summary = cmd_score()
    print(json.dumps(dict(gate=summary['gate'], score=summary['score']), indent=1))


def cmd_check():
    """Runs the live model past the first contact graph and solves one snapshot; prints no outcome."""
    snaps, info = capture(1311, end=9.25, stages=(9.,))
    snap = snaps[9.]
    q = qualify(snap)
    result = analyse(snap, 20., .1)
    json.dumps(dict(q=q, result=result, info=info))
    assert set(result['counts']) == {f'{x:g}' for x in PI_GRID}
    print('check completed: capture, qualification and one network solve (no outcome printed)')


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest='cmd', required=True)
    for name in ('check', 'register', 'score'):
        sub.add_parser(name)
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=6)
    args = parser.parse_args()
    if args.cmd == 'run':
        cmd_run(args.workers)
    else:
        dict(check=cmd_check, register=cmd_register, score=cmd_score)[args.cmd]()


if __name__ == '__main__':
    main()
