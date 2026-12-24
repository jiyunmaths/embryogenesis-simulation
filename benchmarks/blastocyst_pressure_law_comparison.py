"""Pressure-law comparison from the zygote (blastocyst-pressure-law-comparison-v1).

Imports the archived `zygote-closed-loop` live model unedited (pinned by hash) and replaces only
its pocket pressure function `local_pressure`, which feeds both water exchange (`hydraulic`) and wall
forces (`move`).  Arms: L0 old law (reimplemented here; must reproduce the archive), L1 without the
1.5v compliance term, L2 without the envelope term, L3 the continuous shared law, W40/W60 the old law
with the envelope threshold lowered to 0.4/0.6.

Commands (from the repository root, PYTHONPATH=.):
  gate SEED DT      run L0 for one history/clock and compare with the archived trajectory
  register          freeze protocol, code and inputs in the output folder
  run [--workers N] run all 24 registered runs once (repeats the L0 gate first)
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-pressure-law-comparison-v1'
PROTOCOL = ROOT / 'docs/blastocyst_pressure_law_comparison_protocol.md'
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks') / STUDY
SRC = ROOT / 'archive/study-reviews/2026-12-04-zygote-closed-loop'
SEEDS = (1314, 1315)
CLOCKS = (0.5, 0.25)
END = 48.0
PRIMARY_WINDOW = (31.0, 36.0)
SECONDARY_WINDOW = (43.0, 48.0)
FILM = 0.025
GAMMA = 45.0 * (0.025 + FILM) ** (4.0 / 3.0)
LAPLACE_PA = 41.60816654299018       # continuous-hydraulic-wetness metadata.json
PRESSURE_UNIT_PA = 50.0
HC_UM = 0.005
RADIUS_UM = 40.0
WATER_UM3 = 0.01 * 4.0 / 3.0 * np.pi * RADIUS_UM ** 3

ARMS = {
    'L0': dict(law='old', compliance=1.5, env_k=30.0, slack=0.8),
    'L1': dict(law='old', compliance=0.0, env_k=30.0, slack=0.8),
    'L2': dict(law='old', compliance=1.5, env_k=0.0, slack=0.8),
    'L3': dict(law='new'),
    'W40': dict(law='old', compliance=1.5, env_k=30.0, slack=0.4),
    'W60': dict(law='old', compliance=1.5, env_k=30.0, slack=0.6),
}
FORECASTS = {'P1': 0.40, 'P2': 0.70, 'P3': 0.65, 'P4': 0.65, 'P5': 0.35, 'P6': 0.85}


# ----------------------------------------------------------------------------- pressure laws
def old_law(v, rho, compliance=1.5, env_k=30.0, slack=0.8):
    """`local_pressure` of zygote-closed-loop with the compliance and envelope terms exposed."""
    v = np.asarray(v, dtype=float)
    local = 0.25 + compliance * v + GAMMA * (1.0 + 0.22 * rho) * ((v + FILM) ** (-1 / 3) - FILM ** (-1 / 3))
    return np.maximum(0.0, local + env_k * max(float(v.sum()) - slack, 0.0))


def layer_volume(areas, dry_volume, r0):
    """v0 of the continuous-wetness study: a 5 nm layer over each contact, in model water units."""
    scale = RADIUS_UM / (np.cbrt(3.0 * dry_volume / (4.0 * np.pi)) / r0)
    return np.asarray(areas) * scale ** 2 * HC_UM / WATER_UM3


def new_law(v, rho, v0):
    v = np.maximum(np.asarray(v, dtype=float), 0.0)
    return (1.0 + 0.22 * rho) * (LAPLACE_PA / PRESSURE_UNIT_PA) * v / (v + v0) ** (4.0 / 3.0)


def v_star(compliance=1.5, rho=0.0):
    """Volume where the old law's slope changes sign (None without a compliance term)."""
    if compliance <= 0:
        return None
    return (GAMMA * (1.0 + 0.22 * rho) / (3.0 * compliance)) ** 0.75 - FILM


def v_star_bracket(arm):
    a = ARMS[arm]
    if a['law'] != 'old' or a['compliance'] <= 0:
        return None
    return [v_star(a['compliance'], -1.0), v_star(a['compliance'], 1.0)]


# ----------------------------------------------------------------------------- model loading
def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_model():
    if str(SRC) not in sys.path:
        sys.path.insert(0, str(SRC))
    spec = importlib.util.spec_from_file_location('zygote_closed_loop', SRC / 'run.py')
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


@contextmanager
def pressure_arm(mod, arm, counter=None):
    """Swap `local_pressure`; for the new law, expose the current contact graph to it."""
    spec = ARMS[arm]
    current = {}
    orig_h, orig_m = mod.hydraulic, mod.move

    def law(v, rho):
        if counter is not None:
            counter[current.get('site', '?')] = counter.get(current.get('site', '?'), 0) + 1
        if spec['law'] == 'old':
            return old_law(v, rho, spec['compliance'], spec['env_k'], spec['slack'])
        g = current['graph']
        if len(g.areas) != len(v):
            raise ValueError('pressure call does not match the current contact graph')
        return new_law(v, rho, layer_volume(g.areas, g.dry_volume, mod.R0))

    def hydraulic(g, *args, **kwargs):
        current['graph'], current['site'] = g, 'hydraulic'
        return orig_h(g, *args, **kwargs)

    def move(sites, volume, fit, affine, strain, contact, *args, **kwargs):
        current['graph'], current['site'] = contact, 'move'
        return orig_m(sites, volume, fit, affine, strain, contact, *args, **kwargs)

    with patch.object(mod, 'local_pressure', law), patch.object(mod, 'hydraulic', hydraulic), \
            patch.object(mod, 'move', move):
        yield


# ----------------------------------------------------------------------------- readouts
def dominance(snaps, window, clearance=0.01):
    tail = [s for s in snaps if window[0] - 1e-9 <= s['t'] <= window[1] + 1e-9]
    if not tail:
        return None
    leads = [{tuple(p) for p in s['lead']} for s in tail]
    return bool(all(s['share'] >= 0.8 and (s['lead_clearance'] or 0) >= clearance and s['crossing'] == 0
                    for s in tail) and all(a & b for a, b in zip(leads[:-1], leads[1:])))


def summarise(readout, arm):
    snaps = readout['snapshots']
    late = [s for s in snaps if s['t'] >= 18.0 - 1e-9]
    def at(t):
        return min(snaps, key=lambda s: abs(s['t'] - t))
    vs = v_star_bracket(arm)
    rows = {}
    for t in (36.0, 48.0):
        s = at(t)
        if abs(s['t'] - t) > 1e-6:
            continue
        L = s['share'] * s['water']
        rows[f'T={t:g}'] = dict(water=s['water'], wet=s['wet'], share=s['share'], leader=L,
                                leader_over_vstar=None if vs is None else [L / vs[1], L / vs[0]],
                                equal_split=s['water'] / max(s['wet'], 1),
                                equal_split_stable=None if vs is None else s['water'] / max(s['wet'], 1) > vs[0],
                                labels=s['labels'], addresses=s['addresses'])
    leaders = [tuple(map(tuple, s['lead'])) for s in late]
    return dict(seed=readout['seed'], arm=arm, dt=readout['dt'], v_star=vs, reads=rows,
                dominant_primary=dominance(snaps, PRIMARY_WINDOW),
                dominant_secondary=dominance(snaps, SECONDARY_WINDOW),
                original_cavity_flag=readout['cavity'], max_crossing=readout['max_crossing'],
                mergers_after_18=sum(len(s['new_wet_pairs']) for s in late),
                leader_changes_after_18=sum(1 for a, b in zip(leaders, leaders[1:]) if a != b),
                water_salt_error=readout['water_salt_error'], remap_loss=readout['remap_loss'],
                families=readout['families'], elapsed=readout['elapsed'])


def run_one(job):
    seed, arm, dt, end = job
    mod = load_model()
    with pressure_arm(mod, arm):
        try:
            readout, _, sites, affine = mod.run(seed, 'full', dt, end=end)
        except ValueError as err:
            return dict(seed=seed, arm=arm, dt=dt, qualified=False, error=repr(err)), None
    return dict(qualified=True, **summarise(readout, arm)), readout


# ----------------------------------------------------------------------------- reproduction gate
FIELDS = ('t', 'n', 'water', 'wet', 'share', 'lead', 'new_wet_pairs', 'labels', 'crossing')


def compare_with_archive(readout, seed, dt):
    archived = json.loads((SRC / f'branches/{seed}-full-{dt:g}.json').read_text())['snapshots']
    mine = [s for s in readout['snapshots'] if s['t'] <= archived[-1]['t'] + 1e-9]
    if len(mine) != len(archived):
        return dict(passed=False, reason=f'{len(mine)} vs {len(archived)} snapshots')
    worst, mismatch = 0.0, []
    for a, b in zip(mine, archived):
        for k in FIELDS:
            x, y = a.get(k), b.get(k)
            if isinstance(x, float) and isinstance(y, float):
                worst = max(worst, abs(x - y))
            elif json.loads(json.dumps(x)) != y:
                mismatch.append((a['t'], k))
    return dict(passed=not mismatch and worst <= 1e-10, max_float_difference=worst, mismatches=mismatch[:5])


def gate(seed, dt, end=36.0):
    mod = load_model()
    start = time.monotonic()
    with pressure_arm(mod, 'L0'):
        readout, *_ = mod.run(seed, 'full', dt, end=end)
    res = compare_with_archive(readout, seed, dt)
    res.update(seed=seed, dt=dt, seconds=time.monotonic() - start)
    return res


# ----------------------------------------------------------------------------- scoring
def score(rows):
    """rows: dict key (arm, seed, dt) -> summary.  Returns forecast outcomes."""
    def q(arm, seed, dt):
        r = rows.get((arm, seed, dt))
        return r if r and r.get('qualified') else None
    out = {}
    def robust(arm, seed):
        rs = [q(arm, seed, dt) for dt in CLOCKS]
        if any(r is None for r in rs):
            return None
        calls = [r['dominant_primary'] for r in rs]
        return calls[0] if calls[0] == calls[1] else 'unresolved'
    l3 = [robust('L3', s) for s in SEEDS]
    out['P1'] = None if None in l3 else any(x is True for x in l3)
    w = [q('L3', 1314, dt) for dt in CLOCKS]
    out['P2'] = None if None in w else all(r['reads']['T=36']['wet'] >= 4 for r in w)
    pairs = [(q('L1', s, dt), q('L3', s, dt)) for s in SEEDS for dt in CLOCKS]
    out['P3'] = None if any(a is None or b is None for a, b in pairs) else \
        sum(a['dominant_primary'] == b['dominant_primary'] for a, b in pairs) >= 3
    p4 = [(q('L2', s, 0.5), q('L0', s, 0.5)) for s in SEEDS]
    out['P4'] = None if any(a is None or b is None for a, b in p4) else all(
        a['reads']['T=36']['water'] > b['reads']['T=36']['water'] and
        a['reads']['T=36']['share'] < b['reads']['T=36']['share'] for a, b in p4)
    w40 = [robust('W40', s) for s in SEEDS]
    out['P5'] = None if None in w40 else any(x is True for x in w40)
    same = []
    for (arm, seed, dt), r in rows.items():
        base = q('L0', seed, dt)
        if arm == 'L0' or not (r and r.get('qualified')) or base is None:
            continue
        same.append(r['reads']['T=36']['labels'] == base['reads']['T=36']['labels'] and
                    [f['final_match'] for f in r['families']] == [f['final_match'] for f in base['families']])
    out['P6'] = None if len(same) < 20 else all(same)
    scored = {k: v for k, v in out.items() if isinstance(v, bool)}
    brier = float(np.mean([(FORECASTS[k] - float(v)) ** 2 for k, v in scored.items()])) if scored else None
    return dict(outcomes=out, brier=brier, n_scored=len(scored))


# ----------------------------------------------------------------------------- registration and run
def pins():
    files = [Path(__file__).resolve(), PROTOCOL, SRC / 'run.py', SRC / 'geometry.py',
             ROOT / 'archive/study-reviews/2026-12-04-demand-driven-cavitation/run.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py',
             ROOT / 'embryo/extracellular_amount.py']
    files += [SRC / f'branches/{s}-full-{dt:g}.json' for s in SEEDS for dt in CLOCKS]
    return {str(p.relative_to(ROOT)): sha256(p) for p in files}


def cmd_register():
    if not PROTOCOL.exists():
        raise FileNotFoundError(f'{PROTOCOL} (promote the DRAFT before registering)')
    OUT.mkdir(parents=True, exist_ok=False)
    (OUT / 'protocol.md').write_bytes(PROTOCOL.read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered_unix=time.time(), pins=pins(), arms=ARMS, seeds=SEEDS, clocks=CLOCKS,
        end=END, primary_window=PRIMARY_WINDOW, secondary_window=SECONDARY_WINDOW,
        forecasts=FORECASTS), indent=1))
    print('registered', OUT)


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'summary.json').exists() or (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    (OUT / 'runs').mkdir()
    jobs = [(s, 'L0', dt, END) for s in SEEDS for dt in CLOCKS]
    jobs += [(s, a, dt, END) for a in ARMS if a != 'L0' for s in SEEDS for dt in CLOCKS]
    rows, gates = {}, {}
    with ProcessPoolExecutor(workers) as pool:
        futs = {pool.submit(run_one, j): j for j in jobs}
        for f in as_completed(futs):
            seed, arm, dt, _ = futs[f]
            summary, readout = f.result()
            rows[(arm, seed, dt)] = summary
            stem = f'{arm}-{seed}-{dt:g}'
            (OUT / 'runs' / f'{stem}.json').write_text(json.dumps(dict(summary=summary, readout=readout)))
            if arm == 'L0' and readout is not None:
                gates[f'{seed}-{dt:g}'] = compare_with_archive(readout, seed, dt)
            print(stem, summary.get('qualified'), summary.get('dominant_primary'), flush=True)
    gate_ok = len(gates) == 4 and all(g['passed'] for g in gates.values())
    result = dict(reproduction_gate=gates, gate_passed=gate_ok,
                  score=score(rows) if gate_ok else None,
                  rows={f'{a}-{s}-{dt:g}': {k: v for k, v in r.items() if k != 'families'}
                        for (a, s, dt), r in rows.items()})
    (OUT / 'summary.json').write_text(json.dumps(result, indent=1))
    print('gate passed' if gate_ok else 'GATE FAILED: outcomes not scored')


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest='cmd', required=True)
    g = sub.add_parser('gate'); g.add_argument('seed', type=int); g.add_argument('dt', type=float)
    sub.add_parser('register')
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    a = p.parse_args()
    if a.cmd == 'gate':
        print(json.dumps(gate(a.seed, a.dt), indent=1))
    elif a.cmd == 'register':
        cmd_register()
    else:
        cmd_run(a.workers)


if __name__ == '__main__':
    main()
