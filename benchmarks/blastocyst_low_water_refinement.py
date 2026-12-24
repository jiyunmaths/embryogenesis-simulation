"""Low-water refinement (blastocyst-low-water-refinement-v1).

Runs the W40 arm (old pressure law, envelope threshold 0.4) at dt 0.125 and 0.0625 and an L0 control
at dt 0.125, for histories 1314 and 1315, through the registered pressure-law comparison runner
(imported unedited).  Archived dt 0.5 and 0.25 results from that comparison are reused and pinned.

Commands (from the repository root, PYTHONPATH=.):
  gate              rerun archived W40/1314/dt 0.25 to t=36 and compare with the archive
  register          freeze protocol, code and inputs in the output folder
  run [--workers N] run the six new jobs once (repeats the gate first)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

from benchmarks import blastocyst_pressure_law_comparison as plc

ROOT = Path(__file__).resolve().parents[1]
STUDY = 'blastocyst-low-water-refinement-v1'
PROTOCOL = ROOT / 'docs/blastocyst_low_water_refinement_protocol.md'
OUT = plc.OUT.parent / STUDY
PRIOR = plc.OUT / 'runs'
SEEDS = (1314, 1315)
LADDER = (0.25, 0.125, 0.0625)            # BDF steps used by the classification rule
JOBS = [('W40', s, dt) for dt in (0.125, 0.0625) for s in SEEDS] + [('L0', s, 0.125) for s in SEEDS]
ARCHIVED = [(a, s, dt) for a in ('W40', 'L0') for s in SEEDS for dt in (0.5, 0.25)]
END = 48.0
SHARE_TOL = 0.05
FORECASTS = {'R1': 0.55, 'R2': 0.50, 'R3': 0.30, 'R4': 0.60, 'R5': 0.85}


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def prior_path(arm, seed, dt):
    return PRIOR / f'{arm}-{seed}-{dt:g}.json'


def load_prior(arm, seed, dt):
    return json.loads(prior_path(arm, seed, dt).read_text())['readout']


# ----------------------------------------------------------------------------- readouts
def at(readout, t):
    return min(readout['snapshots'], key=lambda s: abs(s['t'] - t))


def winner(readout, t=36.0):
    return sorted(tuple(p) for p in at(readout, t)['lead'])


def contained(readout, t=36.0):
    s = at(readout, t)
    return bool(s['crossing'] == 0 and (s['lead_clearance'] or 0) >= 0.01)


def first_80(readout):
    for s in readout['snapshots']:
        if s['t'] >= 18 and s['share'] >= 0.8:
            return s['t']
    return None


def row(readout):
    return dict(dominant=plc.dominance(readout['snapshots'], plc.PRIMARY_WINDOW),
                dominant_secondary=plc.dominance(readout['snapshots'], plc.SECONDARY_WINDOW),
                winner=winner(readout), winner_48=winner(readout, 48.0), contained=contained(readout),
                share36=at(readout, 36)['share'], share48=at(readout, 48)['share'],
                wet36=at(readout, 36)['wet'], wet48=at(readout, 48)['wet'],
                water36=at(readout, 36)['water'], first_80=first_80(readout),
                max_share=max(s['share'] for s in readout['snapshots'] if s['t'] >= 18),
                labels36=at(readout, 36)['labels'],
                families=[f['final_match'] for f in readout['families']])


def classify(rows):
    """rows: dt -> row for the BDF ladder (0.25, 0.125, 0.0625)."""
    if any(rows.get(dt) is None for dt in LADDER):
        return 'unresolved', 'missing or unqualified run'
    r = [rows[dt] for dt in LADDER]
    same = (len({x['dominant'] for x in r}) == 1 and len({tuple(x['winner']) for x in r}) == 1
            and len({x['contained'] for x in r}) == 1)
    diffs = [abs(r[1]['share36'] - r[0]['share36']), abs(r[2]['share36'] - r[1]['share36'])]
    if not same or max(diffs) > SHARE_TOL:
        return 'unresolved', dict(diffs=diffs, calls=[x['dominant'] for x in r],
                                  winners=[x['winner'] for x in r], contained=[x['contained'] for x in r])
    return ('robust cavity' if r[0]['dominant'] else 'robust no cavity'), dict(diffs=diffs)


def score(table):
    """table: (arm, seed, dt) -> row or None (unqualified)."""
    g = table.get
    out = {}
    out['R1'] = None if g(('W40', 1314, 0.125)) is None else g(('W40', 1314, 0.125))['dominant']
    out['R2'] = None if g(('W40', 1314, 0.0625)) is None else g(('W40', 1314, 0.0625))['dominant']
    verdict, _ = classify({dt: g(('W40', 1314, dt)) for dt in LADDER})
    out['R3'] = None if any(g(('W40', 1314, dt)) is None for dt in LADDER) else verdict == 'robust cavity'
    r4 = [g(('W40', 1315, dt)) for dt in (0.125, 0.0625)]
    out['R4'] = None if None in r4 else not any(x['dominant'] for x in r4)
    r5 = [g(('L0', s, 0.125)) for s in SEEDS]
    out['R5'] = None if None in r5 else not any(x['dominant'] for x in r5)
    scored = {k: v for k, v in out.items() if isinstance(v, bool)}
    brier = float(np.mean([(FORECASTS[k] - float(v)) ** 2 for k, v in scored.items()])) if scored else None
    return dict(outcomes=out, brier=brier, n_scored=len(scored))


# ----------------------------------------------------------------------------- gate
def compare_snapshots(mine, archived, t_max=36.0):
    a = [s for s in archived if s['t'] <= t_max + 1e-9]
    b = [s for s in mine if s['t'] <= t_max + 1e-9]
    if len(a) != len(b):
        return dict(passed=False, reason=f'{len(b)} vs {len(a)} snapshots')
    worst, bad = 0.0, []
    for x, y in zip(b, a):
        for k in plc.FIELDS:
            u, v = x.get(k), y.get(k)
            if isinstance(u, float) and isinstance(v, float):
                worst = max(worst, abs(u - v))
            elif json.loads(json.dumps(u)) != json.loads(json.dumps(v)):
                bad.append((x['t'], k))
    return dict(passed=not bad and worst <= 1e-10, max_float_difference=worst, mismatches=bad[:5])


def gate():
    start = time.monotonic()
    mod = plc.load_model()
    with plc.pressure_arm(mod, 'W40'):
        readout, *_ = mod.run(1314, 'full', 0.25, end=36.0)
    res = compare_snapshots(readout['snapshots'], load_prior('W40', 1314, 0.25)['snapshots'])
    res['seconds'] = time.monotonic() - start
    return res


# ----------------------------------------------------------------------------- registration and run
def pins():
    files = [Path(__file__).resolve(), PROTOCOL, Path(plc.__file__).resolve(), plc.SRC / 'run.py',
             plc.SRC / 'geometry.py', ROOT / 'archive/study-reviews/2026-12-04-demand-driven-cavitation/run.py',
             ROOT / 'benchmarks/blastocyst_dividing_zygote_cavitation.py', ROOT / 'embryo/extracellular_amount.py',
             plc.OUT / 'registration.json', plc.OUT / 'summary.json']
    files += [prior_path(*k) for k in ARCHIVED]
    return {str(p): sha256(p) for p in files}


def cmd_register():
    if not PROTOCOL.exists():
        raise FileNotFoundError(f'{PROTOCOL} (promote the DRAFT before registering)')
    OUT.mkdir(parents=True, exist_ok=False)
    (OUT / 'protocol.md').write_bytes(PROTOCOL.read_bytes())
    (OUT / 'registration.json').write_text(json.dumps(dict(
        study=STUDY, registered_unix=time.time(), pins=pins(), jobs=JOBS, archived=ARCHIVED, ladder=LADDER,
        end=END, share_tolerance=SHARE_TOL, forecasts=FORECASTS), indent=1))
    print('registered', OUT)


def cmd_run(workers):
    reg = json.loads((OUT / 'registration.json').read_text())
    if reg['pins'] != pins():
        raise ValueError('pinned files changed since registration')
    if (OUT / 'summary.json').exists() or (OUT / 'runs').exists():
        raise FileExistsError('this study has already been run')
    g = gate()
    (OUT / 'gate.json').write_text(json.dumps(g, indent=1))
    if not g['passed']:
        raise SystemExit('GATE FAILED: no new run started')
    (OUT / 'runs').mkdir()
    table = {k: row(load_prior(*k)) for k in ARCHIVED}
    with ProcessPoolExecutor(workers) as pool:
        futs = {pool.submit(plc.run_one, (s, a, dt, END)): (a, s, dt) for a, s, dt in JOBS}
        for f in as_completed(futs):
            a, s, dt = futs[f]
            summary, readout = f.result()
            (OUT / 'runs' / f'{a}-{s}-{dt:g}.json').write_text(json.dumps(dict(summary=summary, readout=readout)))
            table[(a, s, dt)] = row(readout) if readout is not None else None
            print(a, s, dt, summary.get('qualified'), summary.get('dominant_primary'), flush=True)
    verdicts = {s: classify({dt: table.get(('W40', s, dt)) for dt in LADDER}) for s in SEEDS}
    result = dict(gate=g, verdicts={str(s): v for s, v in verdicts.items()}, score=score(table),
                  table={f'{a}-{s}-{dt:g}': ({k: v for k, v in r.items() if k not in ('labels36',)} if r else None)
                         for (a, s, dt), r in table.items()})
    (OUT / 'summary.json').write_text(json.dumps(result, indent=1, default=str))
    print(json.dumps(result['verdicts'], default=str))


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest='cmd', required=True)
    sub.add_parser('gate')
    sub.add_parser('register')
    r = sub.add_parser('run'); r.add_argument('--workers', type=int, default=4)
    a = p.parse_args()
    if a.cmd == 'gate':
        print(json.dumps(gate(), indent=1))
    elif a.cmd == 'register':
        cmd_register()
    else:
        cmd_run(a.workers)


if __name__ == '__main__':
    main()
