"""Independent check of engulfment-threshold-v1.  Written before any outcome was read.

Reads the run files and early-clock-division-v1's archived `early128` runs (the control) directly and imports
nothing from the study.  Recomputes, with its own code: completeness; inner cells at 32 cells, at the first 64-cell
and 128-cell steps and at the end; ICM-class cells with a face on the outside (classes recomputed from the saved
class strings and, at the end, from the saved u and v); the end water against the control; end labels against the
control; ICM-class cells, their side of the cavity and their NANOG/GATA6 labels at the end; every forecast and the
Brier score.  Checks the mechanism from the saved records: 128 cells, the chassis rounds, the full pump, k, and the
lock (no polarity gain by an ICM-class cell in a lock arm, no action in an arm without it).  Compares with
summary.json.  Reports, unscored, the same readings for every arm and the control, with the outer layer's thickness,
the cavity depth, rejected steps and the lock's counts.

Usage: python <this file> [study output directory] [directory of the control runs]
(the arguments exist for the dry run on build-check records).
"""
import json, sys
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else B / 'engulfment-threshold-v1'
CTRL = Path(sys.argv[2]) if len(sys.argv) > 2 else B / 'early-clock-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = dict(k10=(1., False), k15=(1.5, False), lock=(.7249999999999999, True), lock_k10=(1., True), lock_k15=(1.5, True))
P = dict(E1=.50, E2=.25, E3=.15, E4=.25, E5=.12, E6=.12, E7=.35, E8=.50, E9=.40, E10=.30, E11=.65, E12=.60, E13=.80, E14=.60, E15=.30,
         E16=.30)
T32, END, CUT = 9.125, 34.5, .4


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r) or r['status'] or not r.get('layer_aligned') or not r.get('water_steps') or len(r.get('shell', [])) != r['water_steps']:
        return False
    led = r['ledger']
    return led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9 and r['held_from'] is None and r['hold'] is None


def row(rows, t):
    hit = [x for x in rows if abs(x['t'] - t) < 1e-9]
    return hit[0] if hit else None


def when_cells(r, n):
    for h in r['history']:
        if h['cells'] == n:
            return h['t']
    return None


def n_inner(r, t):
    h = None if t is None else row(r['history'], t)
    return None if h is None else h['inner']


def classes_at(r, t):
    """(ICM-class cells, ICM-class cells with a face on the outside) from the saved class and inner strings."""
    s = None if t is None else row(r['layer_steps'], t)
    if s is None:
        return None, None
    icm = [c == 'I' for c in s['cls']]
    return sum(icm), sum(1 for c, flag in zip(icm, s['inner']) if c and flag == '0')


def tags(r):
    c = row(r['cells'], END)
    return dict(zip(c['addresses'], c['labels']))


def end_classes(r):
    c = row(r['layer_cells'], END)
    u, v, lab = np.array(c['u'], float), np.array(c['v'], float), np.array(c['labels'])
    icm = (v > CUT) & (v > u)
    return int(icm.sum()), int(np.sum(icm & (lab == 1))), int(np.sum(icm & (lab == -1)))


def shell(r, t):
    s = row(r.get('shell', []), t) if t is not None else None
    return s if s and s.get('body') else None


def water(r, t=END):
    return row(r['history'], t)['water_pl']


def differing(r, c):
    a, b = tags(r), tags(c)
    return None if set(a) != set(b) else sum(1 for x in a if a[x] != b[x])


def mechanism(a, r):
    k, lock = ARMS[a]
    bad = []
    if row(r['history'], END)['cells'] != 128 or r['rounds'] != 1:
        bad.append('cells')
    if abs(r['k'] - k) > 1e-12 or r['lock'] != lock or r['rate'] != 1. or tuple(r['radial']) != (3, 4):
        bad.append('settings')
    if {len(x['mother']) for x in r['axes']} - {3, 4} or any(x['cos'] <= .99 for x in r['axes']):
        bad.append('axes')
    log = r['lock_log']
    if len(log) != len(r['history']):
        bad.append('lock records')
    if lock and max(x['gain'] for x in log) > 1e-12:
        bad.append(('polarity gained under the lock', max(x['gain'] for x in log)))
    if not lock and sum(x['held'] for x in log):
        bad.append('lock acted without being set')
    return bad


def fmt(x, n=2):
    return None if x is None else round(float(x), n)


def main():
    runs = {(a, k): load(OUT / 'runs' / f'{a}-early-{k}.json') for a in ARMS for k in SEEDS}
    ctrl = {k: load(CTRL / f'early128-early-{k}.json') for k in SEEDS}
    print('runs present', sum(r is not None for r in runs.values()), 'finished', sum(done(r) for r in runs.values()),
          'good', sum(good(r) for r in runs.values()), 'of', len(runs), 'control runs finished', sum(done(c) for c in ctrl.values()),
          'body on the surface', sorted(f'{a}-{k}' for (a, k), r in runs.items() if done(r) and r['surface_area_max'] > 0.))
    for (a, k), r in runs.items():
        if done(r) and mechanism(a, r):
            print('MECHANISM MISMATCH', a, k, mechanism(a, r))
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    whole = all(done(c) for c in ctrl.values())
    R = lambda a: [runs[a, k] for k in SEEDS]
    four = lambda xs: sum(bool(x) for x in xs) >= 4
    reach = lambda xs, n: four(x is not None and x >= n for x in xs)
    at64 = lambda a: [n_inner(r, when_cells(r, 64)) for r in R(a)]
    at128 = lambda a: [n_inner(r, when_cells(r, 128)) for r in R(a)]
    got = dict.fromkeys(P)
    got['E1'] = all(good(r) for r in runs.values())
    if full['k15']:
        got['E2'] = reach([n_inner(r, T32) for r in R('k15')], 12)
        got['E4'] = reach(at64('k15'), 12)
        got['E5'] = reach(at128('k15'), 16)
        if whole:
            ch = [differing(r, ctrl[k]) for r, k in zip(R('k15'), SEEDS)]
            print('k15: cells with an end label different from the control', ch)
            got['E14'] = four(c is not None and c <= 8 for c in ch)
    if full['k10']:
        got['E3'] = reach(at64('k10'), 12)
    if full['lock']:
        got['E6'] = reach(at64('lock'), 12)
        got['E12'] = reach([classes_at(r, when_cells(r, 128))[1] for r in R('lock')], 5)
    if full['lock_k10']:
        got['E7'] = reach(at64('lock_k10'), 12)
    if full['lock_k15']:
        rs = R('lock_k15')
        got['E8'] = reach(at64('lock_k15'), 12)
        got['E9'] = reach(at128('lock_k15'), 16)
        got['E10'] = reach([n_inner(r, END) for r in rs], 12)
        if full['k15']:
            got['E11'] = four(None not in (x, y) and x > y for x, y in zip(at128('lock_k15'), at128('k15')))
        if whole:
            ratio = [water(r) / water(ctrl[k]) for r, k in zip(rs, SEEDS)]
            print('lock_k15: end water over the control', [fmt(x, 3) for x in ratio])
            got['E13'] = all(x >= .95 for x in ratio)
        side = [shell(r, END)['icm_side_cos'] if shell(r, END) else None for r in rs]
        got['E15'] = four(end_classes(r)[0] >= 16 and c is not None and c <= -.5 for r, c in zip(rs, side))
        got['E16'] = four(end_classes(r)[1] >= 2 and end_classes(r)[2] >= 2 for r in rs)
    describe(runs, ctrl, full, whole)
    report(got)


def describe(runs, ctrl, full, whole):
    print('\n--- unscored ---')
    groups = ([('control', [ctrl[k] for k in SEEDS])] if whole else []) + [(a, [runs[a, k] for k in SEEDS]) for a in ARMS if full[a]]
    for a in ARMS:
        if not full[a]:
            print(a, 'incomplete:', [(k, None if runs[a, k] is None else runs[a, k]['reached']) for k in SEEDS])
    for a, rs in groups:
        print(f'\n{a}: end water', [fmt(water(r), 1) for r in rs], 'peak inner', [max(h['inner'] for h in r['history']) for r in rs],
              'rejected steps', [r.get('rejected_steps') for r in rs])

        def line(title, ts):
            sh = [shell(r, t) for r, t in zip(rs, ts)]
            cl = [classes_at(r, t) for r, t in zip(rs, ts)]
            print(f'  {title}: t', ts, 'cells', [row(r['history'], t)['cells'] if t is not None else None for r, t in zip(rs, ts)],
                  'water', [fmt(water(r, t), 0) if t is not None else None for r, t in zip(rs, ts)],
                  'inner', [n_inner(r, t) for r, t in zip(rs, ts)], 'ICM-class', [c[0] for c in cl], 'ICM-class with an outside face', [c[1] for c in cl])
            print('     apolar cells / apolar with an outside face', [(row(r['history'], t)['apolar'], row(r['history'], t)['apolar_outer'])
                                                                     if t is not None else None for r, t in zip(rs, ts)],
                  'outer thickness median um', [fmt(s['thickness_median_um'], 1) if s else None for s in sh],
                  'side cos', [fmt(s['icm_side_cos']) if s else None for s in sh],
                  'ICM share of the outside surface', [fmt(s['icm_surface_share'], 3) if s else None for s in sh])
        line('32 cells (t 9.125)', [T32 if row(r['history'], T32) else None for r in rs])
        line('first 64 cells', [when_cells(r, 64) for r in rs])
        line('first 128 cells', [when_cells(r, 128) for r in rs])
        line('end', [END] * len(rs))
        print('  end: ICM-class / NANOG / GATA6', [end_classes(r) for r in rs],
              'all cells NANOG / GATA6', [(list(tags(r).values()).count(1), list(tags(r).values()).count(-1)) for r in rs],
              'cavity depth', [fmt(next((c.get('depth') for c in reversed(r['cavity']) if abs(c['t'] - END) < 1e-9), None)) for r in rs])
        if a != 'control':
            print('  lock: polarity rises held', [sum(x['held'] for x in r['lock_log']) for r in rs],
                  'largest polarity gain of an ICM-class cell in one step', [fmt(max(x['gain'] for x in r['lock_log']), 3) for r in rs],
                  'most ICM-class cells with an outside face at one step', [max(x['icm_outer'] for x in r['lock_log']) for r in rs])
            if whole:
                print('  cells with an end label different from the control', [differing(r, ctrl[k]) for r, k in zip(rs, SEEDS)],
                      'end water over the control', [fmt(water(r) / water(ctrl[k]), 3) for r, k in zip(rs, SEEDS)])


def report(got):
    got = {k: (None if v is None else bool(v)) for k, v in got.items()}
    scored = {k: v for k, v in got.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    summary = load(OUT / 'summary.json')
    print('\noutcomes', got)
    print('scored', len(scored), 'on the forecast side', sum((P[k] >= .5) == v for k, v in scored.items()), 'Brier', brier)
    if summary is not None:
        same = summary['outcomes'] == got and (brier is None or abs(summary['brier'] - brier) < 1e-12)
        print('summary.json', 'MATCH' if same else 'MISMATCH', summary['outcomes'])


if __name__ == '__main__':
    main()
