"""Independent check of inner-retention-volume-v1.  Written before any outcome was read.

Reads the run files and oriented-division-v1's radial_polar-supply runs directly and imports nothing from the study.
Recomputes, with its own code: completeness; the replay of the chassis; inner cells at the end and at equal cavity
volume; the lineage share of inner cells kept (from the saved per-step inner flags, daughters matched by address
prefix); the rate test; label changes; every forecast and the Brier score.  Checks the mechanism from the saved
histories: after a hold the water stays constant and sits just above the hold volume; the half-rate arm fills at
half the rate; the 128-cell arm ends with 128 cells.  Compares with summary.json.  Reports, unscored: inner cells
and lineage shares at each volume and at the end, the time each volume is reached, cavity pressure, embryo radius
and outer-cell thickness at each volume, where the ICM-class cells are, and the end water.
"""
import json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'inner-retention-volume-v1', B / 'oriented-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = dict(grow=None, hold50=50., hold150=150., hold270=270., half=None, grow128=None)
P = dict(N1=.70, N2=.85, N3=.92, N4=.45, N5=.65, N6=.80, N7=.70, N8=.80, N9=.60, N10=.75, N11=.85)
MARKS = (9.125, 12.125, 18.625, 28.125, 34.5)
END, V0 = 34.5, 10.


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r, hold):
    if not done(r) or r['status'] or not r.get('layer_aligned') or not r.get('water_steps') or len(r.get('shell', [])) != r['water_steps']:
        return False
    led = r['ledger']
    return led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9 and (r['held_from'] is not None) == (hold is not None)


def row(rows, t):
    hit = [x for x in rows if abs(x['t'] - t) < 1e-9]
    return hit[0] if hit else None


def when(r, v):
    for h in r['history']:
        if h['water_pl'] >= v:
            return h['t']
    return None


def n_inner(r, t):
    return None if t is None else row(r['history'], t)['inner']


def share_kept(r, t0, t1):
    if t0 is None or t1 is None:
        return None
    a, b = row(r['layer_steps'], t0), row(r['layer_steps'], t1)
    start = [x for x, flag in zip(a['addresses'], a['inner']) if flag == '1']
    later = list(zip(b['addresses'], b['inner']))
    parts = []
    for x in start:
        line = [flag == '1' for y, flag in later if y[:len(x)] == x]
        if line:
            parts.append(sum(line) / len(line))
    return float(np.mean(parts)) if parts else None


def tags(r, t=END):
    c = row(r['cells'], t)
    return dict(zip(c['addresses'], c['labels']))


def same_as_old(r, o):
    if not done(r) or not done(o):
        return False
    for t in MARKS:
        a, b = row(r['cells'], t), row(o['cells'], t)
        if a is None or b is None or a['addresses'] != b['addresses'] or a['labels'] != b['labels'] or list(a['inner']) != list(b['inner']):
            return False
    return abs(row(r['history'], END)['water_pl'] - row(o['history'], END)['water_pl']) <= .01


def mechanism(a, r):
    """Bookkeeping of the arm's change, from the saved history (returns a list of failures)."""
    bad = []
    hold = ARMS[a]
    if hold is not None:
        later = [h['water_pl'] for h in r['history'] if h['t'] > r['held_from'] + r['step'] + 1e-9]
        if not later or max(later) - min(later) > .05 or not hold <= later[0] < hold + 35. * r['step']:      # at most one step's fill above the hold
            bad.append(('plateau', later[:1], later[-1:]))
    if a == 'grow128' and row(r['history'], END)['cells'] != 128:
        bad.append('cells')
    if a != 'grow128' and row(r['history'], END)['cells'] != 64:
        bad.append('cells')
    return bad


def fmt(x, n=2):
    return None if x is None else round(float(x), n)


def main():
    runs = {(a, k): load(OUT / 'runs' / f'{a}-supply-{k}.json') for a in ARMS for k in SEEDS}
    old = {k: load(OLD / f'radial_polar-supply-{k}.json') for k in SEEDS}
    print('runs present', sum(r is not None for r in runs.values()), 'finished', sum(done(r) for r in runs.values()),
          'good', sum(good(r, ARMS[a]) for (a, k), r in runs.items()), 'of', len(runs),
          'body on the surface', sorted(f'{a}-{k}' for (a, k), r in runs.items() if done(r) and r['surface_area_max'] > 0.))
    for (a, k), r in runs.items():
        if done(r) and mechanism(a, r):
            print('MECHANISM MISMATCH', a, k, mechanism(a, r))
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    R = lambda a: [runs[a, k] for k in SEEDS]
    four = lambda xs: sum(bool(x) for x in xs) >= 4
    got = dict.fromkeys(P)
    got['N1'] = all(good(r, ARMS[a]) for (a, k), r in runs.items())
    if full['grow']:
        rep = [same_as_old(r, old[k]) for r, k in zip(R('grow'), SEEDS)]
        print('replay', rep)
        got['N2'] = all(rep)
    end = lambda a: [n_inner(r, END) for r in R(a)]
    if full['grow'] and full['hold150']:
        got['N3'] = four(y - x >= 6 for x, y in zip(end('grow'), end('hold150')))
        got['N10'] = four(set(tags(x)) == set(tags(y)) and all(tags(x)[c] == tags(y)[c] for c in tags(x)) for x, y in zip(R('grow'), R('hold150')))
    if full['hold150']:
        got['N4'] = four((share_kept(r, r['held_from'], END) or 0.) >= .75 for r in R('hold150'))
    if full['hold50']:
        got['N5'] = four(n >= 15 for n in end('hold50'))
    if full['grow'] and full['hold270']:
        got['N6'] = four(y - x >= 4 for x, y in zip(end('grow'), end('hold270')))
    if full['grow'] and full['half']:
        flags = []
        for x, y in zip(R('grow'), R('half')):
            t = when(y, 150.)
            h, v, s = n_inner(y, t), n_inner(x, when(x, 150.)), n_inner(x, t)
            flags.append(None not in (h, v, s) and abs(h - v) < abs(h - s))
        got['N7'] = four(flags)
    if full['grow'] and full['grow128']:
        pairs = [(share_kept(x, when(x, V0), when(x, 270.)), share_kept(y, when(y, V0), when(y, 270.))) for x, y in zip(R('grow'), R('grow128'))]
        got['N8'] = four(a is not None and b is not None and b > a for a, b in pairs)
    if full['grow128']:
        got['N9'] = four(n >= 12 for n in end('grow128'))
    if full['grow'] and full['grow128']:
        got['N11'] = four(b > 2 * a for a, b in zip(end('grow'), end('grow128')))
    describe(runs, full)
    report(got)


def describe(runs, full):
    print('\n--- unscored ---')
    for a in ARMS:
        if not full[a]:
            print(a, 'incomplete')
            continue
        rs = [runs[a, k] for k in SEEDS]
        print(f'\n{a}: end water', [fmt(row(r['history'], END)['water_pl'], 1) for r in rs], 'cells', [row(r['history'], END)['cells'] for r in rs],
              'held from', [r['held_from'] for r in rs])
        for v in (V0, 50., 150., 270., 400.):
            ts = [when(r, v) for r in rs]
            sh = [row(r['shell'], t) if t is not None else None for r, t in zip(rs, ts)]
            sh = [s if s and s.get('body') else None for s in sh]
            print(f'  at {v:g} pL: t', ts, 'inner', [n_inner(r, t) for r, t in zip(rs, ts)],
                  'kept', [fmt(share_kept(r, when(r, V0), t)) for r, t in zip(rs, ts)],
                  'pressure Pa', [fmt(s['pressure_pa'], 0) if s else None for s in sh],
                  'thickness median/low um', [(fmt(s['thickness_median_um'], 1), fmt(s['thickness_low_um'], 1)) if s else None for s in sh])
            print('     ICM-class cells / exposed / free share of their surface / share of lining / side cos',
                  [(s['icm'], s['icm_exposed'], fmt(s['icm_free_share']), fmt(s['icm_lining_share']), fmt(s['icm_side_cos'])) if s else None for s in sh])
        sh = [row(r['shell'], END) for r in rs]
        print('  end: inner', [n_inner(r, END) for r in rs], 'kept from 10 pL', [fmt(share_kept(r, when(r, V0), END)) for r in rs],
              'kept from hold', [fmt(share_kept(r, r['held_from'], END)) if r['held_from'] is not None else None for r in rs],
              'pressure Pa', [fmt(s['pressure_pa'], 0) if s and s.get('body') else None for s in sh],
              'thickness median/low um', [(fmt(s['thickness_median_um'], 1), fmt(s['thickness_low_um'], 1)) if s and s.get('body') else None for s in sh])
        print('     ICM-class cells / exposed / free share of their surface / share of lining / side cos',
              [(s['icm'], s['icm_exposed'], fmt(s['icm_free_share']), fmt(s['icm_lining_share']), fmt(s['icm_side_cos'])) if s and s.get('body') else None for s in sh])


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
