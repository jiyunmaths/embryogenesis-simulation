"""Independent check of trophectoderm-pump-seal-v1.  Written before any outcome was read.

Reads the run files and oriented-division-v1's radial_polar runs directly and imports nothing from the study.
Recomputes, with its own code: completeness; the replay of the chassis; the cavity origin (first accepted body
promotion) and its classes; the first opening; label changes from the control at the end (matched by address); inner
cells at the marks and at equal cavity volume; the end water; every forecast and the Brier score.  Checks from the saved records that the classes
the study used at each water step are those of the cells at the step start (a daughter takes its mother's), for the
key counts, the classes of every opening and closing event and of every promotion.  Compares with summary.json.
Reports, unscored: how far identity and position keys differ at pump onset, origin classes and positions, opening
times, inner and ICM-class inner cells, cavity depth, the ICM side and the lining of the cavity at the middle and the
end, label changes at 64 cells, the middle and the end, and the end water.
"""
import json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'trophectoderm-pump-seal-v1', B / 'oriented-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = ('pos', 'te_pump', 'te_seal', 'te_both', 'pos_seal')
NEW = ('te_pump', 'te_seal', 'te_both', 'pos_seal')
CLOCKS = ('early', 'supply')
P = dict(M1=.80, M2=.80, M3=.85, M4=.20, M5=.55, M6=.75, M7=.80, M8=.30, M9=.07, M10=.15, M11=.55, M12=.30, M13=.75)
T32, T44, T64, MID, END = 9.125, 12.125, 18.625, 28.125, 34.5
MARKS = (T32, T44, T64, MID, END)
CUT = .4


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r) or not r.get('layer_aligned') or not r.get('built') or r['built'] != r.get('water_steps') or len(r.get('lining', [])) != r['built']:
        return False
    led = r['ledger']
    return not r['status'] and led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9    # the surface flag is reported apart


def row(rows, t):
    hit = [x for x in rows if abs(x['t'] - t) < 1e-9]
    return hit[0] if hit else None


def kind(u, v):
    return 'T' if (u > CUT and u > v) else ('I' if (v > CUT and v > u) else 'U')


def letters_at(r, t):
    """{address: class} at the snapshot at t, from the saved class string."""
    s = row(r['layer_steps'], t)
    return None if s is None else dict(zip(s['addresses'], s['cls']))


def own(lets, a):
    """The class of a cell, or of its mother if it was born at this step."""
    return lets[a] if a in lets else lets.get(a[:-1])


def step_start(r, t):
    """The snapshot time before the step that contains time t (a water event inside a step) or ends at t."""
    times = [s['t'] for s in r['layer_steps']]
    after = next(i for i, x in enumerate(times) if x >= t - 1e-9)
    return times[after - 1], times[after]


def check_records(r):
    """The classes the study saved for each water step, event and promotion match the cells' saved classes."""
    bad = []
    for k in r['key_trace']:
        t0, t1 = step_start(r, k['t'])
        prev, now = letters_at(r, t0), row(r['layer_steps'], t1)['addresses']
        lets = [own(prev, a) for a in now]
        if (lets.count('T'), lets.count('I'), lets.count('U')) != (k['te'], k['icm'], k['un']):
            bad.append(('key', k['t']))
    for e in r['lens_events']:
        t0, _ = step_start(r, e['t'])
        prev = letters_at(r, t0)
        if ''.join(sorted(own(prev, a) for a in e['pair'])) != e['cls']:
            bad.append(('event', e['t']))
    for p in r['promotions']:
        lets = letters_at(r, p['t'])
        if lets is None or ''.join(sorted(own(lets, a) for a in p['pair'])) != p['cls']:
            bad.append(('promotion', p['t']))
    return bad


def origin(r):
    return next((p for p in r['promotions'] if p['accepted']), None)


def opened(r):
    return next((e for e in r['lens_events'] if e['event'] == 'open'), None)


def inner(r, t):
    return row(r['history'], t)['inner']


def inner_when(r, v):
    """Inner cells at the first saved step whose cavity water is at least v pL."""
    for h in r['history']:
        if h['water_pl'] >= v:
            return h['inner']
    return None


def water(r, t=END):
    return row(r['history'], t)['water_pl']


def labels(r, t):
    c = row(r['cells'], t)
    return dict(zip(c['addresses'], c['labels']))


def changes(a, b, t):
    x, y = labels(a, t), labels(b, t)
    return None if set(x) != set(y) else sum(x[c] != y[c] for c in x)


def icm_inner(r, t):
    c = row(r['layer_cells'], t)
    return sum(kind(u, v) == 'I' and i for u, v, i in zip(c['u'], c['v'], c['inner']))


def same_as_old(r, o):
    if not done(r) or not done(o):
        return False
    for t in MARKS:
        a, b = row(r['cells'], t), row(o['cells'], t)
        if a is None or b is None or a['addresses'] != b['addresses'] or a['labels'] != b['labels'] or list(a['inner']) != list(b['inner']):
            return False
    return abs(water(r) - water(o)) <= .01


def lining(r, t):
    x = row(r['lining'], t)
    return None if x is None or not x['bodies'] else max(x['bodies'], key=lambda b: b['water'])


def fmt(x, n=3):
    return None if x is None else round(float(x), n)


def main():
    runs = {(a, c, k): load(OUT / 'runs' / f'{a}-{c}-{k}.json') for a in ARMS for c in CLOCKS for k in SEEDS}
    old = {(c, k): load(OLD / f'radial_polar-{c}-{k}.json') for c in CLOCKS for k in SEEDS}
    print('runs present', sum(r is not None for r in runs.values()), 'finished', sum(done(r) for r in runs.values()),
          'good', sum(good(r) for r in runs.values()), 'of', len(runs),
          'body on the surface', sorted(f'{a}-{c}-{k}' for (a, c, k), r in runs.items() if done(r) and r['surface_area_max'] > 0.))
    for key, r in runs.items():
        if done(r):
            bad = check_records(r)
            if bad:
                print('RECORD MISMATCH', key, bad[:5], len(bad))
    full = {(a, c): all(done(runs[a, c, k]) for k in SEEDS) for a in ARMS for c in CLOCKS}
    got = dict.fromkeys(P)
    got['M1'] = all(good(r) for r in runs.values())
    R = lambda a, c: [runs[a, c, k] for k in SEEDS]
    four = lambda xs: sum(bool(x) for x in xs) >= 4
    three = lambda xs: sum(bool(x) for x in xs) >= 3
    if all(full['pos', c] for c in CLOCKS):
        rep = {c: [same_as_old(r, old[c, k]) for r, k in zip(R('pos', c), SEEDS)] for c in CLOCKS}
        print('replay', rep)
        got['M2'] = all(x for c in CLOCKS for x in rep[c])
    has_icm = lambda o: o is not None and 'I' in o['cls']
    if full['te_both', 'supply']:
        got['M3'] = four(has_icm(origin(r)) for r in R('te_both', 'supply'))
    if full['te_both', 'early']:
        got['M4'] = three(has_icm(origin(r)) for r in R('te_both', 'early'))
    if full['te_seal', 'early'] and full['pos_seal', 'early']:
        got['M5'] = three(origin(x) is not None and origin(y) is not None and set(origin(x)['pair']) == set(origin(y)['pair'])
                          for x, y in zip(R('te_seal', 'early'), R('pos_seal', 'early')))
    same_origin = lambda x, y: origin(x) is not None and origin(y) is not None and set(origin(x)['pair']) == set(origin(y)['pair'])
    if full['pos', 'supply'] and full['te_pump', 'supply']:
        got['M6'] = four(same_origin(x, y) and changes(x, y, END) == 0 for x, y in zip(R('pos', 'supply'), R('te_pump', 'supply')))
    if full['pos', 'early'] and full['te_pump', 'early']:
        got['M7'] = four(opened(x) is not None and opened(y) is not None and opened(y)['t'] - opened(x)['t'] >= .02
                         for x, y in zip(R('pos', 'early'), R('te_pump', 'early')))
    if full['pos', 'supply'] and full['te_both', 'supply']:
        pairs = list(zip(R('pos', 'supply'), R('te_both', 'supply')))
        got['M8'] = four(origin(x) is not None and origin(y) is not None and origin(x)['depth'] is not None and origin(y)['depth'] is not None
                         and origin(y)['depth'] < origin(x)['depth'] for x, y in pairs)
        got['M10'] = four(inner_when(x, 270.) is not None and inner_when(y, 270.) is not None and inner_when(y, 270.) - inner_when(x, 270.) >= 3
                          for x, y in pairs)
    if all(full[a, c] for a in NEW for c in CLOCKS):
        got['M9'] = any(four(inner(r, END) >= 8 for r in R(a, c)) for a in NEW for c in CLOCKS)
    if full['pos', 'supply'] and all(full[a, 'supply'] for a in NEW):
        got['M11'] = all(four(changes(x, y, END) == 0 for x, y in zip(R('pos', 'supply'), R(a, 'supply'))) for a in NEW)
    if full['pos', 'early'] and full['te_both', 'early']:
        got['M12'] = three(changes(x, y, END) is None or changes(x, y, END) > 0 for x, y in zip(R('pos', 'early'), R('te_both', 'early')))
    if all(full[a, c] for a in ARMS for c in CLOCKS):
        got['M13'] = all(four(abs(water(y) / water(x) - 1.) <= .01 for x, y in zip(R('pos', c), R(a, c))) for a in NEW for c in CLOCKS)
    describe(runs, full)
    report(got)


def describe(runs, full):
    print('\n--- unscored ---')
    for c in CLOCKS:
        for a in ARMS:
            if not full[a, c]:
                print(a, c, 'incomplete')
                continue
            rs = [runs[a, c, k] for k in SEEDS]
            ctrl = [runs['pos', c, k] for k in SEEDS]
            on = [r['key_trace'][0] for r in rs]
            print(f'\n{a} {c}')
            print('  onset t', [x['t'] for x in on], 'TE/ICM/U', [(x['te'], x['icm'], x['un']) for x in on],
                  'TE inner', [x['te_inner'] for x in on], 'non-TE outer', [x['nonte_outer'] for x in on],
                  'pump differ share', [fmt(x['pump_differ'] / x['pump_position']) for x in on])
            print('  first open', [(fmt(opened(r)['t']), opened(r)['cls'], opened(r)['kind']) if opened(r) else None for r in rs])
            print('  origin', [(fmt(origin(r)['t']), origin(r)['cls'], origin(r)['outer'], fmt(origin(r)['depth'])) if origin(r) else None for r in rs])
            print('  opened contacts', [sum(e['event'] == 'open' for e in r['lens_events']) for r in rs],
                  'promotions', [sum(p['accepted'] for p in r['promotions']) for r in rs])
            for t in MARKS:
                print(f'  t {t}: inner', [inner(r, t) for r in rs], 'ICM-class inner', [icm_inner(r, t) for r in rs])
            for t in (T64, MID, END):
                print(f'  t {t}: depth', [fmt(row(r['cavity'], t).get('depth')) if row(r['cavity'], t) else None for r in rs])
            for t in (MID, END):
                ln = [lining(r, t) for r in rs]
                print(f'  t {t}: ICM side cos', [fmt(x['icm_cos'], 2) if x else None for x in ln],
                      'lining T/I/U', [tuple(x['lining'][y] for y in 'TIU') if x else None for x in ln],
                      'ICM lining area', [fmt(x['area']['I'], 2) if x else None for x in ln])
            print('  end water', [fmt(water(r), 1) for r in rs])
            print('  inner at 150 pL', [inner_when(r, 150.) for r in rs], 'at 270 pL', [inner_when(r, 270.) for r in rs])
            if a != 'pos' and full['pos', c]:
                print('  changed labels vs pos at 64 / mid / end', [(changes(x, y, T64), changes(x, y, MID), changes(x, y, END)) for x, y in zip(ctrl, rs)])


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
