"""Independent check of oriented-division-v1.  Written before any outcome was read.

Reads the run files and the pump-capacity-v1 early controls directly, recomputes every statistic and forecast with
its own code, and compares with summary.json.  Imports nothing from the study.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'oriented-division-v1', B / 'pump-capacity-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
PAIRS = [('none', 'early'), ('tilt03', 'early'), ('tilt1', 'early'), ('radial', 'early'), ('radial_polar', 'early'),
         ('radial', 'supply'), ('radial_polar', 'supply')]
P = dict(R1=.35, R2=.90, R3=.75, R4=.25, R5=.60, R6=.45, R7=.30, R8=.35, R9=.35, R10=.45, R11=.65, R12=.45, R13=.65, R14=.40)
T32, T44, T64, MID, END = 9.125, 12.125, 18.625, 28.125, 34.5


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r):
        return False
    led = r['ledger']
    return (not r['status'] and led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)


def snap(r, t):
    return [c for c in r['cells'] if abs(c['t'] - t) < 1e-9][0]


def row(r, t):
    return [h for h in r['history'] if abs(h['t'] - t) < 1e-9][0]


def n_inner(r, t=END):
    return sum(1 for x in snap(r, t)['inner'] if x)


def n_high(r):
    return sum(1 for x in snap(r, END)['labels'] if x == 1)


def last(r):
    return [c for c in r['cavity'] if abs(c['t'] - END) < 1e-9][-1]


def sided(r):
    c = last(r)
    cos = c.get('inner_side_cos')
    return n_inner(r) >= 8 and cos is not None and cos <= -.5 and c.get('depth', 0.) >= .15


def at_16(r):
    rows = [h['inner'] for h in r['history'] if h['cells'] == 16]
    return rows[-1] if rows else None


def inner_fates(r):
    c = snap(r, END)
    return sum(1 for i, x in zip(c['inner'], c['labels']) if i and x == 1), sum(1 for i, x in zip(c['inner'], c['labels']) if i and x == -1)


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {(a, c, k): load(OUT / 'runs' / f'{a}-{c}-{k}.json') for a, c in PAIRS for k in SEEDS}
    old = {k: load(OLD / f'early-control-{k}.json') for k in SEEDS}
    print('run | complete and clean | reached | wall s | rejected steps | biased divisions | mean radial cosine before, after | error')
    for (a, c, k), r in runs.items():
        ax = (r or {}).get('axes') or []
        mean = lambda f: round(sum(x[f] for x in ax) / len(ax), 3) if ax else None
        print(f'{a}-{c}-{k}', '|', good(r), '|', r and r['reached'], '|', r and round(r.get('wall', 0)), '|', r and r.get('rejected_steps'),
              '|', len(ax), '|', mean('model_cos'), mean('cos'), '|', (r or {}).get('error', '')[:120])
    full = {p: all(done(runs[(*p, k)]) for k in SEEDS) for p in PAIRS}
    o = dict.fromkeys(P)
    o['R1'] = all(good(r) for r in runs.values())
    R = lambda a, c='early': [runs[a, c, k] for k in SEEDS]
    print('\npair | inner at 16 cells | inner at 9.125, 12.125, 18.625, 28.125, end | peak | unequal divisions in rounds 4-5 | opened | NANOG-high'
          ' | inner NANOG-high, GATA6-high at end | water pL | depth | side cosine | near, far um | one-sided')
    for a, c in PAIRS:
        if not full[a, c]:
            print(a, c, 'incomplete')
            continue
        rs = R(a, c)
        print(f'{a}-{c}', '|', [at_16(r) for r in rs], '|', [[n_inner(r, t) for r in rs] for t in (T32, T44, T64, MID, END)], '|',
              [max(h['inner'] for h in r['history']) for r in rs], '|',
              [sum(1 for d in r['divisions'] if d['share'] < .25 and len(d['mother']) in (3, 4)) for r in rs], '|',
              [min(r['opened']) if r['opened'] else None for r in rs], '|', [n_high(r) for r in rs], '|', [inner_fates(r) for r in rs], '|',
              [round(row(r, END)['water_pl'], 1) for r in rs], '|', [round(last(r).get('depth', 0.), 3) for r in rs], '|',
              [None if last(r).get('inner_side_cos') is None else round(last(r)['inner_side_cos'], 2) for r in rs], '|',
              [(round(last(r)['near_um'], 1), round(last(r)['far_um'], 1)) if 'near_um' in last(r) else None for r in rs], '|', [sided(r) for r in rs])
    four = lambda xs, n: sum(1 for x in xs if x >= n) >= 4
    def equal(r, b):
        x, y = snap(r, END), snap(b, END)
        return x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
    if full['none', 'early']:
        o['R2'] = all(equal(runs['none', 'early', k], old[k]) for k in SEEDS)
    if full['radial', 'early']:
        at32 = [n_inner(r, T32) for r in R('radial')]
        o['R3'], o['R14'] = four(at32, 8), four(at32, 17)
        o['R6'] = four([n_inner(r, T64) for r in R('radial')], 8)
        o['R7'] = four([n_inner(r) for r in R('radial')], 8)
        o['R13'] = all(r['opened'] and min(r['opened']) <= 12. for r in R('radial'))
    if full['tilt03', 'early']:
        o['R4'] = four([n_inner(r, T32) for r in R('tilt03')], 8)
    if full['tilt1', 'early']:
        o['R5'] = four([n_inner(r, T32) for r in R('tilt1')], 8)
    if full['radial_polar', 'early']:
        o['R8'] = four([n_inner(r) for r in R('radial_polar')], 8)
    if full['radial', 'early'] and full['radial_polar', 'early']:
        o['R9'] = sum(1 for x, y in zip(R('radial_polar'), R('radial')) if n_inner(x) > n_inner(y)) >= 4
    if full['radial', 'supply']:
        o['R10'] = four([n_inner(r) for r in R('radial', 'supply')], 12)
    if all(full.values()):
        o['R11'] = not any(sum(1 for r in R(a, c) if sided(r)) >= 4 for a, c in PAIRS)
    if full['none', 'early'] and full['radial', 'early']:
        o['R12'] = sum(1 for x, y in zip(R('radial'), R('none')) if abs(n_high(x) - n_high(y)) <= 3) >= 4
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    print('\nforecast | probability | outcome | summary.json')
    for k in P:
        print(k, '|', P[k], '|', o[k], '|', s['outcomes'][k])
    print('Brier', brier, 'summary', s['brier'], '| on the forecast side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    same = o == s['outcomes'] and (brier is None) == (s['brier'] is None) and (brier is None or abs(brier - s['brier']) < 1e-12)
    for a, c in PAIRS:
        if full[a, c]:
            st = s['stats'][f'{a}-{c}']
            same = same and st['inner_end'] == [n_inner(r) for r in R(a, c)] and st['inner_32'] == [n_inner(r, T32) for r in R(a, c)] \
                and st['inner_16'] == [at_16(r) for r in R(a, c)]
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
