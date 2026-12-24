"""Independent check of polar-inheritance-v1.  Written before any outcome was read.

Reads the run files and the pump-capacity-v1 early controls directly, recomputes every statistic and forecast with
its own code, and compares with summary.json.  Imports nothing from the study.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'polar-inheritance-v1', B / 'pump-capacity-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
PAIRS = [('none', 'early'), ('inherit', 'early'), ('tension', 'early'), ('both', 'early'), ('strong', 'early'), ('both', 'supply')]
P = dict(Q1=.50, Q2=.85, Q3=.60, Q4=.20, Q5=.35, Q6=.45, Q7=.25, Q8=.35, Q9=.60, Q10=.75, Q11=.55, Q12=.35)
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


def apolar_inner(r, t):
    """Of the inner cells at t, how many have polarity below one half."""
    c = snap(r, t)
    return sum(1 for i, p in zip(c['inner'], c['polarity']) if i and p < .5)


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {(a, c, k): load(OUT / 'runs' / f'{a}-{c}-{k}.json') for a, c in PAIRS for k in SEEDS}
    old = {k: load(OLD / f'early-control-{k}.json') for k in SEEDS}
    print('run | complete and clean | reached | wall s | rejected steps | polarity aligned | error')
    for (a, c, k), r in runs.items():
        print(f'{a}-{c}-{k}', '|', good(r), '|', r and r['reached'], '|', r and round(r.get('wall', 0)), '|', r and r.get('rejected_steps'),
              '|', r and r.get('polarity_aligned'), '|', (r or {}).get('error', '')[:120])
    full = {p: all(done(runs[(*p, k)]) for k in SEEDS) for p in PAIRS}
    o = dict.fromkeys(P)
    o['Q1'] = all(good(r) for r in runs.values())
    R = lambda a, c='early': [runs[a, c, k] for k in SEEDS]
    print('\npair | cells at 9.125 | inner at 9.125, 12.125, 18.625, 28.125, end | peak | apolar at 9.125 | apolar inner at 18.625 | apolar outer at 18.625, end'
          ' | unequal divisions | opened | NANOG-high | water pL | depth | side cosine | near, far um | one-sided')
    for a, c in PAIRS:
        if not full[a, c]:
            print(a, c, 'incomplete')
            continue
        rs = R(a, c)
        print(f'{a}-{c}', '|', [row(r, T32)['cells'] for r in rs], '|', [[n_inner(r, t) for r in rs] for t in (T32, T44, T64, MID, END)], '|',
              [max(h['inner'] for h in r['history']) for r in rs], '|', [row(r, T32)['apolar'] for r in rs], '|', [apolar_inner(r, T64) for r in rs], '|',
              [row(r, T64)['apolar_outer'] for r in rs], [row(r, END)['apolar_outer'] for r in rs], '|',
              [sum(1 for d in r['divisions'] if d['share'] < .25 and d['polarity'] >= .5) for r in rs], '|',
              [min(r['opened']) if r['opened'] else None for r in rs], '|', [n_high(r) for r in rs], '|', [round(row(r, END)['water_pl'], 1) for r in rs], '|',
              [round(last(r).get('depth', 0.), 3) for r in rs], '|',
              [None if last(r).get('inner_side_cos') is None else round(last(r)['inner_side_cos'], 2) for r in rs], '|',
              [(round(last(r)['near_um'], 1), round(last(r)['far_um'], 1)) if 'near_um' in last(r) else None for r in rs], '|', [sided(r) for r in rs])
    four = lambda xs, n: sum(1 for x in xs if x >= n) >= 4
    def equal(r, b):
        x, y = snap(r, END), snap(b, END)
        return x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
    if full['none', 'early']:
        o['Q2'] = all(equal(runs['none', 'early', k], old[k]) for k in SEEDS)
    if full['none', 'early'] and full['inherit', 'early']:
        o['Q3'] = sum(1 for x, y in zip(R('inherit'), R('none')) if abs(n_inner(x, T64) - n_inner(y, T64)) <= 2) >= 4
    if full['tension', 'early']:
        o['Q4'] = four([n_inner(r, T32) for r in R('tension')], 8)
    if full['both', 'early']:
        o['Q5'] = four([n_inner(r, T32) for r in R('both')], 8)
        o['Q7'] = four([n_inner(r) for r in R('both')], 8)
        o['Q10'] = all(r['opened'] and min(r['opened']) <= 12. for r in R('both'))
    if full['strong', 'early']:
        o['Q6'] = four([n_inner(r, T32) for r in R('strong')], 8)
        o['Q8'] = four([n_inner(r) for r in R('strong')], 8)
    if all(full.values()):
        o['Q9'] = not any(sum(1 for r in R(a, c) if sided(r)) >= 4 for a, c in PAIRS)
    if full['none', 'early'] and full['both', 'early']:
        o['Q11'] = sum(1 for x, y in zip(R('both'), R('none')) if abs(n_high(x) - n_high(y)) <= 3) >= 4
    if full['both', 'supply']:
        o['Q12'] = four([n_inner(r) for r in R('both', 'supply')], 12)
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    print('\nforecast | probability | outcome | summary.json')
    for k in P:
        print(k, '|', P[k], '|', o[k], '|', s['outcomes'][k])
    print('Brier', brier, 'summary', s['brier'], '| on the forecast side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    same = o == s['outcomes'] and (brier is None) == (s['brier'] is None) and (brier is None or abs(brier - s['brier']) < 1e-12)
    for a, c in PAIRS:
        if full[a, c]:
            same = same and s['stats'][f'{a}-{c}']['inner_end'] == [n_inner(r) for r in R(a, c)] and s['stats'][f'{a}-{c}']['inner_32'] == [n_inner(r, T32) for r in R(a, c)]
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
