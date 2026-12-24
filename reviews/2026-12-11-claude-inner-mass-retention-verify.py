"""Independent check of inner-mass-retention-v1.  Written before any outcome was read.

Reads the run files and the oriented-division-v1 radial-early runs directly, recomputes every statistic and forecast
with its own code, and compares with summary.json.  Imports nothing from the study.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'inner-mass-retention-v1', B / 'oriented-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
PAIRS = [('radial', 'early'), ('face15', 'early'), ('face2', 'early'), ('cohesion', 'early'), ('face2_cohesion', 'early'), ('face2', 'supply')]
P = dict(S1=.30, S2=.85, S3=.55, S4=.45, S5=.25, S6=.25, S7=.50, S8=.35, S9=.65, S10=.60, S11=.70, S12=.40)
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


def inner_fates(r):
    c = snap(r, END)
    return sum(1 for i, x in zip(c['inner'], c['labels']) if i and x == 1), sum(1 for i, x in zip(c['inner'], c['labels']) if i and x == -1)


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {(a, c, k): load(OUT / 'runs' / f'{a}-{c}-{k}.json') for a, c in PAIRS for k in SEEDS}
    old = {k: load(OLD / f'radial-early-{k}.json') for k in SEEDS}
    print('run | complete and clean | reached | wall s | rejected steps | radial divisions | cavity touched surface | error')
    for (a, c, k), r in runs.items():
        print(f'{a}-{c}-{k}', '|', good(r), '|', r and r['reached'], '|', r and round(r.get('wall', 0)), '|', r and r.get('rejected_steps'),
              '|', r and len(r.get('axes') or []), '|', r and r.get('surface_area_max', 0) > 0, '|', (r or {}).get('error', '')[:120])
    full = {p: all(done(runs[(*p, k)]) for k in SEEDS) for p in PAIRS}
    o = dict.fromkeys(P)
    o['S1'] = all(good(r) for r in runs.values())
    R = lambda a, c='early': [runs[a, c, k] for k in SEEDS]
    W = lambda r: row(r, END)['water_pl']
    print('\npair | inner at 9.125, 12.125, 18.625, 28.125, end | peak | NANOG-high | inner NANOG-high, GATA6-high at end | water pL | depth'
          ' | side cosine | near, far um | one-sided')
    for a, c in PAIRS:
        if not full[a, c]:
            print(a, c, 'incomplete')
            continue
        rs = R(a, c)
        print(f'{a}-{c}', '|', [[n_inner(r, t) for r in rs] for t in (T32, T44, T64, MID, END)], '|',
              [max(h['inner'] for h in r['history']) for r in rs], '|', [n_high(r) for r in rs], '|', [inner_fates(r) for r in rs], '|',
              [round(W(r), 1) for r in rs], '|', [round(last(r).get('depth', 0.), 3) for r in rs], '|',
              [None if last(r).get('inner_side_cos') is None else round(last(r)['inner_side_cos'], 2) for r in rs], '|',
              [(round(last(r)['near_um'], 1), round(last(r)['far_um'], 1)) if 'near_um' in last(r) else None for r in rs], '|', [sided(r) for r in rs])
    four = lambda xs, n: sum(1 for x in xs if x >= n) >= 4
    def equal(r, b):
        x, y = snap(r, END), snap(b, END)
        return x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
    if full['radial', 'early']:
        o['S2'] = all(equal(runs['radial', 'early', k], old[k]) for k in SEEDS)
    if full['face2', 'early']:
        o['S3'] = four([n_inner(r, T64) for r in R('face2')], 8)
        o['S4'] = four([n_inner(r) for r in R('face2')], 8)
    if full['face15', 'early']:
        o['S5'] = four([n_inner(r) for r in R('face15')], 8)
    if full['cohesion', 'early']:
        o['S6'] = four([n_inner(r) for r in R('cohesion')], 8)
    if full['face2_cohesion', 'early']:
        o['S7'] = four([n_inner(r) for r in R('face2_cohesion')], 8)
    if full['face2_cohesion', 'early'] and full['face2', 'early']:
        o['S8'] = sum(1 for x, y in zip(R('face2_cohesion'), R('face2')) if n_inner(x) > n_inner(y)) >= 4
    if full['face2', 'supply']:
        o['S9'] = four([n_inner(r) for r in R('face2', 'supply')], 12)
    if all(full.values()):
        o['S10'] = not any(sum(1 for r in R(a, c) if sided(r)) >= 4 for a, c in PAIRS)
    if full['radial', 'early'] and full['face2', 'early']:
        o['S11'] = sum(1 for x, y in zip(R('face2'), R('radial')) if abs(n_high(x) - n_high(y)) <= 3) >= 4
        o['S12'] = sum(1 for x, y in zip(R('face2'), R('radial')) if W(x) >= .9 * W(y)) >= 4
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
            same = same and st['inner_end'] == [n_inner(r) for r in R(a, c)] and st['inner_64'] == [n_inner(r, T64) for r in R(a, c)]
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
