"""Independent check of inner-cluster-v1.  Written before any outcome was read.

Reads the run files and the oriented-division-v1 radial_polar-early runs directly, recomputes every statistic and forecast
with its own code, and compares with summary.json.  Imports nothing from the study.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'inner-cluster-v1', B / 'oriented-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
PAIRS = [('base', 'early'), ('free15', 'early'), ('free3', 'early'), ('free3_coh', 'early'), ('free5_coh', 'early'), ('free3_coh', 'supply')]
P = dict(C1=.25, C2=.85, C3=.45, C4=.35, C5=.40, C6=.30, C7=.20, C8=.25, C9=.30, C10=.70, C11=.55, C12=.60)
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
    old = {k: load(OLD / f'radial_polar-early-{k}.json') for k in SEEDS}
    print('run | complete and clean | reached | wall s | rejected steps | radial divisions | state-rule steps | cavity touched surface | error')
    for (a, c, k), r in runs.items():
        print(f'{a}-{c}-{k}', '|', good(r), '|', r and r['reached'], '|', r and round(r.get('wall', 0)), '|', r and r.get('rejected_steps'),
              '|', r and len(r.get('axes') or []), '|', r and r.get('state_steps'), '|', r and r.get('surface_area_max', 0) > 0, '|', (r or {}).get('error', '')[:120])
    full = {p: all(done(runs[(*p, k)]) for k in SEEDS) for p in PAIRS}
    o = dict.fromkeys(P)
    o['C1'] = all(good(r) for r in runs.values())
    R = lambda a, c='early': [runs[a, c, k] for k in SEEDS]
    W = lambda r: row(r, END)['water_pl']
    print('\npair | inner at 9.125, 12.125, 18.625, 28.125, end | peak | NANOG-high | inner NANOG-high, GATA6-high at end | water pL | depth'
          ' | side cosine | near, far um | inner lining cavity at end | one-sided')
    for a, c in PAIRS:
        if not full[a, c]:
            print(a, c, 'incomplete')
            continue
        rs = R(a, c)
        print(f'{a}-{c}', '|', [[n_inner(r, t) for r in rs] for t in (T32, T44, T64, MID, END)], '|',
              [max(h['inner'] for h in r['history']) for r in rs], '|', [n_high(r) for r in rs], '|', [inner_fates(r) for r in rs], '|',
              [round(W(r), 1) for r in rs], '|', [round(last(r).get('depth', 0.), 3) for r in rs], '|',
              [None if last(r).get('inner_side_cos') is None else round(last(r)['inner_side_cos'], 2) for r in rs], '|',
              [(round(last(r)['near_um'], 1), round(last(r)['far_um'], 1)) if 'near_um' in last(r) else None for r in rs], '|', [last(r).get('inner_cells') for r in rs], '|', [sided(r) for r in rs])
    four = lambda xs, n: sum(1 for x in xs if x >= n) >= 4
    def equal(r, b):
        x, y = snap(r, END), snap(b, END)
        return x['addresses'] == y['addresses'] and x['labels'] == y['labels'] and x['inner'] == y['inner']
    if full['base', 'early']:
        o['C2'] = all(equal(runs['base', 'early', k], old[k]) for k in SEEDS)
    if full['free3', 'early']:
        o['C3'] = four([n_inner(r, T64) for r in R('free3')], 8)
        o['C4'] = four([n_inner(r) for r in R('free3')], 8)
    if full['free15', 'early']:
        o['C5'] = four([n_inner(r, T64) for r in R('free15')], 8)
    if full['free3_coh', 'early']:
        o['C6'] = four([n_inner(r) for r in R('free3_coh')], 8)
        o['C7'] = sum(1 for r in R('free3_coh') if sided(r)) >= 4
    if full['free5_coh', 'early']:
        o['C8'] = four([n_inner(r) for r in R('free5_coh')], 8)
        o['C9'] = sum(1 for r in R('free5_coh') if last(r).get('depth', 0.) >= .15) >= 4
    if full['free3_coh', 'supply']:
        o['C10'] = four([n_inner(r) for r in R('free3_coh', 'supply')], 12)
    if full['base', 'early'] and full['free3_coh', 'early']:
        o['C11'] = sum(1 for x, y in zip(R('free3_coh'), R('base')) if abs(n_high(x) - n_high(y)) <= 3) >= 4
    if all(full.values()):
        o['C12'] = not any(sum(1 for r in R(a, c) if sided(r)) >= 4 for a, c in PAIRS)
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
