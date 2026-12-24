"""Independent check of seal-contractility-v1.  Written before any outcome was read.

Reads the run files and the comparison runs (sealed-outer-layer-v1 seal-early and seal-supply) directly, recomputes
every statistic and forecast with its own code, and compares with summary.json.  Imports nothing from the study.
"""
import json
from pathlib import Path
from statistics import median

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'seal-contractility-v1', B / 'sealed-outer-layer-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
PAIRS = [('sc15', 'early'), ('sc2', 'early'), ('sc3', 'early'), ('sc2', 'supply')]
P = dict(C1=.15, C2=.85, C3=.40, C4=.30, C5=.25, C6=.30, C7=.15, C8=.35, C9=.45, C10=.60, C11=.65, C12=.60, C13=.45)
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


def snap(r, t=END):
    return [c for c in r['cells'] if abs(c['t'] - t) < 1e-9][0]


def n_inner(r, t=END):
    return sum(1 for x in snap(r, t)['inner'] if x)


def n_high(r):
    return sum(1 for x in snap(r)['labels'] if x == 1)


def last(r):
    return [c for c in r['cavity'] if abs(c['t'] - END) < 1e-9][-1]


def water(r):
    return [h['water_pl'] for h in r['history'] if abs(h['t'] - END) < 1e-9][0]


def sided(r):
    c = last(r)
    cos = c.get('inner_side_cos')
    return n_inner(r) >= 8 and cos is not None and cos <= -.5 and c.get('depth', 0.) >= .15


def share(r):
    c = last(r)
    i, o = c.get('inner_cells') or 0, c.get('outer_cells') or 0
    return i / (i + o) if i + o else None


def fates(r):
    c = snap(r)
    return (sum(1 for i, x in zip(c['inner'], c['labels']) if i and x == 1), sum(1 for i, x in zip(c['inner'], c['labels']) if i and x == -1))


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {(a, c, k): load(OUT / 'runs' / f'{a}-{c}-{k}.json') for a, c in PAIRS for k in SEEDS}
    old = {c: [load(OLD / f'seal-{c}-{k}.json') for k in SEEDS] for c in ('early', 'supply')}
    print('run | complete and clean | reached | wall s | rejected | seal steps | seal rejects | breach max | contractility steps | '
          'cavity touched surface | error')
    for (a, c, k), r in runs.items():
        g = lambda f: r and r.get(f)
        print(f'{a}-{c}-{k}', '|', good(r), '|', g('reached'), '|', r and round(r.get('wall', 0)), '|', g('rejected_steps'), '|', g('seal_steps'),
              '|', g('seal_rejects'), '|', g('breach_max'), '|', g('contract_steps'), '|', r and r.get('surface_area_max', 0) > 0, '|',
              (r or {}).get('error', '')[:120])
    full = {p: all(done(runs[(*p, k)]) for k in SEEDS) for p in PAIRS}
    R = lambda a, c='early': [runs[a, c, k] for k in SEEDS]
    head = ('pair | inner at 9.125, 12.125, 18.625, 28.125, end | inner lining cavity | inner face share of cavity | NANOG-high | '
            'inner NANOG-high, GATA6-high | water pL | depth | side cosine | near, far um | one-sided')
    print('\n' + head)
    rows = [(f'comparison-{c}', rs) for c, rs in old.items()] + [(f'{a}-{c}', R(a, c)) for a, c in PAIRS if full[a, c]]
    for label, rs in rows:
        print(label, '|', [[n_inner(r, t) for r in rs] for t in (T32, T44, T64, MID, END)], '|', [last(r).get('inner_cells') for r in rs], '|',
              [None if share(r) is None else round(share(r), 2) for r in rs], '|', [n_high(r) for r in rs], '|', [fates(r) for r in rs], '|',
              [round(water(r), 1) for r in rs], '|', [round(last(r).get('depth', 0.), 3) for r in rs], '|',
              [None if last(r).get('inner_side_cos') is None else round(last(r)['inner_side_cos'], 2) for r in rs], '|',
              [(round(last(r)['near_um'], 1), round(last(r)['far_um'], 1)) for r in rs], '|', [sided(r) for r in rs])
    for p in PAIRS:
        if not full[p]:
            print(*p, 'incomplete')
    o = dict.fromkeys(P)
    o['C1'] = all(good(r) for r in runs.values())
    four = lambda flags: sum(1 for f in flags if f) >= 4
    if full['sc2', 'early']:
        rs, cmp = R('sc2'), old['early']
        o['C2'] = four(n_inner(r) >= 15 for r in rs)
        o['C3'] = four(n_inner(r) - (last(r).get('inner_cells') or 0) >= 3 for r in rs)
        o['C4'] = four(last(r).get('depth', 0.) >= .15 for r in rs)
        o['C5'] = four(sided(r) for r in rs)
        o['C10'] = four(water(x) > water(y) for x, y in zip(rs, cmp))
        o['C11'] = four(share(x) is not None and share(y) is not None and share(x) < share(y) for x, y in zip(rs, cmp))
        o['C12'] = four(abs(n_high(x) - n_high(y)) <= 3 for x, y in zip(rs, cmp))
    if full['sc3', 'early']:
        o['C6'] = four(sided(r) for r in R('sc3'))
    if full['sc15', 'early']:
        o['C7'] = four(sided(r) for r in R('sc15'))
    if full['sc2', 'supply']:
        o['C8'] = four(sided(r) for r in R('sc2', 'supply'))
    if full['sc15', 'early'] and full['sc2', 'early'] and full['sc3', 'early']:
        med = [median(last(r).get('depth') for r in rs) for rs in (old['early'], R('sc15'), R('sc2'), R('sc3'))]
        print('median depth, m = 0, 0.5, 1, 2:', [round(x, 3) for x in med])
        o['C9'] = all(a < b for a, b in zip(med, med[1:]))
    if all(full.values()):
        o['C13'] = any(four(sided(r) for r in R(a, c)) for a, c in PAIRS)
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
            same = same and st['inner_end'] == [n_inner(r) for r in R(a, c)] and st['lining_end'] == [last(r).get('inner_cells') for r in R(a, c)]
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
