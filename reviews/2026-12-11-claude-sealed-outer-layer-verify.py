"""Independent check of sealed-outer-layer-v1.  Written before any outcome was read.

Reads the run files and the comparison runs (inner-cluster-v1 base-early, oriented-division-v1 radial_polar-supply)
directly, recomputes every statistic and forecast with its own code, and compares with summary.json.  Imports nothing
from the study.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = B / 'sealed-outer-layer-v1'
CMP = dict(early=B / 'inner-cluster-v1/runs/base-early-{}.json', supply=B / 'oriented-division-v1/runs/radial_polar-supply-{}.json')
SEEDS = (1311, 1312, 1313, 1314, 1315)
PAIRS = [('seal', 'early'), ('seal_coh', 'early'), ('seal_plain', 'early'), ('seal', 'supply')]
P = dict(S1=.30, S2=.80, S3=.35, S4=.30, S5=.35, S6=.30, S7=.70, S8=.65, S9=.55, S10=.30, S11=.55, S12=.40, S13=.45)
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
    cmp = {c: {k: load(Path(str(p).format(k))) for k in SEEDS} for c, p in CMP.items()}
    print('run | complete and clean | reached | wall s | rejected | seal steps | seal nudges | seal rejects | breach steps | breach max'
          ' | sealed at end | radial divisions | cavity touched surface | error')
    for (a, c, k), r in runs.items():
        g = lambda f: r and r.get(f)
        print(f'{a}-{c}-{k}', '|', good(r), '|', g('reached'), '|', r and round(r.get('wall', 0)), '|', g('rejected_steps'), '|', g('seal_steps'),
              '|', g('seal_nudges'), '|', g('seal_rejects'), '|', g('breach_steps'), '|', g('breach_max'), '|', g('sealed_end'), '|',
              r and len(r.get('axes') or []), '|', r and r.get('surface_area_max', 0) > 0, '|', (r or {}).get('error', '')[:120])
    full = {p: all(done(runs[(*p, k)]) for k in SEEDS) for p in PAIRS}
    R = lambda a, c='early': [runs[a, c, k] for k in SEEDS]
    W = lambda r: row(r, END)['water_pl']
    print('\npair | inner at 9.125, 12.125, 18.625, 28.125, end | NANOG-high | inner NANOG-high, GATA6-high at end | water pL | depth'
          ' | side cosine | near, far um | inner lining cavity at end | one-sided')
    for c, rs in cmp.items():
        rs = list(rs.values())
        print(f'comparison-{c}', '|', [[n_inner(r, t) for r in rs] for t in (T32, T44, T64, MID, END)], '|', [n_high(r) for r in rs], '|',
              [inner_fates(r) for r in rs], '|', [round(W(r), 1) for r in rs], '|', [round(last(r).get('depth', 0.), 3) for r in rs])
    for a, c in PAIRS:
        if not full[a, c]:
            print(a, c, 'incomplete')
            continue
        rs = R(a, c)
        print(f'{a}-{c}', '|', [[n_inner(r, t) for r in rs] for t in (T32, T44, T64, MID, END)], '|', [n_high(r) for r in rs], '|',
              [inner_fates(r) for r in rs], '|', [round(W(r), 1) for r in rs], '|', [round(last(r).get('depth', 0.), 3) for r in rs], '|',
              [None if last(r).get('inner_side_cos') is None else round(last(r)['inner_side_cos'], 2) for r in rs], '|',
              [(round(last(r)['near_um'], 1), round(last(r)['far_um'], 1)) if 'near_um' in last(r) else None for r in rs], '|',
              [last(r).get('inner_cells') for r in rs], '|', [sided(r) for r in rs])
    o = dict.fromkeys(P)
    o['S1'] = all(good(r) for r in runs.values())
    four = lambda flags: sum(1 for f in flags if f) >= 4
    if full['seal', 'early']:
        rs, base = R('seal'), [cmp['early'][k] for k in SEEDS]
        o['S2'] = four(n_inner(r) >= 8 for r in rs)
        o['S3'] = four(last(r).get('depth', 0.) >= .15 for r in rs)
        o['S4'] = four(sided(r) for r in rs)
        o['S7'] = four(last(r).get('inner_side_cos') is not None and last(r)['inner_side_cos'] <= -.5 for r in rs)
        o['S8'] = four(abs(W(r) - W(b)) <= .1 * W(b) for r, b in zip(rs, base))
        o['S9'] = four(abs(n_high(r) - n_high(b)) <= 3 for r, b in zip(rs, base))
        o['S11'] = four(min(inner_fates(r)) >= 1 for r in rs)
        o['S12'] = four(n_inner(r) - (last(r).get('inner_cells') or 0) >= 3 for r in rs)
    if full['seal_coh', 'early']:
        o['S5'] = four(sided(r) for r in R('seal_coh'))
    if full['seal', 'supply']:
        o['S6'] = four(sided(r) for r in R('seal', 'supply'))
    if full['seal_plain', 'early']:
        o['S10'] = four(n_inner(r) >= 8 for r in R('seal_plain'))
    if all(full.values()):
        o['S13'] = any(four(sided(r) for r in R(a, c)) for a, c in PAIRS)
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
