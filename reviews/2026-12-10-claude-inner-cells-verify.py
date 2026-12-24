"""Independent check of inner-cells-v1.  Written before any outcome was read.

Reads the run files and the pump-capacity-v1 control runs directly, recomputes every statistic and forecast with its
own code, and compares with summary.json.  Imports nothing from the study.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'inner-cells-v1', B / 'pump-capacity-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS, CLOCKS = ('cohesion', 'face_low', 'face_high'), ('early', 'supply')
P = dict(I1=.55, I2=.45, I3=.55, I4=.70, I5=.60, I6=.50, I7=.70, I8=.65, I9=.55, I10=.80)
MID, END = 28.125, 34.5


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


def n_inner(r, t=END):
    return sum(1 for x in snap(r, t)['inner'] if x)


def n_high(r):
    return sum(1 for x in snap(r, END)['labels'] if x == 1)


def water(r):
    return [h['water_pl'] for h in r['history'] if abs(h['t'] - END) < 1e-9][0]


def last(r):
    return [c for c in r['cavity'] if abs(c['t'] - END) < 1e-9][-1]


def sided(r):
    c = last(r)
    cos = c.get('inner_side_cos')
    return n_inner(r) >= 8 and cos is not None and cos <= -.5 and c['depth'] >= .15


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {(a, c, k): load(OUT / 'runs' / f'{a}-{c}-{k}.json') for a in ARMS for c in CLOCKS for k in SEEDS}
    old = {(c, k): load(OLD / f'{c}-control-{k}.json') for c in CLOCKS for k in SEEDS}
    print('run | complete and clean | reached | wall s | rejected steps | error')
    for (a, c, k), r in runs.items():
        print(f'{a}-{c}-{k}', '|', good(r), '|', r and r['reached'], '|', r and round(r.get('wall', 0)), '|', r and r.get('rejected_steps'),
              '|', (r or {}).get('error', '')[:120])
    full = {(a, c): all(done(runs[a, c, k]) for k in SEEDS) for a in ARMS for c in CLOCKS}
    o = dict.fromkeys(P)
    o['I1'] = all(good(r) for r in runs.values())
    end = {(a, c): [n_inner(runs[a, c, k]) for k in SEEDS] for (a, c), f in full.items() if f}
    base = {c: [n_inner(old[c, k]) for k in SEEDS] for c in CLOCKS}
    print('\nbase (pump-capacity-v1 controls), inner cells at', MID, 'and the end; NANOG-high and water at the end')
    for c in CLOCKS:
        print(c, [n_inner(old[c, k], MID) for k in SEEDS], base[c], [n_high(old[c, k]) for k in SEEDS], [round(water(old[c, k]), 1) for k in SEEDS])
    print('\narm-clock | inner at', MID, '| inner at end | peak inner | NANOG-high | water pL | depth | side cosine | near um | far um | bodies | one-sided')
    for (a, c), f in full.items():
        if not f:
            print(a, c, 'incomplete')
            continue
        rs = [runs[a, c, k] for k in SEEDS]
        print(f'{a}-{c}', '|', [n_inner(r, MID) for r in rs], '|', end[a, c], '|', [max(h['inner'] for h in r['history']) for r in rs], '|',
              [n_high(r) for r in rs], '|', [round(water(r), 1) for r in rs], '|', [round(last(r)['depth'], 3) for r in rs], '|',
              [None if last(r).get('inner_side_cos') is None else round(last(r)['inner_side_cos'], 2) for r in rs], '|',
              [round(last(r)['near_um'], 1) for r in rs], '|', [round(last(r)['far_um'], 1) for r in rs], '|', [last(r)['bodies'] for r in rs], '|',
              [sided(r) for r in rs])
    atleast = lambda a, c, n: sum(1 for x in end[a, c] if x >= n) >= 4
    if full['cohesion', 'early']:
        o['I2'] = atleast('cohesion', 'early', 3)
    if full['cohesion', 'supply']:
        o['I3'] = atleast('cohesion', 'supply', 8)
    if full['face_low', 'early'] and full['face_low', 'supply']:
        o['I4'] = sum(1 for c in CLOCKS for x, b in zip(end['face_low', c], base[c]) if x <= b) >= 8
    if full['face_high', 'supply']:
        o['I5'] = atleast('face_high', 'supply', 8)
    if full['face_high', 'early']:
        o['I6'] = atleast('face_high', 'early', 3)
    if all(full[a, 'early'] for a in ARMS):
        o['I7'] = all(x < 10 for a in ARMS for x in end[a, 'early'])
    if all(full.values()):
        o['I8'] = not any(sum(1 for k in SEEDS if sided(runs[a, c, k])) >= 4 for a in ARMS for c in CLOCKS)
        o['I9'] = sum(1 for a in ARMS for c in CLOCKS for k in SEEDS if abs(n_high(runs[a, c, k]) - n_high(old[c, k])) <= 3) >= 24
        o['I10'] = all(abs(water(runs[a, c, k]) - water(old[c, k])) <= .02 * water(old[c, k]) for a in ARMS for c in CLOCKS for k in SEEDS)
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    print('\nforecast | probability | outcome | summary.json')
    for k in P:
        print(k, '|', P[k], '|', o[k], '|', s['outcomes'][k])
    print('Brier', brier, 'summary', s['brier'], '| held', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    same = o == s['outcomes'] and (brier is None) == (s['brier'] is None) and (brier is None or abs(brier - s['brier']) < 1e-12)
    for (a, c), f in full.items():
        if f:
            same = same and s['stats'][f'{a}-{c}']['inner_end'] == end[a, c]
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
