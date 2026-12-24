"""Independent check of pump-capacity-v1.  Written before any outcome was read.

Reads the run files directly, recomputes every statistic and forecast with its own code, and compares with
summary.json.  Uses the benchmark's calibration reader only for the observed litter effects.
"""
import json
from pathlib import Path

from benchmarks import saiz_coupled_calibration as base

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'pump-capacity-v1', B / 'one-clock-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
LITTERS = ('041114_R5', '072814_R3P', '032514_R4', '051514_R3')
P = dict(P1=.70, P2=.75, P3=.70, P4=.65, P5=.60, P6=.75, P7=.60, P8=.80, P9=.35, P10=.40)
END, HOURS = 34.5, 1.6


def load(name, folder=None):
    path = (folder or OUT / 'runs') / f'{name}.json'
    return json.loads(path.read_text()) if path.exists() else None


def good(r):
    if r is None or 'error' in r or r['reached'] != r['planned_end']:
        return False
    led = r['ledger']
    return (not r['status'] and led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)


def water(r, t):
    return [h['water_pl'] for h in r['history'] if abs(h['t'] - t) < 1e-9][0]


def cells(r, t):
    c = [x for x in r['cells'] if abs(x['t'] - t) < 1e-9][0]
    return dict(zip(c['addresses'], c['labels']))


def nanog(r, t):
    v = list(cells(r, t).values())
    return v.count(1) / len(v)


def settle(r):
    last = max([h['t'] for h in r['history'] if h['counts'][2] > 0], default=None)
    later = [h['t'] for h in r['history'] if last is None or h['t'] > last]
    return later[0] if later else None


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    names = [f'{v}-control-{k}' for v in ('supply', 'early') for k in SEEDS] + [f'early-{l}-{k}' for l in LITTERS for k in SEEDS]
    runs = {n: load(n) for n in names}
    print('run | complete and clean | reached | wall s | error')
    for n, r in runs.items():
        print(n, '|', good(r), '|', r and r['reached'], '|', r and round(r.get('wall', 0)), '|', (r or {}).get('error', '')[:120])
    o = dict.fromkeys(P)
    o['P1'] = all(good(r) for r in runs.values())
    ref = {k: cells(load(f'base-{k}', B / 'control-split-v1/runs'), END) for k in SEEDS}
    old = {k: load(f'early-control-{k}', OLD) for k in SEEDS}
    lim = {k: load(f'limited-control-{k}', OLD) for k in SEEDS}
    sup = [runs[f'supply-control-{k}'] for k in SEEDS]
    ear = [runs[f'early-control-{k}'] for k in SEEDS]
    rate = lambda r: (water(r, 28.) - water(r, 20.)) / (8. * HOURS)
    print('\nsupply: growth pL/h t 20-28', [round(rate(r), 2) for r in sup], '| one-clock limited', [round(rate(lim[k]), 2) for k in SEEDS])
    print('supply: water at end', [round(water(r, END), 1) for r in sup], '| one-clock limited', [round(water(lim[k], END), 1) for k in SEEDS])
    same = [cells(r, END) == ref[k] for r, k in zip(sup, SEEDS)]
    print('supply: end labels equal reference', same, '| opened', [round(min(r['opened']), 3) for r in sup])
    o['P2'] = 15. <= sum(rate(r) for r in sup) / 5 <= 18.
    o['P3'] = sum(same) >= 4
    w64, wend = [water(r, 16.625) for r in ear], [water(r, END) for r in ear]
    print('\nearly: water at 64 cells', [round(x, 1) for x in w64], '| one-clock early', [round(water(old[k], 16.625), 1) for k in SEEDS])
    print('early: water at end', [round(x, 1) for x in wend], '| one-clock early', [round(water(old[k], END), 1) for k in SEEDS])
    print('early: growth pL/h t 20-28', [round(rate(r), 2) for r in ear], '| last 4 units', [round((water(r, END) - water(r, 30.5)) / 6.4, 2) for r in ear])
    share = [r['history'][-1]['share'] for r in ear]
    opened, settled = [min(r['opened']) for r in ear], [settle(r) for r in ear]
    high = [list(cells(r, END).values()).count(1) for r in ear]
    refhigh = [list(ref[k].values()).count(1) for k in SEEDS]
    same_old = [cells(r, END) == cells(old[k], END) for r, k in zip(ear, SEEDS)]
    print('early: share', share, '| opened', [round(x, 3) for x in opened], '| settled', settled)
    print('early: NANOG-high at end', high, '| reference', refhigh, '| one-clock early', [list(cells(old[k], END).values()).count(1) for k in SEEDS],
          '| labels equal one-clock early', same_old)
    o['P4'] = all(185. <= x <= 205. for x in w64)
    o['P5'] = all(640. <= x <= 700. for x in wend)
    o['P6'] = sum(x >= .95 for x in share) >= 4
    o['P8'] = all(a < b for a, b in zip(opened, settled))
    o['P9'] = all(abs(a - b) <= 2 for a, b in zip(high, refhigh))
    o['P10'] = sum(same_old) >= 3
    obs = base.observed()
    errors = []
    print('\nlitter | control, treated, effect | observed effect | error')
    for l in LITTERS:
        end = ear[0]['windows'][l][1]
        c = sum(nanog(r, end) for r in ear) / 5
        t = sum(nanog(runs[f'early-{l}-{k}'], end) for k in SEEDS) / 5
        errors.append(abs(t - c - obs[l]['effect']))
        print(l, '|', round(c, 3), round(t, 3), round(t - c, 3), '|', round(obs[l]['effect'], 3), '|', round(t - c - obs[l]['effect'], 3))
    mae = sum(errors) / 4
    o['P7'] = mae <= .11
    print('effect error', round(mae, 4), '| one-clock early 0.0925 | reference 0.0722')
    brier = sum((P[k] - float(v)) ** 2 for k, v in o.items()) / len(o)
    print('\noutcomes', o, 'brier', round(brier, 4), 'right side', sum((P[k] >= .5) == v for k, v in o.items()), 'of', len(o))
    print('matches summary.json:', o == s['outcomes'] and abs(brier - s['brier']) < 1e-12)


if __name__ == '__main__':
    main()
