"""Independent check of lumen-sign-v1.  Written before any outcome was read.

Reads the run files directly, recomputes every statistic and forecast with its own code, prints the paired
differences per history, and compares with summary.json.  Imports nothing from the study.
"""
import json
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/lumen-sign-v1')
FIVE = (1311, 1312, 1313, 1314, 1315)
TEN = FIVE + (1316, 1317, 1318, 1319, 1320)
ARMS = ('control', 'hold_late', 'half_late', 'fgf_early', 'trap', 'control_res', 'hold_late_res')
HIST = dict(control=TEN, hold_late=TEN)
CTRL = dict(hold_late='control', half_late='control', fgf_early='control', trap='control', control_res='control', hold_late_res='control_res')
P = dict(L1=.60, L2=.85, L3=.10, L4=.35, L5=.50, L6=.60, L7=.80, L8=.60, L9=.60, L10=.10, L11=.35, L12=.80, L13=.60, L14=.20, L15=.80)
T44, T64, END = 12.125, 18.625, 34.5


def seeds(a):
    return HIST.get(a, FIVE)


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


def labels(r, x, t=END):
    return sum(1 for v in snap(r, t)['labels'] if v == x)


def mean_level(r, col):
    s = snap(r)['state']
    return sum(c[col] for c in s) / len(s)


def water(r, t):
    return [h['water_pl'] for h in r['history'] if abs(h['t'] - t) < 1e-9][0]


def read(r, a, b):
    v = [x['mean'] for x in r['reading'] if a + 1e-9 < x['t'] <= b + 1e-9]
    return sum(v) / len(v) if v else None


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {(a, k): load(OUT / 'runs' / f'{a}-{k}.json') for a in ARMS for k in seeds(a)}
    print('run | complete and clean | wall s | rejected | held steps | bolus added | ligand error | error')
    for (a, k), r in runs.items():
        print(f'{a}-{k}', '|', good(r), '|', r and round(r.get('wall', 0)), '|', r and r.get('rejected_steps'), '|', r and r.get('held_steps'), '|',
              r and (r.get('bolus') or {}).get('added'), '|', r and r.get('ligand_error'), '|', (r or {}).get('error', '')[:120])
    full = {a: all(done(runs[a, k]) for k in seeds(a)) for a in ARMS}
    R = lambda a: [runs[a, k] for k in seeds(a)]
    print('\narm | NANOG-high | GATA6-high | undecided | undecided at 64 cells | mean NANOG | mean GATA6 | water at 64 cells, end (pL) | mean reading t 18.6-34.5')
    for a in ARMS:
        if not full[a]:
            print(a, 'incomplete')
            continue
        rs = R(a)
        print(a, '|', [labels(r, 1) for r in rs], '|', [labels(r, -1) for r in rs], '|', [labels(r, 0) for r in rs], '|',
              [labels(r, 0, T64) for r in rs], '|', [round(mean_level(r, 0), 3) for r in rs], '|', [round(mean_level(r, 1), 3) for r in rs], '|',
              [(round(water(r, T64)), round(water(r, END))) for r in rs], '|', [None if read(r, T64, END) is None else round(read(r, T64, END), 4) for r in rs])
    print('\npaired differences against the arm\'s control (arm minus control), per history')
    for a, c in CTRL.items():
        if full[a] and full[c]:
            pairs = [(runs[a, k], runs[c, k]) for k in seeds(a)]
            print(a, 'GATA6-high', [labels(x, -1) - labels(y, -1) for x, y in pairs], 'NANOG-high', [labels(x, 1) - labels(y, 1) for x, y in pairs],
                  'mean GATA6', [round(mean_level(x, 1) - mean_level(y, 1), 4) for x, y in pairs])
    o = dict.fromkeys(P)
    o['L1'] = all(good(r) for r in runs.values())
    cnt = lambda flags: sum(1 for f in flags if f)
    pr = lambda a: [(runs[a, k], runs[CTRL[a], k]) for k in seeds(a)]
    if full['hold_late']:
        o['L2'] = all(water(r, END) <= 1.05 * water(r, T64) for r in R('hold_late'))
    if full['hold_late'] and full['control']:
        d = [labels(x, -1) - labels(y, -1) for x, y in pr('hold_late')]
        o['L3'] = cnt(v < 0 for v in d) >= 6
        o['L4'] = cnt(v > 0 for v in d) >= 6
        o['L5'] = cnt(abs(v) <= 1 for v in d) >= 6
        o['L6'] = cnt(mean_level(x, 1) > mean_level(y, 1) for x, y in pr('hold_late')) >= 8
        o['L7'] = cnt(read(x, T64, END) is not None and read(y, T64, END) is not None and read(x, T64, END) > read(y, T64, END)
                      for x, y in pr('hold_late')) >= 8
    if full['half_late'] and full['hold_late'] and full['control']:
        o['L8'] = cnt(min(mean_level(runs['control', k], 1), mean_level(runs['hold_late', k], 1)) <= mean_level(runs['half_late', k], 1)
                      <= max(mean_level(runs['control', k], 1), mean_level(runs['hold_late', k], 1)) for k in FIVE) >= 4
    if full['fgf_early'] and full['control']:
        o['L9'] = cnt(labels(x, -1) > labels(y, -1) for x, y in pr('fgf_early')) >= 4
        o['L10'] = cnt(labels(x, 1) > labels(y, 1) for x, y in pr('fgf_early')) >= 3
        o['L11'] = cnt(labels(x, 0, T64) < labels(y, 0, T64) for x, y in pr('fgf_early')) >= 3
    if full['trap'] and full['control']:
        o['L12'] = cnt(labels(x, -1) < labels(y, -1) for x, y in pr('trap')) >= 4
    if full['control_res'] and full['control']:
        o['L13'] = cnt(abs(labels(x, -1) - labels(y, -1)) <= 2 for x, y in pr('control_res')) >= 4
    if full['hold_late_res'] and full['control_res']:
        o['L14'] = cnt(labels(x, -1) < labels(y, -1) for x, y in pr('hold_late_res')) >= 3
    if all(full.values()):
        half = cnt(labels(x, -1) < labels(y, -1) for x, y in pr('half_late')) >= 3
        o['L15'] = not (o['L3'] or half or o['L14'])
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    print('\nforecast | probability | outcome | summary.json')
    for k in P:
        print(k, '|', P[k], '|', o[k], '|', s['outcomes'][k])
    print('Brier', brier, 'summary', s['brier'], '| on the forecast side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    same = o == s['outcomes'] and (brier is None) == (s['brier'] is None) and (brier is None or abs(brier - s['brier']) < 1e-12)
    for a in ARMS:
        if full[a]:
            st = s['stats'][a]
            same = same and st['gata6_high'] == [labels(r, -1) for r in R(a)] and st['nanog_high'] == [labels(r, 1) for r in R(a)]
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
