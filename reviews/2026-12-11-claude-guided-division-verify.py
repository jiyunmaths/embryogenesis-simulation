"""Independent check of guided-division-v1.  Written before any outcome was read.

Reads the run files and the comparison runs (oriented-division-v1 none-early and radial-early) directly.  Recomputes
the YAP/CDX2 readout from each run's saved marker trace (polarity and exposure at every step up to 32 cells) and the
exposed low/high sister-pair rule with its own code, recomputes every statistic and forecast, and compares with
summary.json.  Imports nothing from the study.
"""
import json, math
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'guided-division-v1', B / 'oriented-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = ('g_half', 'g_full', 'g_half8', 'g_half_seal')
P = dict(G1=.15, G2=.65, G3=.30, G4=.15, G5=.60, G6=.65, G7=.45, G8=.40, G9=.80, G10=.35, G11=.60, G12=.10)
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


def sided(r):
    c = last(r)
    cos = c.get('inner_side_cos')
    return n_inner(r) >= 8 and cos is not None and cos <= -.5 and c.get('depth', 0.) >= .15


def scores(trace):
    """YAP 1, CDX2 0 until t = 4.5; then dy/dt = (p - y)/0.5, dc/dt = (y - c)/1.5 with p the step's polarity held."""
    state, prev, out = {'': (1., 0.)}, 0., []
    for row in trace:
        new = {}
        for a, p in zip(row['addresses'], row['polarity']):
            y, c = state[a] if a in state else state[a[:-1]]
            d = max(0., row['t'] - max(prev, 4.5))
            if d > 0.:
                k = .5 * (y - p) / (.5 - 1.5)
                y, c = p + (y - p) * math.exp(-d / .5), p + k * math.exp(-d / .5) + (c - p - k) * math.exp(-d / 1.5)
            new[a] = (y, c)
        state, prev = new, row['t']
        out.append(dict(t=row['t'], addresses=row['addresses'], outside=row['outside'], yap=[new[a][0] for a in row['addresses']]))
    return out


def pairs(r):
    rows, found = scores(r['marker_trace']), 0
    for e in r['guided']:
        if len(e['mother']) != 3:
            continue
        for low, high in (e['daughters'], e['daughters'][::-1]):
            ok = True
            for row in rows:
                if row['t'] <= e['birth'] + 1e-9 or low not in row['addresses']:
                    continue
                i = row['addresses'].index(low)
                ok = ok and row['outside'][i]
                if not ok or len(row['addresses']) != 16:
                    continue
                j = row['addresses'].index(high) if high in row['addresses'] else None
                if row['yap'][i] < .5 and j is not None and row['outside'][j] and row['yap'][j] >= .5:
                    found += 1
                    break
    return found


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {(a, k): load(OUT / 'runs' / f'{a}-early-{k}.json') for a in ARMS for k in SEEDS}
    old = {a: [load(OLD / f'{a}-early-{k}.json') for k in SEEDS] for a in ('none', 'radial')}
    print('run | complete and clean | reached | wall s | guided divisions | tilt range | smaller patch share range | pairs (runner, mine) | error')
    for (a, k), r in runs.items():
        if r is None:
            print(f'{a}-{k} missing')
            continue
        g = r.get('guided') or []
        tilt = [e['tilt'] for e in g]
        share = [min(e['shares']) for e in g]
        mine = pairs(r) if r.get('marker_trace') else None
        print(f'{a}-{k}', '|', good(r), '|', r['reached'], '|', round(r.get('wall', 0)), '|', len(g), '|',
              (round(min(tilt), 1), round(max(tilt), 1)) if tilt else None, '|', (round(min(share), 3), round(max(share), 3)) if share else None, '|',
              (None if r.get('yap_pairs16') is None else len(r['yap_pairs16']), mine), '|', r.get('error', '')[:120])
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    R = lambda a: [runs[a, k] for k in SEEDS]
    print('\narm | inner at 9.125, 12.125, 18.625, 28.125, end | exposed low/high YAP pairs at 16 cells | NANOG-high | depth | one-sided')
    for a, rs in [('comparison none', old['none']), ('comparison radial', old['radial'])] + [(x, R(x)) for x in ARMS if full[x]]:
        print(a, '|', [[n_inner(r, t) for r in rs] for t in (T32, T44, T64, MID, END)], '|',
              [pairs(r) if r.get('marker_trace') else None for r in rs], '|', [n_high(r) for r in rs], '|',
              [round(last(r).get('depth', 0.), 3) for r in rs], '|', [sided(r) for r in rs])
    o = dict.fromkeys(P)
    o['G1'] = all(good(r) for r in runs.values())
    four = lambda flags: sum(1 for f in flags if f) >= 4
    if full['g_full']:
        rs = R('g_full')
        o['G2'] = four(n_inner(r, T32) >= 8 for r in rs)
        o['G6'] = four(pairs(r) >= 1 for r in rs)
        o['G7'] = four(n_inner(r, T32) >= 8 and pairs(r) >= 1 for r in rs)
        o['G8'] = four(abs(n_inner(x, T32) - n_inner(y, T32)) <= 2 for x, y in zip(rs, old['radial']))
        o['G9'] = four(n_inner(r) <= 2 for r in rs)
        o['G11'] = four(abs(n_high(x) - n_high(y)) <= 3 for x, y in zip(rs, old['none']))
    if full['g_half']:
        o['G3'] = four(n_inner(r, T32) >= 8 for r in R('g_half'))
        o['G5'] = four(pairs(r) >= 1 for r in R('g_half'))
    if full['g_half8']:
        o['G4'] = four(n_inner(r, T32) >= 8 for r in R('g_half8'))
    if full['g_half_seal']:
        o['G10'] = four(n_inner(r) >= 15 for r in R('g_half_seal'))
        o['G12'] = four(sided(r) for r in R('g_half_seal'))
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    print('\nforecast | probability | outcome | summary.json')
    for k in P:
        print(k, '|', P[k], '|', o[k], '|', s['outcomes'][k])
    print('Brier', brier, 'summary', s['brier'], '| on the forecast side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    same = o == s['outcomes'] and (brier is None) == (s['brier'] is None) and (brier is None or abs(brier - s['brier']) < 1e-12)
    for a in ARMS:
        if full[a]:
            st = s['stats'][f'{a}-early']
            same = same and st['inner_32'] == [n_inner(r, T32) for r in R(a)] and st['yap_pairs'] == [pairs(r) for r in R(a)]
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
