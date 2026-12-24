"""Independent check of emergent-commitment-v1: recomputes every forecast outcome from the run files and the prepared
calibration files, without the study's scorer.  Written before any registered outcome existed.
`outcomes(table, obs)` is also used by the tests on made-up tables.  Late litters are never read."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = ROOT / 'emergent-commitment-v1'
DATA = ROOT / 'saiz2016-stage-response/prepared'
SEEDS = (1311, 1312, 1313, 1314, 1315)
NAMES = ['d50t8', 'd100t8', 'd100t12']
LITTERS = ['041114_R5', '072814_R3P', '032514_R4', '051514_R3']
ALL = LITTERS + ['late_R4', 'late_R6']
PROB = dict(E1=.85, E2=.65, E3=.60, E4=.65, E5=.65, E6=.40, E7=.80, E8=.70, E9=.15, E10=.40)
NO_SPREAD, W15 = .1443146294506835, .07216825043928854


def observed():
    embryos = json.loads((DATA / 'calibration_embryos.json').read_text())
    records = [r for r in json.loads((DATA / 'split.json').read_text())['records'] if r['split'] == 'calibration']
    obs = {}
    for l in LITTERS:
        arm = lambda tr: [embryos[r['Embryo_ID']]['p_epi'] for r in records if r['Experiment'] == l and r['Treatment'] == tr]
        c, t = arm('Control'), arm('PD03_1')
        obs[l] = dict(control=sum(c) / len(c), treated=sum(t) / len(t), effect=sum(t) / len(t) - sum(c) / len(c))
    return obs


def good(r):
    if r is None or 'error' in r:
        return False
    times = [c['t'] for c in r['cells']]
    net = r['ledger']['influx'] - r['ledger']['efflux']
    return (r['end']['t'] == r['planned_end'] and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * net + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.
            and all(any(abs(t - m) < 1e-9 for t in times) for m in r['marks']))


def snap(r, t):
    return [x for x in r['cells'] if abs(x['t'] - t) < 1e-9][0]


def times_of_commitment(r):
    """Founder and final upward crossing of one half by the lineage memory, for the GATA6-high cells of the last snapshot."""
    last = r['cells'][-1]
    rows = [x for x in r['trace'] if x['memory'] is not None]
    out = []
    for a, label in zip(last['addresses'], last['labels']):
        if label != -1:
            continue
        series = []
        for x in rows:
            own = [m for b, m in zip(x['addresses'], x['memory']) if a[:len(b)] == b]
            if len(own) == 1:
                series.append((x['t'], own[0]))
        below = [i for i, (_, m) in enumerate(series) if m < .5]
        if not below:
            out.append((a[:2], series[0][0] if series else None))
        elif below[-1] + 1 < len(series):
            out.append((a[:2], series[below[-1] + 1][0]))
        else:
            out.append((a[:2], None))
    return out


def spread(pairs):
    t = np.array([x for _, x in pairs if x is not None], float)
    c = np.array([f for f, x in pairs if x is not None])
    if len(t) < 2:
        return None, None
    return float(t.std()), float(np.sqrt(np.mean([t[c == f].var() for f in sorted(set(c))])))


def outcomes(table, obs):
    o = dict.fromkeys(PROB)
    whole = {v: all(good(table.get((v, s, k))) for s in [None] + ALL for k in SEEDS) for v in NAMES}
    o['E1'] = all(whole.values())
    d = dict(pred={}, effect={}, sd={}, within={}, undecided_end={})
    for v in NAMES:
        if not whole[v]:
            continue
        d['pred'][v], d['undecided_end'][v] = {}, {}
        for l in ALL:
            end = table[v, None, SEEDS[0]]['windows'][l][1]
            frac = lambda r, x: snap(r, end)['labels'].count(x) / len(snap(r, end)['labels'])
            c = sum(frac(table[v, None, k], 1) for k in SEEDS) / 5
            t = sum(frac(table[v, l, k], 1) for k in SEEDS) / 5
            d['pred'][v][l] = (c, t, t - c)
            d['undecided_end'][v][l] = sum(frac(table[v, None, k], 0) for k in SEEDS) / 5
        d['effect'][v] = sum(abs(d['pred'][v][l][2] - obs[l]['effect']) for l in LITTERS) / 4
        pairs = [spread(times_of_commitment(table[v, None, k])) for k in SEEDS]
        keep = lambda i: [p[i] for p in pairs if p[i] is not None]
        d['sd'][v] = sum(keep(0)) / len(keep(0)) if keep(0) else 0.
        d['within'][v] = sum(keep(1)) / len(keep(1)) if keep(1) else 0.
    if whole['d100t8']:
        p = d['pred']['d100t8']
        o['E2'] = d['sd']['d100t8'] >= 1.5
        o['E4'] = all(p[l][0] + .05 <= p[l][1] <= .95 for l in ('032514_R4', '051514_R3'))
        o['E5'] = d['effect']['d100t8'] < NO_SPREAD
    if whole['d50t8']:
        o['E3'] = d['within']['d50t8'] >= 1.
    if o['E1']:
        o['E6'] = min(d['effect'].values()) <= W15 + .03
        o['E7'] = min(d['pred'][v]['041114_R5'][1] for v in NAMES) >= .95
        o['E8'] = max(abs(d['pred'][v][l][0] - .494) for v in NAMES for l in LITTERS) <= .05
        o['E9'] = max(d['undecided_end'][v][l] for v in NAMES for l in LITTERS) >= .02
    if whole['d100t8'] and whole['d100t12']:
        o['E10'] = d['effect']['d100t12'] < d['effect']['d100t8']
    return o, d


def brier(o):
    s = [(PROB[k] - float(v))**2 for k, v in o.items() if v is not None]
    return sum(s) / len(s) if s else None


def main():
    table = {}
    for f in sorted((OUT / 'runs').glob('*.json')):
        r = json.loads(f.read_text())
        table[r['job']['variant'], r['job']['stage'], r['job']['seed']] = r
    obs = observed()
    o, d = outcomes(table, obs)
    print('outcomes', o, 'brier', brier(o), 'right side', sum((PROB[k] >= .5) == v for k, v in o.items() if v is not None), 'of', sum(v is not None for v in o.values()))
    if (OUT / 'summary.json').exists():
        s = json.loads((OUT / 'summary.json').read_text())
        print('matches summary.json:', s['outcomes'] == o and abs(s['brier'] - brier(o)) < 1e-12)
    print('earlier arms: identical rules without dilution 14.43 points; assigned spread (w15) 7.22; hours baseline 13.78')
    for v in d['pred']:
        print(f"\n{v}: effect error {100 * d['effect'][v]:.2f} points | commitment-time sd {d['sd'][v]:.2f}, within founder {d['within'][v]:.2f}")
        for k in SEEDS:
            pairs = times_of_commitment(table[v, None, k])
            t = [x for _, x in pairs if x is not None]
            print('   history', k, 'GATA6-high', len(pairs), 'never committed', len(pairs) - len(t), 'commit times min/median/max', (min(t), float(np.median(t)), max(t)) if t else None, 'sd, within', spread(pairs))
        for l in ALL:
            start, end = table[v, None, SEEDS[0]]['windows'][l]
            und = sum(snap(table[v, None, k], start)['labels'].count(0) / len(snap(table[v, None, k], start)['labels']) for k in SEEDS) / 5
            line = f"  {l} ({start}, {end}) | undecided at start {und:.3f}, at end {d['undecided_end'][v][l]:.3f} | predicted control, treated, effect: " + ' '.join(f'{x:.3f}' for x in d['pred'][v][l])
            line += (' | observed ' + ' '.join(f"{obs[l][a]:.3f}" for a in ('control', 'treated', 'effect'))) if l in LITTERS else ' | frozen prediction, not scored'
            print(line, '| treated N-high by history', [snap(table[v, l, k], end)['labels'].count(1) for k in SEEDS])
    print('\nrun | complete | reached | wall s | error')
    for key, r in sorted(table.items(), key=lambda x: str(x[0])):
        print(*key, '|', good(r), '|', r.get('reached'), '|', round(r.get('wall', 0)), '|', r.get('error', '')[:150])


if __name__ == '__main__':
    sys.exit(main())
