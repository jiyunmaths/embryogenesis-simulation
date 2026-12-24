"""Independent check of division-128-v1: recomputes every forecast outcome from the run files, the reference control
runs and the prepared calibration files, without the study's scorer.  Written before any registered outcome existed.
`outcomes(table, obs, ref)` is also used by the tests on made-up tables.  Late litters are never read."""
import json
import sys
from pathlib import Path

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = ROOT / 'division-128-v1'
DATA = ROOT / 'saiz2016-stage-response/prepared'
SEEDS = (1311, 1312, 1313, 1314, 1315)
LITTERS = ['041114_R5', '072814_R3P', '032514_R4', '051514_R3']
ALL = LITTERS + ['late_R4', 'late_R6']
PROB = dict(D1=.70, D2=.85, D3=.75, D4=.80, D5=.75, D6=.65, D7=.70, D8=.70, D9=.60, D10=.40, D11=.65)
W15 = .07216825043928854


def observed():
    embryos = json.loads((DATA / 'calibration_embryos.json').read_text())
    records = [r for r in json.loads((DATA / 'split.json').read_text())['records'] if r['split'] == 'calibration']
    obs = {}
    for l in LITTERS:
        arm = lambda tr: [embryos[r['Embryo_ID']]['p_epi'] for r in records if r['Experiment'] == l and r['Treatment'] == tr]
        c, t = arm('Control'), arm('PD03_1')
        obs[l] = dict(control=sum(c) / len(c), treated=sum(t) / len(t), effect=sum(t) / len(t) - sum(c) / len(c))
    return obs


def reference():
    out = {}
    for k in SEEDS:
        r = json.loads((ROOT / f'commitment-graded-v1/runs/w15-control-{k}.json').read_text())
        out[k] = [h['labels'] for h in r['history'] if abs(h['t'] - 16.625) < 1e-9][0]
    return out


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


def outcomes(table, obs, ref, t64=16.625):
    o, d = dict.fromkeys(PROB), {}
    o['D1'] = all(good(table.get((s, k))) for s in [None] + ALL for k in SEEDS)
    if all(good(table.get((None, k))) for k in SEEDS):
        same, near, clean, kept, total, one, big, inner = 0, 0, 0, 0, 0, 0, 0, 0
        d['rows'] = []
        for k in SEEDS:
            r = table[None, k]
            a, z, h = snap(r, t64), r['cells'][-1], r['history'][-1]
            same += a['labels'] == ref[k]
            fa, fz = a['labels'].count(1) / len(a['labels']), z['labels'].count(1) / len(z['labels'])
            near += abs(fa - fz) <= .05
            clean += 0 not in z['labels'] and len(z['labels']) == 128
            for addr, lab in zip(a['addresses'], a['labels']):
                if lab == 0:
                    continue
                total += 1
                kept += all(y == lab for x, y in zip(z['addresses'], z['labels']) if x[:len(addr)] == addr)
            one += h['share'] is not None and h['share'] >= .95
            big += h['water_pl'] >= 100.
            inner += h['inner'] >= 28
            d['rows'].append((k, a['labels'] == ref[k], len(z['labels']), a['labels'].count(1), z['labels'].count(1), z['labels'].count(0),
                              h['share'], h['water_pl'], h['inner']))
        d['kept'] = (kept, total)
        o.update(D2=same == 5, D3=near >= 4, D4=clean == 5, D5=total > 0 and kept / total >= .95, D6=one >= 4, D7=big >= 4, D8=inner >= 4)
    if o['D1']:
        d['pred'] = {}
        for l in ALL:
            end = table[None, SEEDS[0]]['windows'][l][1]
            frac = lambda r: snap(r, end)['labels'].count(1) / len(snap(r, end)['labels'])
            c = sum(frac(table[None, k]) for k in SEEDS) / 5
            t = sum(frac(table[l, k]) for k in SEEDS) / 5
            d['pred'][l] = (c, t, t - c)
        d['effect'] = sum(abs(d['pred'][l][2] - obs[l]['effect']) for l in LITTERS) / 4
        o['D9'] = d['effect'] < .1378
        o['D10'] = d['effect'] <= W15 + .03
        o['D11'] = all(d['pred'][l][0] + .05 <= d['pred'][l][1] <= .95 for l in ('032514_R4', '051514_R3'))
    return o, d


def brier(o):
    s = [(PROB[k] - float(v))**2 for k, v in o.items() if v is not None]
    return sum(s) / len(s) if s else None


def main():
    table = {}
    for f in sorted((OUT / 'runs').glob('*.json')):
        r = json.loads(f.read_text())
        table[r['job']['stage'], r['job']['seed']] = r
    obs = observed()
    o, d = outcomes(table, obs, reference())
    print('outcomes', o, 'brier', brier(o), 'right side', sum((PROB[k] >= .5) == v for k, v in o.items() if v is not None), 'of', sum(v is not None for v in o.values()))
    if (OUT / 'summary.json').exists():
        s = json.loads((OUT / 'summary.json').read_text())
        print('matches summary.json:', s['outcomes'] == o and abs(s['brier'] - brier(o)) < 1e-12)
    print('\nhistory | labels at 64 cells equal reference | cells at end | N-high at 64 | N-high at end | undecided at end | lead share | cavity pL | inner cells')
    for row in d.get('rows', []):
        print(*row, sep=' | ')
    print('lineages keeping their 64-cell label in all descendants:', d.get('kept'))
    for k in SEEDS:
        r = table.get((None, k))
        if r:
            pick = [h for h in r['history'] if abs(h['t'] % 2.) < 1e-9 and h['t'] >= 16]
            print(' ', k, [(h['t'], h['n'], h['counts'], h['inner'], round(h['water_pl'], 1)) for h in pick])
    if 'pred' in d:
        print(f"\neffect error {100 * d['effect']:.2f} points (reference stopping at 64 cells 7.22; hours baseline 13.78)")
        for l in ALL:
            start, end = table[None, SEEDS[0]]['windows'][l]
            line = f"  {l} ({start}, {end}) | cells at start {[len(snap(table[None, k], start)['labels']) for k in SEEDS]} | predicted control, treated, effect: " + ' '.join(f'{x:.3f}' for x in d['pred'][l])
            line += (' | observed ' + ' '.join(f"{obs[l][a]:.3f}" for a in ('control', 'treated', 'effect'))) if l in LITTERS else ' | frozen prediction, not scored'
            print(line, '| treated N-high by history', [snap(table[l, k], end)['labels'].count(1) for k in SEEDS])
    print('\nrun | complete | reached | wall s | error')
    for key, r in sorted(table.items(), key=lambda x: str(x[0])):
        print(*key, '|', good(r), '|', r.get('reached'), '|', round(r.get('wall', 0)), '|', r.get('error', '')[:150])


if __name__ == '__main__':
    sys.exit(main())
