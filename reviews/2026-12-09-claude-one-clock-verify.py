"""Independent check of one-clock-v1: recomputes every forecast outcome from the run files, the reference run files
and the prepared calibration files, without the study's scorer.  Written before any registered outcome existed.
`outcomes(table, ref, obs)` is also used by the tests on made-up tables.  Late litters are never read."""
import json
import sys
from pathlib import Path

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = ROOT / 'one-clock-v1'
DATA = ROOT / 'saiz2016-stage-response/prepared'
SEEDS = (1311, 1312, 1313, 1314, 1315)
LITTERS = ['041114_R5', '072814_R3P', '032514_R4', '051514_R3']
HOURS = dict(zip(LITTERS, (29., 24., 20., 24.)))
ALL = LITTERS + ['late_R4', 'late_R6']
PROB = dict(K1=.75, K2=.80, K3=.70, K4=.70, K5=.85, K6=.70, K7=.70, K8=.60, K9=.70, K10=.55, K11=.60)
W15, BASELINE, END, UNIT_H = .07216825043928854, .13778451231550554, 34.5, 1.6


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
    ref = {}
    for k in SEEDS:
        c = json.loads((ROOT / f'control-split-v1/runs/base-{k}.json').read_text())
        g = json.loads((ROOT / f'commitment-graded-v1/runs/w15-control-{k}.json').read_text())
        end = [x for x in c['cells'] if abs(x['t'] - END) < 1e-9][0]
        first = [x for x in g['cells'] if abs(x['t'] - 10.) < 1e-9][0]['labels']
        ref[k] = dict(end=dict(zip(end['addresses'], end['labels'])), undecided_start=first.count(0) / len(first))
    return ref


def ok(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def at(r, t, field):
    return [h[field] for h in r['history'] if abs(h['t'] - t) < 1e-9][0]


def cells(r, t):
    return [x for x in r['cells'] if abs(x['t'] - t) < 1e-9][0]


def free_of_undecided(r):
    last = None
    for h in reversed(r['history']):
        if h['counts'][2]:
            break
        last = h['t']
    return last


def outcomes(table, ref, obs):
    o = dict.fromkeys(PROB)
    wanted = [(v, None, k) for v in ('clock', 'limited', 'early') for k in SEEDS] + [('early', s, k) for s in ALL for k in SEEDS]
    o['K1'] = all(ok(table.get(w)) for w in wanted)
    whole = {v: all(ok(table.get((v, None, k))) for k in SEEDS) for v in ('clock', 'limited', 'early')}
    runs = lambda v: [table[v, None, k] for k in SEEDS]
    d = {}
    if whole['clock']:
        o['K2'] = sum(at(r, 20., 'water_pl') >= 200. for r in runs('clock')) >= 4
    if whole['limited']:
        rates = [(at(r, 28., 'water_pl') - at(r, 20., 'water_pl')) / (8. * UNIT_H) for r in runs('limited')]
        d['limited_rate'] = sum(rates) / 5
        o['K3'] = 6. <= d['limited_rate'] <= 16.
        same = [dict(zip(cells(r, END)['addresses'], cells(r, END)['labels'])) == ref[k]['end'] for r, k in zip(runs('limited'), SEEDS)]
        o['K8'] = sum(same) >= 4
    if whole['early']:
        e = runs('early')
        o['K4'] = sum(at(r, 16.625, 'water_pl') >= 130. for r in e) >= 4
        o['K5'] = all(bool(r['opened']) and free_of_undecided(r) is not None and min(r['opened']) < free_of_undecided(r) for r in e)
        o['K6'] = sum((r['history'][-1]['share'] or 0.) >= .95 for r in e) >= 4
        o['K7'] = all(abs(cells(r, END)['labels'].count(1) - list(ref[k]['end'].values()).count(1)) <= 2 for r, k in zip(e, SEEDS))
        start = e[0]['windows']['041114_R5'][0]
        und = sum(cells(r, start)['labels'].count(0) / len(cells(r, start)['labels']) for r in e) / 5
        d['undecided'] = (und, sum(ref[k]['undecided_start'] for k in SEEDS) / 5)
        o['K11'] = abs(d['undecided'][0] - d['undecided'][1]) < .15
        if all(ok(table.get(('early', s, k))) for s in ALL for k in SEEDS):
            share = lambda r, t: cells(r, t)['labels'].count(1) / len(cells(r, t)['labels'])
            pred = {}
            for l in ALL:
                end = e[0]['windows'][l][1]
                c = sum(share(r, end) for r in e) / 5
                t = sum(share(table['early', l, k], end) for k in SEEDS) / 5
                pred[l] = (c, t, t - c)
            d['pred'] = pred
            d['effect'] = sum(abs(pred[l][2] - obs[l]['effect']) for l in LITTERS) / 4
            o['K9'] = d['effect'] < BASELINE
            o['K10'] = d['effect'] <= W15 + .03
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
    o, d = outcomes(table, reference(), obs)
    print('outcomes', o, 'brier', brier(o), 'right side', sum((PROB[k] >= .5) == v for k, v in o.items() if v is not None), 'of', sum(v is not None for v in o.values()))
    if (OUT / 'summary.json').exists():
        s = json.loads((OUT / 'summary.json').read_text())
        print('matches summary.json:', s['outcomes'] == o and abs(s['brier'] - brier(o)) < 1e-12)
    print('details', {k: v for k, v in d.items() if k != 'pred'})
    print('\nvariant seed | first opening | fates settled | water pL at 16.625, 20, 28, 34.5 | lead share at end | NANOG-high at end (reference) | pockets opened')
    ref = reference()
    for v in ('clock', 'limited', 'early'):
        for k in SEEDS:
            r = table.get((v, None, k))
            if not ok(r):
                print(v, k, 'unfinished', (r or {}).get('reached'), (r or {}).get('error', '')[:200]); continue
            print(v, k, '|', round(min(r['opened']), 3) if r['opened'] else None, '|', free_of_undecided(r), '|', [round(at(r, t, 'water_pl'), 1) for t in (16.625, 20., 28., END)],
                  '|', r['history'][-1]['share'], '|', cells(r, END)['labels'].count(1), '(%d)' % list(ref[k]['end'].values()).count(1), '|', len(r['opened']))
    if 'pred' in d:
        print(f"\nearly: effect error {100 * d['effect']:.2f} points (reference 7.22, hours baseline 13.78)")
        for l in ALL:
            line = f"  {l} | predicted control, treated, effect: " + ' '.join(f'{x:.3f}' for x in d['pred'][l])
            if l in LITTERS:
                line += ' | observed ' + ' '.join(f"{obs[l][a]:.3f}" for a in ('control', 'treated', 'effect'))
            else:
                line += ' | frozen prediction, not scored'
            print(line, '| treated N-high by history', [cells(table['early', l, k], table['early', l, k]['planned_end'])['labels'].count(1) for k in SEEDS])
    print('\nrun | finished | wall s | solver status | surface area max | ledger residual | error')
    for key, r in sorted(table.items(), key=lambda x: str(x[0])):
        print(*key, '|', ok(r), '|', round(r.get('wall', 0)), '|', r.get('status'), '|', r.get('surface_area_max'), '|', (r.get('ledger') or {}).get('residual_abs'), '|', r.get('error', '')[:150])


if __name__ == '__main__':
    sys.exit(main())
