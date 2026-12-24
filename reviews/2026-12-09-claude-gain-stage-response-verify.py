"""Independent check of gain-stage-response-v1: recomputes every forecast outcome from the run files and the prepared
calibration files, without the study's scorer.  Written before any registered outcome existed.
`outcomes(table, obs)` is also used by the tests on made-up tables.  Late litters are never read."""
import json
import sys
from pathlib import Path

ROOT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = ROOT / 'gain-stage-response-v1'
DATA = ROOT / 'saiz2016-stage-response/prepared'
SEEDS = (1311, 1312, 1313, 1314, 1315)
LITTERS = ['041114_R5', '072814_R3P', '032514_R4', '051514_R3']
HOURS = dict(zip(LITTERS, (29., 24., 20., 24.)))
ALL = LITTERS + ['late_R4', 'late_R6']
PROB = dict(R1=.85, R2=.80, R3=.60, R4=.35, R5=.65, R6=.75, R7=.80, R8=.03, R9=.45, R10=.70)
W15_EFFECT, W15_CONTROL = .07216825043928854, .09785373644069298


def observed():
    embryos = json.loads((DATA / 'calibration_embryos.json').read_text())
    records = [r for r in json.loads((DATA / 'split.json').read_text())['records'] if r['split'] == 'calibration']
    obs = {}
    for l in LITTERS:
        arm = lambda tr: [embryos[r['Embryo_ID']]['p_epi'] for r in records if r['Experiment'] == l and r['Treatment'] == tr]
        c, t = arm('Control'), arm('PD03_1')
        obs[l] = dict(control=sum(c) / len(c), treated=sum(t) / len(t))
        obs[l]['effect'] = obs[l]['treated'] - obs[l]['control']
    return obs


def good(r):
    if r is None or 'error' in r:
        return False
    times = [c['t'] for c in r['cells']]
    net = r['ledger']['influx'] - r['ledger']['efflux']
    return (r['end']['t'] == r['planned_end'] and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * net + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.
            and all(any(abs(t - m) < 1e-9 for t in times) for m in r['marks']))


def share(r, t):
    c = [x for x in r['cells'] if abs(x['t'] - t) < 1e-9][0]
    return c['labels'].count(1) / len(c['labels'])


def predictions(table):
    pred = {}
    for l in ALL:
        end = table[None, SEEDS[0]]['windows'][l][1]
        c = sum(share(table[None, k], end) for k in SEEDS) / len(SEEDS)
        t = sum(share(table[l, k], end) for k in SEEDS) / len(SEEDS)
        pred[l] = dict(control=c, treated=t, effect=t - c)
    return pred


def hours_baseline(obs):
    """Leave-one-out straight line of effect on exposure hours."""
    out = {}
    for l in LITTERS:
        rest = [m for m in LITTERS if m != l]
        mx = sum(HOURS[m] for m in rest) / 3
        my = sum(obs[m]['effect'] for m in rest) / 3
        sxx = sum((HOURS[m] - mx)**2 for m in rest)
        slope = sum((HOURS[m] - mx) * (obs[m]['effect'] - my) for m in rest) / sxx if sxx else 0.
        out[l] = max(-1., min(1., my + slope * (HOURS[l] - mx)))
    return sum(abs(out[l] - obs[l]['effect']) for l in LITTERS) / 4


def outcomes(table, obs):
    o = dict.fromkeys(PROB)
    wanted = [(s, k) for s in [None] + ALL for k in SEEDS]
    o['R1'] = all(good(table.get(w)) for w in wanted) and len(table) == len(wanted)
    if not o['R1']:
        return o, None
    p = predictions(table)
    err = {l: {a: p[l][a] - obs[l][a] for a in ('control', 'treated', 'effect')} for l in LITTERS}
    effect = sum(abs(err[l]['effect']) for l in LITTERS) / 4
    control = sum(abs(err[l]['control']) for l in LITTERS) / 4
    o['R2'] = min(p[l]['control'] for l in LITTERS) >= .40 and max(p[l]['control'] for l in LITTERS) <= .46
    o['R3'] = effect < hours_baseline(obs)
    o['R4'] = effect < W15_EFFECT
    o['R5'] = all(p[l]['control'] + .05 <= p[l]['treated'] <= .95 for l in ('032514_R4', '051514_R3'))
    o['R6'] = p['041114_R5']['treated'] >= .95
    o['R7'] = control < W15_CONTROL
    o['R8'] = max(abs(e) for l in LITTERS for e in err[l].values()) <= .10
    o['R9'] = abs(err['072814_R3P']['effect']) <= .10
    o['R10'] = p['late_R6']['effect'] < .15
    return o, dict(pred=p, err=err, effect=effect, control=control, hours=hours_baseline(obs))


def brier(o):
    s = [(PROB[k] - float(v))**2 for k, v in o.items() if v is not None]
    return sum(s) / len(s)


def main():
    table = {}
    for s in [None] + ALL:
        for k in SEEDS:
            f = OUT / 'runs' / f"{s or 'control'}-{k}.json"
            if f.exists():
                table[s, k] = json.loads(f.read_text())
    obs = observed()
    o, d = outcomes(table, obs)
    print('outcomes', o, 'brier', brier(o), 'right side', sum((PROB[k] >= .5) == v for k, v in o.items() if v is not None), 'of', sum(v is not None for v in o.values()))
    if (OUT / 'summary.json').exists():
        s = json.loads((OUT / 'summary.json').read_text())
        print('matches summary.json:', s['outcomes'] == o and abs(s['brier'] - brier(o)) < 1e-12)
    if d:
        print(f"effect error {100 * d['effect']:.2f} points (w15 at gain 1: {100 * W15_EFFECT:.2f}; hours baseline {100 * d['hours']:.2f}); "
              f"mean control error {100 * d['control']:.2f} points (w15 {100 * W15_CONTROL:.2f})")
        for l in ALL:
            start, end = table[None, SEEDS[0]]['windows'][l]
            first = [x for x in table[None, SEEDS[0]]['cells'] if abs(x['t'] - start) < 1e-9][0]
            und = sum([x for x in table[None, k]['cells'] if abs(x['t'] - start) < 1e-9][0]['labels'].count(0) for k in SEEDS) / (5 * len(first['labels']))
            line = f"  {l} ({start}, {end}) | undecided at start {und:.3f} | predicted control, treated, effect: " + ' '.join(f"{d['pred'][l][a]:.3f}" for a in ('control', 'treated', 'effect'))
            if l in LITTERS:
                line += ' | observed ' + ' '.join(f"{obs[l][a]:.3f}" for a in ('control', 'treated', 'effect')) + ' | errors ' + ' '.join(f"{d['err'][l][a]:+.3f}" for a in ('control', 'treated', 'effect'))
            else:
                line += ' | frozen prediction, not scored'
            ends = [[x for x in table[l, k]['cells'] if abs(x['t'] - end) < 1e-9][0]['labels'] for k in SEEDS]
            print(line, '| treated N/G/undecided:', [(e.count(1), e.count(-1), e.count(0)) for e in ends])
    print('\nrun | complete | reached | wall s | device | error')
    for (s, k), r in sorted(table.items(), key=lambda x: (str(x[0][0]), x[0][1])):
        print(s or 'control', k, '|', good(r), '|', r.get('reached'), '|', round(r.get('wall', 0)), '|', r.get('device'), '|', r.get('error', '')[:150])


if __name__ == '__main__':
    sys.exit(main())
