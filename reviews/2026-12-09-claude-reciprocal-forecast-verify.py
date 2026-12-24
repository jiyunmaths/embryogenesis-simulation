"""Independent check of reciprocal-forecast-v1: recomputes every forecast outcome and the prediction tables from the
run files, without the study's scorer.  Written before any registered outcome existed.  `outcomes(table)` is also
used by the tests on made-up tables.  No embryo data are read."""
import json
import sys
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/reciprocal-forecast-v1')
SEEDS = (1311, 1312, 1313, 1314, 1315)
STAGES = ['041114_R5', '072814_R3P', '032514_R4', '051514_R3', 'late_R4', 'late_R6']
SEQ = ['block-release', 'add-release', 'add-block']
ARMS = ['control'] + ['add-' + s for s in STAGES] + SEQ
PROB = dict(R1=.70, R2=.75, R3=.60, R4=.65, R5=.80, R6=.70, R7=.50)


def good(r):
    if r is None or 'error' in r:
        return False
    times = [c['t'] for c in r['cells']]
    net = r['ledger']['influx'] - r['ledger']['efflux']
    return (r['end']['t'] == r['planned_end'] and not r['status'] and r['ledger']['residual_abs'] <= 1e-5 * net + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.
            and all(any(abs(t - m) < 1e-9 for t in times) for m in r['marks']))


def frac(r, t, x, inner=False):
    s = [c for c in r['cells'] if abs(c['t'] - t) < 1e-9][0]
    v = [l for l, i in zip(s['labels'], s['inner']) if i or not inner]
    return v.count(x) / len(v) if v else None


def outcomes(table):
    o, d = dict.fromkeys(PROB), {}
    o['R1'] = all(good(table.get((a, k))) for a in ARMS for k in SEEDS)
    if not o['R1']:
        return o, d
    avg = lambda v: sum(v) / len(v)
    for s in STAGES:
        start, end = table['control', SEEDS[0]]['windows'][s]
        c = [frac(table['control', k], end, 1) for k in SEEDS]
        a = [frac(table['add-' + s, k], end, 1) for k in SEEDS]
        d['add-' + s] = dict(control=avg(c), treated=avg(a), effect=avg(a) - avg(c), treated_by_history=a,
                             gata6=avg([frac(table['add-' + s, k], end, -1) for k in SEEDS]),
                             undecided=avg([frac(table['add-' + s, k], end, 0) for k in SEEDS]))
    for q in SEQ:
        off, late = table[q, SEEDS[0]]['marks']
        d[q] = {when: dict(nanog=[frac(table[arm, k], t, 1) for k in SEEDS], gata6=[frac(table[arm, k], t, -1) for k in SEEDS],
                           undecided=[frac(table[arm, k], t, 0) for k in SEEDS])
                for when, arm, t in (('switch', q, off), ('end', q, late), ('control_switch', 'control', off), ('control_end', 'control', late))}
    o['R2'] = d['add-041114_R5']['treated'] <= .05
    o['R3'] = d['add-late_R6']['effect'] <= -.30
    o['R4'] = sum(g >= .25 for g in d['block-release']['end']['gata6']) >= 4
    o['R5'] = sum(n <= .05 for n in d['add-release']['end']['nanog']) >= 4
    o['R6'] = avg(d['add-block']['end']['nanog']) <= .10
    o['R7'] = avg(d['block-release']['end']['nanog']) - avg(d['block-release']['control_end']['nanog']) >= .10
    return o, d


def brier(o):
    s = [(PROB[k] - float(v))**2 for k, v in o.items() if v is not None]
    return sum(s) / len(s) if s else None


def main():
    table = {}
    for f in sorted((OUT / 'runs').glob('*.json')):
        r = json.loads(f.read_text())
        table[r['job']['arm'], r['job']['seed']] = r
    o, d = outcomes(table)
    print('outcomes', o, 'brier', brier(o), 'right side', sum((PROB[k] >= .5) == v for k, v in o.items() if v is not None), 'of', sum(v is not None for v in o.values()))
    if (OUT / 'summary.json').exists():
        s = json.loads((OUT / 'summary.json').read_text())
        print('matches summary.json:', s['outcomes'] == o and abs(s['brier'] - brier(o)) < 1e-12)
    r3 = lambda v: [round(x, 3) for x in v]
    if d:
        print('\nsignal added from a stage to its window end | NANOG-high control, treated, effect | GATA6-high, undecided treated | treated NANOG-high by history')
        for s in STAGES:
            x = d['add-' + s]
            print(' ', s, table['control', SEEDS[0]]['windows'][s], '|', round(x['control'], 3), round(x['treated'], 3), round(x['effect'], 3), '|', round(x['gata6'], 3), round(x['undecided'], 3), '|', r3(x['treated_by_history']))
        for q in SEQ:
            print('\n' + q, table[q, SEEDS[0]]['marks'])
            for when in ('switch', 'end', 'control_switch', 'control_end'):
                x = d[q][when]
                print('  ', when, '| NANOG-high', r3(x['nanog']), '| GATA6-high', r3(x['gata6']), '| undecided', r3(x['undecided']))
            print('   inner cells only at end: NANOG-high', [None if frac(table[q, k], table[q, k]['marks'][1], 1, True) is None else round(frac(table[q, k], table[q, k]['marks'][1], 1, True), 3) for k in SEEDS],
                  '| cells', [r['history'][-1]['n'] for r in (table[q, k] for k in SEEDS)], '| water pL', [round(table[q, k]['history'][-1]['water_pl'], 1) for k in SEEDS])
    print('\nrun | complete | reached | wall s | error')
    for key, r in sorted(table.items(), key=lambda x: str(x[0])):
        print(*key, '|', good(r), '|', r.get('reached'), '|', round(r.get('wall', 0)), '|', r.get('error', '')[:150])


if __name__ == '__main__':
    sys.exit(main())
