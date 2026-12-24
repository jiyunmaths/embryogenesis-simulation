"""Independent check of single-cell-challenge-v1: recomputes every forecast outcome from the run files and the
written target list, without the study's scorer or its target rule.  Written before any registered outcome existed.
`outcomes(controls, runs, planned)` is also used by the tests on made-up tables."""
import json
import sys
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/single-cell-challenge-v1')
SEEDS = (1311, 1312, 1313, 1314, 1315)
PROB = dict(C1=.60, C2=.75, C3=.65, C4=.80, C5=.55, C6=.55, C7=.85, C8=.65, C9=.70, C10=.75)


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


def one(run, control):
    a = run['job']['target']
    start, stop, end = run['marks']
    line = lambda s: {x: (lab, st) for x, lab, st in zip(s['addresses'], s['labels'], s['state']) if x[:len(a)] == a or a[:len(x)] == x}
    r1, c1, r2, c2, c0 = (line(snap(run, stop)), line(snap(control, stop)), line(snap(run, end)), line(snap(control, end)), snap(control, start))
    (now, s_run), (was, s_con) = list(r1.values())[0], list(c1.values())[0]
    kids = [r2[x][0] for x in sorted(r2)]
    kids_control = [c2[x][0] for x in sorted(c2)]
    whole = dict(zip(snap(control, end)['addresses'], snap(control, end)['labels']))
    others = sum(whole.get(x) != lab for x, lab in zip(snap(run, end)['addresses'], snap(run, end)['labels']) if x[:len(a)] != a)
    k = c0['addresses'].index(a)
    return dict(seed=run['job']['seed'], target=a, kind=run['job']['kind'], inner=c0['inner'][k], memory=c0['memory'][k] if c0['memory'] else None,
                was=was, now=now, changed=now != was, g=s_run[1] / s_con[1], n=s_run[0] / s_con[0], kids=kids, kids_control=kids_control,
                agree=len(set(kids)) == 1, held=now != was and set(kids) == {now}, others=others,
                water=run['history'][-1]['water_pl'] / control['history'][-1]['water_pl'])


def outcomes(controls, runs, planned):
    o = dict.fromkeys(PROB)
    ok = all(good(controls.get(k)) for k in SEEDS)
    got = {(r['job']['seed'], r['job']['target']): r for r in runs}
    done = [got.get((p['seed'], p['target'])) for p in planned]
    o['C1'] = ok and len(planned) > 0 and all(good(r) for r in done)
    if ok:
        ends = [controls[k]['cells'][-1]['labels'] for k in SEEDS]
        o['C10'] = all(len(l) == 128 and 0 not in l for l in ends)
    rows = [one(r, controls[r['job']['seed']]) for r in done if good(r) and good(controls.get(r['job']['seed']))]
    if o['C1']:
        block, boost = [r for r in rows if r['kind'] == 'block'], [r for r in rows if r['kind'] == 'boost']
        nb, nu = sum(r['changed'] for r in block), sum(r['changed'] for r in boost)
        if boost:
            o['C2'] = nu / len(boost) >= .8
        if block:
            o['C3'] = nb >= 1 and nb / len(block) <= .6
            firm = [r for r in block if r['memory'] is not None and r['memory'] >= .5]
            if firm:
                o['C4'] = not any(r['changed'] for r in firm)
        if nu:
            o['C5'] = sum(r['held'] for r in boost) >= .5 * nu
        if nb:
            o['C6'] = sum(r['held'] for r in block) >= .5 * nb
        o['C7'] = all(r['agree'] for r in rows)
        o['C8'] = sum(r['others'] <= 1 for r in rows) / len(rows) >= .8
        o['C9'] = all(abs(r['water'] - 1.) <= .05 for r in rows)
    return o, rows


def brier(o):
    s = [(PROB[k] - float(v))**2 for k, v in o.items() if v is not None]
    return sum(s) / len(s) if s else None


def main():
    controls, runs = {}, []
    for f in sorted((OUT / 'runs').glob('*.json')):
        r = json.loads(f.read_text())
        if r['job']['target'] is None:
            controls[r['job']['seed']] = r
        else:
            runs.append(r)
    planned = json.loads((OUT / 'targets.json').read_text())
    o, rows = outcomes(controls, runs, planned)
    print('outcomes', o, 'brier', brier(o), 'right side', sum((PROB[k] >= .5) == v for k, v in o.items() if v is not None), 'of', sum(v is not None for v in o.values()))
    if (OUT / 'summary.json').exists():
        s = json.loads((OUT / 'summary.json').read_text())
        print('matches summary.json:', s['outcomes'] == o and abs(s['brier'] - brier(o)) < 1e-12)
    print('\ncontrols: seed | complete | cells, counts at end | counts at pulse start | water pL at end | first opening-free check: share')
    for k in SEEDS:
        r = controls.get(k)
        if r:
            l, l0 = r['cells'][-1]['labels'], r['cells'][0]['labels']
            print(k, '|', good(r), '|', len(l), [l.count(x) for x in (1, -1, 0)], '|', len(l0), [l0.count(x) for x in (1, -1, 0)], '|', round(r['history'][-1]['water_pl'], 1), '|', r['history'][-1]['share'], '|', r.get('error', '')[:150])
    print('\nseed target kind | inner | memory at start | label control -> at pulse end | GATA6 ratio, NANOG ratio at pulse end | daughters (control) | held | other cells changed | water ratio')
    for r in rows:
        print(r['seed'], r['target'], r['kind'], '|', r['inner'], '|', None if r['memory'] is None else round(r['memory'], 3), '|', r['was'], '->', r['now'], '|',
              round(r['g'], 3), round(r['n'], 3), '|', r['kids'], r['kids_control'], '|', r['held'], '|', r['others'], '|', round(r['water'], 4))
    print('\nplanned', len(planned), '| run | complete | wall s | error')
    for r in runs:
        print(r['job']['seed'], r['job']['target'], r['job']['kind'], '|', good(r), '|', round(r.get('wall', 0)), '|', r.get('error', '')[:150])


if __name__ == '__main__':
    sys.exit(main())
