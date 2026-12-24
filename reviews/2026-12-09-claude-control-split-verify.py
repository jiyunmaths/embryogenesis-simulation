"""Independent check of control-split-v1: recomputes every forecast outcome from the run files without the scorer.

Written before any registered outcome existed.  `outcomes(table, reference)` is also used by the tests on made-up tables.
"""
import json
import sys
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/control-split-v1')
REF = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-graded-v1/runs')
SEEDS = (1311, 1312, 1313, 1314, 1315)
GAIN = [('g070', .70), ('g085', .85), ('g0925', .925), ('base', 1.), ('g1075', 1.075), ('g115', 1.15), ('g130', 1.30), ('g150', 1.50)]
OTHER = ['x3', 'cue0']
PROB = dict(C1=.85, C2=.85, C3=.60, C4=.70, C5=.50, C6=.45, C7=.65, C8=.70, C9=.45, C10=.35)
END = 34.5


def last(run):
    if run is None or 'error' in run:
        return None
    for c in run['cells']:
        if abs(c['t'] - END) < 1e-9:
            return c
    return None


def outcomes(table, reference):
    names = [g for g, _ in GAIN] + OTHER
    ends = {(v, k): last(table.get((v, k))) for v in names for k in SEEDS}
    whole = {v: all(ends[v, k] is not None for k in SEEDS) for v in names}
    count = lambda v, k, x: ends[v, k]['labels'].count(x)
    share = lambda v, k: count(v, k, 1) / len(ends[v, k]['labels'])
    avg = lambda v: sum(share(v, k) for k in SEEDS) / len(SEEDS)
    o = dict.fromkeys(PROB)
    o['C1'] = all(whole.values())
    if whole['base']:
        o['C2'] = all(dict(zip(ends['base', k]['addresses'], ends['base', k]['labels'])) == reference(k) for k in SEEDS)
    if all(whole[g] for g, _ in GAIN):
        order = [g for g, _ in sorted(GAIN, key=lambda x: x[1])]
        o['C3'] = not any(avg(order[i + 1]) > avg(order[i]) + .01 for i in range(len(order) - 1))
        o['C6'] = any(.38 <= avg(g) <= .48 and min(share(g, k) for k in SEEDS) >= .30 and max(share(g, k) for k in SEEDS) <= .55
                      for g, _ in GAIN if g != 'base')
        flags = [count(g, k, 1) % 8 == 0 for g, x in GAIN if x >= .85 for k in SEEDS]
        o['C9'] = sum(flags) / len(flags) >= .8
    if whole['base'] and whole['x3'] and whole['cue0']:
        o['C4'] = max(abs(avg('x3') - avg('base')), abs(avg('cue0') - avg('base'))) <= .05
    if whole['g115']:
        o['C5'] = .33 <= avg('g115') <= .45
    if whole['g070']:
        o['C7'] = sum(share('g070', k) >= .95 for k in SEEDS) >= 4
    if o['C1']:
        o['C8'] = not any(count(v, k, 0) for v in names for k in SEEDS)
    if whole['g150'] and whole['g115']:
        o['C10'] = avg('g150') <= avg('g115') - .05
    return o


def brier(o):
    s = [(PROB[k] - float(v))**2 for k, v in o.items() if v is not None]
    return sum(s) / len(s) if s else None


def reference(seed):
    run = json.loads((REF / f'w15-control-{seed}.json').read_text())
    c = [x for x in run['cells'] if abs(x['t'] - END) < 1e-9][0]
    return dict(zip(c['addresses'], c['labels']))


def main():
    table = {}
    for v in [g for g, _ in GAIN] + OTHER:
        for k in SEEDS:
            p = OUT / 'runs' / f'{v}-{k}.json'
            if p.exists():
                table[v, k] = json.loads(p.read_text())
    o = outcomes(table, reference)
    right = sum((PROB[k] >= .5) == v for k, v in o.items() if v is not None)
    print('outcomes', o, 'brier', brier(o), 'right side', right, 'of', sum(v is not None for v in o.values()))
    summary = OUT / 'summary.json'
    if summary.exists():
        s = json.loads(summary.read_text())
        print('matches summary.json:', s['outcomes'] == o and abs(s['brier'] - brier(o)) < 1e-12)
    print('\nvariant | NANOG-high of cells by history | mean fraction | inner-cell fraction by history | pure 4-cell founders | undecided | devices')
    for v in [g for g, _ in GAIN] + OTHER:
        rows = [table.get((v, k)) for k in SEEDS]
        if any(last(r) is None for r in rows):
            print(v, 'incomplete', [(r or {}).get('reached') for r in rows], [(r or {}).get('error', '')[:120] for r in rows])
            continue
        ends = [last(r) for r in rows]
        high = [e['labels'].count(1) for e in ends]
        inner = [[x for x, i in zip(e['labels'], e['inner']) if i] for e in ends]
        pure = []
        for e in ends:
            groups = {}
            for a, x in zip(e['addresses'], e['labels']):
                groups.setdefault(a[:2], set()).add(x)
            pure.append(sum(len(g) == 1 for g in groups.values()))
        print(v, '|', [f"{h}/{len(e['labels'])}" for h, e in zip(high, ends)], '|', round(sum(h / len(e['labels']) for h, e in zip(high, ends)) / 5, 4),
              '|', [f"{i.count(1)}/{len(i)}" for i in inner], '|', pure, '|', [e['labels'].count(0) for e in ends], '|', sorted({r['device'] for r in rows}))
    print('\nrun | reached | wall s | cavity water at end | first undecided-free time')
    for (v, k), r in sorted(table.items()):
        free = next((h['t'] for i, h in enumerate(r['history']) if all(g['counts'][2] == 0 for g in r['history'][i:])), None)
        print(v, k, '|', r.get('reached'), '|', round(r.get('wall', 0)), '|', (r.get('end') or {}).get('water'), '|', free, '|', r.get('error', '')[:150])


if __name__ == '__main__':
    sys.exit(main())
