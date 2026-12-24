"""Independent check of cavity-interface-memory-v1.  Written before any outcome was read.

Reads targets.json and the run files directly and recomputes classes, categories and forecasts with its own code.
"""
import json
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/cavity-interface-memory-v1')
SEEDS = (1311, 1312, 1313, 1314, 1315)
P = dict(M1=.65, M2=.80, M3=.40, M4=.85, M5=.80, M6=.70, M7=.60, M8=.80, M9=.75, M10=.80)


def good(r):
    if r is None or 'error' in r or r['reached'] != r['planned_end'] or r['status']:
        return False
    led = r['ledger']
    return (led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9 and r['envelope_vol_error'] < 1e-9
            and r['surface_area_max'] == 0. and len(r['cells']) == 3)


def fname(t):
    return f"{t['target']}-{t['kind']}{'-replay' if t['replay'] else ''}-{t['seed']}"


def load(n):
    p = OUT / 'runs' / f'{n}.json'
    return json.loads(p.read_text()) if p.exists() else None


def family(snap, a):
    return {x: lab for x, lab in zip(snap['addresses'], snap['labels']) if x.startswith(a) or a.startswith(x)}


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    plan = json.loads((OUT / 'targets.json').read_text())
    controls = {k: load(f'control-{k}') for k in SEEDS}
    runs = {fname(t): load(fname(t)) for t in plan}
    o = dict.fromkeys(P)
    o['M1'] = all(good(c) for c in controls.values()) and bool(plan) and all(good(r) for r in runs.values())
    print('controls: seed | clean | cells at end, counts | water pL | classes at pulse start (lining, inner, outer)')
    for k, c in controls.items():
        first, last = c['cells'][0], c['cells'][-1]
        lin = set(first['lining'])
        cls = ['inner' if i else 'lining' if a in lin else 'outer' for a, i in zip(first['addresses'], first['inner'])]
        print(k, '|', good(c), '|', len(last['labels']), [last['labels'].count(x) for x in (1, -1, 0)], '|', round(c['history'][-1]['water_pl'], 1),
              '|', [cls.count(x) for x in ('lining', 'inner', 'outer')])
    real = [t for t in plan if t['kind'] != 'sham']
    o['M2'] = all(any(t['seed'] == k and t['cls'] == 'lining' and t['kind'] == kind for t in real) for k in SEEDS for kind in ('block', 'boost'))
    o['M3'] = sum(any(t['seed'] == k and t['cls'] == 'inner' for t in real) for k in SEEDS) >= 3
    rows = []
    print('\nseed target class kind replay | memory at start | label control -> at pulse end | descendants (control) | category | others changed | wall s')
    for t in plan:
        r, c = runs[fname(t)], controls[t['seed']]
        if not good(r):
            print(fname(t), 'INCOMPLETE', (r or {}).get('error', '')[:150])
            continue
        a = t['target']
        r0, r1, r2 = r['cells']
        c0, c1, c2 = c['cells']
        now, was = list(family(r1, a).values())[0], list(family(c1, a).values())[0]
        kids, kids_c = family(r2, a), family(c2, a)
        if t['kind'] == 'sham':
            ok = family(r1, a) == family(c1, a) and kids == kids_c
            print(t['seed'], a, 'SHAM | lineage equals control at pulse end and at the end:', ok)
            o['M9'] = ok if o['M9'] is None else o['M9'] and ok
            continue
        changed = now != was
        cat = 'resisted' if not changed else 'held' if all(v == now for v in kids.values()) else 'recovered' if kids == kids_c else 'split'
        there = dict(zip(c2['addresses'], c2['labels']))
        others = sum(lab != there.get(x) for x, lab in zip(r2['addresses'], r2['labels']) if not x.startswith(a))
        mem = c0['memory'][c0['addresses'].index(next(x for x in c0['addresses'] if a.startswith(x)))]
        rows.append(dict(t, changed=changed, cat=cat, others=others, mem=mem))
        print(t['seed'], a, t['cls'], t['kind'], t['replay'], '|', round(mem, 3), '|', was, '->', now, '|', list(kids.values()), list(kids_c.values()),
              '|', cat, '|', others, '|', round(r['wall']))
    if o['M1']:
        native = [r for r in rows if not r['replay']]
        boost, block = [r for r in native if r['kind'] == 'boost'], [r for r in native if r['kind'] == 'block']
        if boost:
            o['M4'] = all(r['changed'] for r in boost)
            moved = [r for r in boost if r['changed']]
            if moved:
                o['M5'] = sum(r['cat'] == 'held' for r in moved) >= .9 * len(moved)
        moved = [r for r in block if r['changed']]
        if moved:
            o['M6'] = not any(r['cat'] == 'held' for r in moved)
        firm, soft = [r for r in block if r['mem'] >= .8], [r for r in block if r['mem'] < .6]
        if firm or soft:
            o['M7'] = not any(r['changed'] for r in firm) and all(r['changed'] for r in soft)
        pairs = [(a, b) for a in native for b in rows if b['replay'] and (a['seed'], a['target'], a['kind']) == (b['seed'], b['target'], b['kind'])]
        if pairs:
            o['M8'] = all(a['cat'] == b['cat'] for a, b in pairs)
        o['M10'] = sum(r['others'] == 0 for r in rows) >= .9 * len(rows)
        print('\nnative outcomes by class:')
        for cls in ('lining', 'inner', 'outer'):
            print(' ', cls, {k: [r['cat'] for r in native if r['cls'] == cls and r['kind'] == k] for k in ('block', 'boost')})
    else:
        o['M9'] = None if not o['M1'] else o['M9']
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v)) ** 2 for k, v in scored.items()) / len(scored)
    print('\noutcomes', o, 'brier', round(brier, 4), 'right side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    print('matches summary.json:', o == s['outcomes'] and abs(brier - s['brier']) < 1e-12)


if __name__ == '__main__':
    main()
