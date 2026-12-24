"""POST HOC (after the outcomes of fgf4-source-location-v1 were known).  Not registered; descriptive only.

1. Replay detail: which records of the `_all` arms differ from trophectoderm-layer-v2 and by how much.
2. Census per history at 64 cells and at the end: ICM and whole-embryo NANOG/GATA6 for every arm.
3. The cells whose label differs between rad_icmsrc and rad_all at 64 cells: position, class, founder clone, and
   when the two runs' labels first part.
4. The sensed FGF4 by class (ICM, TE, inner, outer) at 32, 44 and 64 cells; the scale over time.
5. Label formation timing (first step with 90% of cells labelled) and cavity water at the end.
"""
import json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, V2 = B / 'fgf4-source-location-v1/runs', B / 'trophectoderm-layer-v2/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
CLOCK = dict(ref='early', rad='supply')
T32, T44, T64, END = 9.125, 12.125, 18.625, 34.5
CUT = .4


def load(arm, k):
    return json.loads((OUT / f"{arm}-{CLOCK[arm[:3]]}-{k}.json").read_text())


def kind(u, v):
    return 1 if (u > CUT and u > v) else (-1 if (v > CUT and v > u) else 0)


def snap(rows, t):
    return next(x for x in rows if abs(x['t'] - t) < 1e-9)


def census(r, t):
    c = snap(r['layer_cells'], t)
    k = [kind(u, v) for u, v in zip(c['u'], c['v'])]
    lab = c['labels']
    icm = [x == -1 for x in k]
    return dict(icm=sum(icm), icm_n=sum(i and l == 1 for i, l in zip(icm, lab)), icm_g=sum(i and l == -1 for i, l in zip(icm, lab)),
                n=sum(l == 1 for l in lab), g=sum(l == -1 for l in lab), u=sum(l == 0 for l in lab), inner=sum(c['inner']))


def main():
    print('== 1. replay detail (u, v max difference from v2 at each mark; every flag and label equal is checked)')
    for arm, old in (('ref_all', 'ref_layer-early'), ('rad_all', 'rad_layer-supply')):
        for k in SEEDS:
            r, o = load(arm, k), json.loads((V2 / f'{old}-{k}.json').read_text())
            same_steps = all(a['addresses'] == b['addresses'] and a['inner'] == b['inner'] and a['cls'] == b['cls']
                             for a, b in zip(r['layer_steps'], o['layer_steps'])) and len(r['layer_steps']) == len(o['layer_steps'])
            dev = [max(abs(p - q) for f in ('u', 'v') for p, q in zip(snap(r['layer_cells'], t)[f], snap(o['layer_cells'], t)[f]))
                   for t in (T32, T44, T64, END)]
            labs = all(snap(r['layer_cells'], t)['labels'] == snap(o['layer_cells'], t)['labels'] for t in (T32, T44, T64, 28.125, END))
            dw = max(abs(a['water_pl'] - b['water_pl']) for a, b in zip(r['history'], o['history']))
            print(f'  {arm} {k}: steps identical {same_steps}, labels identical {labs}, max |du|,|dv| at 32/44/64/end',
                  ' '.join(f'{x:.1e}' for x in dev), f'; max |d water| {dw:.2e} pL')
    print('\n== 2. census (ICM N/G, whole N/G/unlabelled, inner) at 64 cells and at the end')
    for arm in ('ref_all', 'ref_icmsrc', 'rad_all', 'rad_icmsrc', 'rad_milli'):
        for t, tag in ((T64, '64'), (END, 'end')):
            cs = [census(load(arm, k), t) for k in SEEDS]
            print(f'  {arm:10s} {tag:3s} ICM N/G', [(c['icm_n'], c['icm_g']) for c in cs], ' whole N/G/U', [(c['n'], c['g'], c['u']) for c in cs],
                  ' inner', [c['inner'] for c in cs], ' ICM', [c['icm'] for c in cs])
    print('\n== 3. cells whose label differs (rad_icmsrc vs rad_all) at 64 cells')
    for k in SEEDS:
        a, b = load('rad_all', k), load('rad_icmsrc', k)
        ca, cb = snap(a['layer_cells'], T64), snap(b['layer_cells'], T64)
        if ca['addresses'] != cb['addresses']:
            print('  ', k, 'addresses differ; skipped')
            continue
        diff = [i for i, (x, y) in enumerate(zip(ca['labels'], cb['labels'])) if x != y]
        rows = []
        for i in diff:
            rows.append(f"{ca['addresses'][i]}:{ca['labels'][i]:+d}->{cb['labels'][i]:+d} "
                        f"{'in' if cb['inner'][i] else 'out'}/{'ICM' if kind(cb['u'][i], cb['v'][i]) == -1 else ('TE' if kind(cb['u'][i], cb['v'][i]) == 1 else 'U')}"
                        f"/clone{ca['addresses'][i][0]}")
        steps_a = {round(s['t'], 6): s for s in a['layer_steps']}
        part = None
        for h1, h2 in zip(a['history'], b['history']):
            if h1['counts'] != h2['counts']:
                part = h1['t']
                break
        same_pos = all(x == y for x, y in zip(ca['inner'], cb['inner']))
        print(f'  {k}: {len(diff)} differ; same inner flags {same_pos}; counts first part at t = {part}')
        for row in rows:
            print('     ', row)
        clone = {c: [lab for addr, lab in zip(ca['addresses'], ca['labels']) if addr[0] == c] for c in '01'}
        print('      rad_all labels by founder clone 0/1 (N, G):', {c: (v.count(1), v.count(-1)) for c, v in clone.items()})
        clone = {c: [lab for addr, lab in zip(cb['addresses'], cb['labels']) if addr[0] == c] for c in '01'}
        print('      rad_icmsrc labels by founder clone 0/1 (N, G):', {c: (v.count(1), v.count(-1)) for c, v in clone.items()})
    print('\n== 4. sensed FGF4 by class (mean; ICM, TE, inner, outer, CV) and scale')
    for arm in ('rad_all', 'rad_icmsrc', 'ref_all', 'ref_icmsrc'):
        for t in (T32, T44, T64):
            rows = [next(h for h in load(arm, k)['fgf_history'] if abs(h['t'] - t) < 1e-9) for k in SEEDS]
            f = lambda x: '-' if x is None else f'{x:.3f}'
            print(f'  {arm:10s} t {t:6.3f}', ' | '.join(f"{f(h['icm'])} {f(h['te'])} {f(h['inner'])} {f(h['outer'])} cv {f(h['cv'])} sc {h['scale']:.2f}" for h in rows))
    print('\n== 5. label formation (first t with >= 90% of cells labelled) and end water')
    for arm in ('ref_all', 'ref_icmsrc', 'rad_all', 'rad_icmsrc', 'rad_milli'):
        first, water = [], []
        for k in SEEDS:
            r = load(arm, k)
            hit = next((h['t'] for h in r['history'] if (h['counts'][0] + h['counts'][1]) >= .9 * h['cells']), None)
            first.append(hit)
            water.append(round(next(h['water_pl'] for h in r['history'] if abs(h['t'] - END) < 1e-9), 1))
        print(f'  {arm:10s} 90% labelled at', first, ' end water', water)


if __name__ == '__main__':
    main()
