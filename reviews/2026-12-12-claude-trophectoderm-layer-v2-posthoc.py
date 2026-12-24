"""POST HOC look at trophectoderm-layer-v2 (written after the outcomes were read; nothing here is scored).

1. How long inner cells take to become ICM-class (first time >= 90% of inner cells are ICM, from the per-step counts).
2. Cells outside that are still ICM-class at the end: their polarity and YAP (why they did not convert).
3. Position changes by arm and direction: how many, how many already matched, how many converted, and when.
4. The FGF4 arms: whether any GATA6-high cell ever appears, and the matched factor.
"""
import json
from pathlib import Path
from statistics import median

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/trophectoderm-layer-v2/runs')
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = dict(ref_layer='early', ref_icm='early', ref_matched='early', rad_layer='supply', rad_icm='supply', rad_matched='supply')
CUT, END = .4, 34.5
runs = {(a, k): json.loads((B / f'{a}-{c}-{k}.json').read_text()) for a, c in ARMS.items() for k in SEEDS}


def kind(u, v):
    return 'T' if (u > CUT and u > v) else ('I' if (v > CUT and v > u) else 'U')


print('POST HOC.\n\n1. First time (t >= 9.125) at which at least 90% of inner cells are ICM-class, and the inner count then')
for a in ('ref_layer', 'rad_layer'):
    for k in SEEDS:
        h = [x for x in runs[a, k]['layer_history'] if x['t'] >= 9.125]
        inner = lambda x: x['te_in'] + x['icm_in'] + x['un_in']
        hit = next((x for x in h if inner(x) >= 3 and x['icm_in'] >= .9 * inner(x)), None)
        print('   ', a, k, None if hit is None else (hit['t'], inner(hit)))

print('\n2. Outer cells still ICM-class at the end: count, median and highest polarity, median YAP')
for a in ('ref_layer', 'rad_layer', 'rad_icm'):
    for k in SEEDS:
        r = runs[a, k]
        lc = [c for c in r['layer_cells'] if abs(c['t'] - END) < 1e-9][0]
        pc = [c for c in r['cells'] if abs(c['t'] - END) < 1e-9][0]
        pol = dict(zip(pc['addresses'], pc['polarity']))
        out = [(a2, y) for a2, u, v, y, inside in zip(lc['addresses'], lc['u'], lc['v'], lc['y'], lc['inner']) if not inside and kind(u, v) == 'I']
        ps = [pol[x] for x, _ in out]
        print('   ', a, k, len(out), '| polarity median %.2f max %.2f' % (median(ps), max(ps)) if ps else '| -', '| YAP median %.2f' % median([y for _, y in out]) if out else '')

print('\n3. Position changes after t = 9.125 (pooled over histories): direction | n | already matched | converted within 6 | times')
for a in ARMS:
    ev = [e for k in SEEDS for e in runs[a, k]['events'] if e['t'] >= 9.125]
    for inward in (False, True):
        sub = [e for e in ev if e['inward'] == inward]
        conv = sorted(e['converted'] for e in sub if e['converted'] is not None)
        print('   ', a, 'inward ' if inward else 'outward', '|', len(sub), '|', sum(e['already'] for e in sub), '|', len(conv), '|', conv)

print('\n4. FGF4 arms: most GATA6-high cells at any step, and the matched factor')
for a in ARMS:
    mx = [max(h['counts'][1] for h in runs[a, k]['history']) for k in SEEDS]
    mf = [runs[a, k].get('matched_factor') for k in SEEDS]
    print('   ', a, 'max GATA6-high', mx, '| matched factor mean', [round(x['mean'], 3) if x else None for x in mf])
