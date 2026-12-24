"""Post hoc controls on the Moran scoring: how much variance there is to measure, and a within-model
shuffle null. Registered predictions are untouched; this is diagnostic.
"""
import json
import numpy as np
from moran import (RUNS, BENCH, STAGES, N_LO, G_LO, moran, variants, row_indices, med)

rng = np.random.default_rng(20261219)
NAME = 'induced_30um'

print('=== E. how much minority signal is there? ===')
print('  stage   history  rows  rows with both fates (NANOG/GATA6)   minority cells, median (NANOG/GATA6)')
store = {}
for k, rel in RUNS.items():
    r = json.loads((BENCH / rel).read_text())
    for w in r['rows']:
        if 'ctr' not in w:
            continue
        icm, ng = row_indices(w)
        if icm.sum() < 5:
            continue
        stage = next((s for s, lo, hi in STAGES if lo <= int(w['n']) <= hi), None)
        if stage is None:
            continue
        A = variants(w).get(NAME)
        if A is None:
            continue
        pos = {'NANOG': (ng[icm, 0] >= N_LO).astype(float), 'GATA6': (ng[icm, 1] >= G_LO).astype(float)}
        for m, v in pos.items():
            minority = int(min(v.sum(), len(v)-v.sum()))
            obs = moran(v, A)
            null = None
            if obs is not None:
                null = float(np.median([moran(rng.permutation(v), A) for _ in range(199)]))
            store.setdefault((stage, k, m), []).append((obs, null, minority, len(v)))

for stage, _, _ in STAGES:
    for k in RUNS:
        line = []
        for m in ('NANOG', 'GATA6'):
            s = store.get((stage, k, m), [])
            got = [a for a, _, _, _ in s if a is not None]
            mino = [c for a, _, c, _ in s if a is not None]
            line.append((len(s), len(got), float(np.median(mino)) if mino else float('nan')))
        if line[0][0]:
            print('  %-7s %-8s %-5d %-36s %s' % (stage, k, line[0][0],
                  f'{line[0][1]}/{line[1][1]}', f'{line[0][2]:.1f} / {line[1][2]:.1f}'))

print('\n=== F. within-model shuffle null (same positions, same composition, labels permuted) ===')
print('  Does the model have spatial structure beyond its own composition?')
print('  stage   marker   history  observed   shuffle-null   difference')
for stage, _, _ in STAGES:
    for m in ('NANOG', 'GATA6'):
        for k in RUNS:
            s = store.get((stage, k, m), [])
            obs = med([a for a, _, _, _ in s])
            nul = med([b for _, b, _, _ in s])
            if obs is not None and nul is not None:
                print('  %-7s %-8s %-8s %+8.4f   %+8.4f      %+8.4f' % (stage, m, k, obs, nul, obs-nul))

print('\n=== G. reference: the embryo values against the shuffle scale ===')
print('  embryo early NANOG -0.010, GATA6 -0.050; mid NANOG -0.001, GATA6 -0.040')
print('  nearest-neighbour signalling model (Fischer et al.): -0.26')
