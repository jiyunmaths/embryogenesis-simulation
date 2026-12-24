"""Post hoc: Moran's index has a negative expectation under randomisation, E[I] = -1/(n-1).
If so, comparing a model with ~14-35 ICM cells against an embryo with ~22-42 confounds pattern with size.
"""
import json
import numpy as np
from moran import RUNS, BENCH, STAGES, N_LO, G_LO, moran, variants, row_indices

rng = np.random.default_rng(7)
print('=== H. is the shuffle null the analytic -1/(n-1)? ===')
print('  n    shuffle mean   -1/(n-1)   shuffle median   (random points, Delaunay graph, 2000 draws)')
for n in (14, 23, 35, 42):
    pts = rng.normal(size=(n, 3))*20.
    A = variants({'cls': 'I'*n, 'ctr': pts.tolist(), 'ng': [[1., 1.]]*n})['icm_only']
    x = np.r_[np.ones(n//2), np.zeros(n-n//2)]
    vals = [moran(rng.permutation(x), A) for _ in range(2000)]
    vals = [v for v in vals if v is not None]
    print('  %-4d %+.4f        %+.4f    %+.4f' % (n, np.mean(vals), -1./(n-1), np.median(vals)))

print('\n=== I. the comparison on the corrected scale (post hoc) ===')
print('  Excess over the randomisation null, E[I] = -1/(n-1), using each side\'s own ICM size.')
EMB = {('early', 'NANOG'): (-.01, 22), ('early', 'GATA6'): (-.05, 22),
       ('mid', 'NANOG'): (-.001, 25), ('mid', 'GATA6'): (-.04, 25)}
print('\n  embryo:')
for (stage, m), (val, n) in EMB.items():
    print('    %-7s %-6s I = %+.4f, null = %+.4f  ->  excess %+.4f' % (stage, m, val, -1./(n-1), val + 1./(n-1)))

NAME = 'induced_30um'
rows = {}
for k, rel in RUNS.items():
    r = json.loads((BENCH / rel).read_text())
    for w in r['rows']:
        if 'ctr' not in w:
            continue
        icm, ng = row_indices(w)
        if icm.sum() < 5:
            continue
        stage = next((s for s, lo, hi in STAGES if lo <= int(w['n']) <= hi), None)
        A = variants(w).get(NAME) if stage else None
        if A is None:
            continue
        for m, v in (('NANOG', (ng[icm, 0] >= N_LO).astype(float)), ('GATA6', (ng[icm, 1] >= G_LO).astype(float))):
            o = moran(v, A)
            if o is not None:
                rows.setdefault((stage, m, k), []).append((o, len(v), int(min(v.sum(), len(v)-v.sum()))))

print('\n  model (median over rows; excess uses each row\'s own n):')
print('    stage   marker  history  I          n     minority  excess over null')
for stage, _, _ in STAGES:
    for m in ('NANOG', 'GATA6'):
        for k in RUNS:
            s = rows.get((stage, m, k), [])
            if not s:
                continue
            ex = [o + 1./(n-1) for o, n, _ in s]
            print('    %-7s %-7s %-8s %+8.4f   %-5.1f %-9.1f %+8.4f'
                  % (stage, m, k, np.median([o for o, _, _ in s]),
                     np.median([n for _, n, _ in s]), np.median([c for _, _, c in s]), np.median(ex)))
