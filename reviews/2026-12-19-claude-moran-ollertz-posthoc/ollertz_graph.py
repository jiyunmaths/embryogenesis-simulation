"""POST HOC re-scoring of the archived ICM fate patterns on the Ollertz et al. cell-graph rule.

NOT a registered study.  `reviews/2026-12-19-claude-moran-score/` is registered and already
scored (2 of 8, Brier 0.465); nothing here can change that scorecard.  The graph rule was
chosen AFTER seeing that result, so every number below is post hoc and is reported as such.

Ollertz, Munoz-Descalzo & Fischer, bioRxiv 10.64898/2026.09.01.748504 (1 Sep 2026), build the
cell graph by Delaunay triangulation of cell centres and then DELETE every edge longer than the
sum of the two cells' radii.  Their aggregate is the ICM alone (no trophectoderm), so the
faithful mapping is Delaunay over ICM centroids only, then the radius-sum cut.

Our archived rows save centroids (`ctr`) but no per-cell radius, so the radius is reconstructed
two ways and the result is reported under both, plus a scan over a scale factor:

  vol : equal partition of the model's dry sphere, r_n = dry_radius_um / n**(1/3)
        (LiveCavityParams.dry_radius_um = 40; cells divide, they do not grow)
  nn  : self-calibrating, r = median(nearest-neighbour distance among ICM cells) / 2

Run:  PYTHONPATH=. python reviews/2026-12-19-claude-moran-ollertz-posthoc/ollertz_graph.py
"""
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / '2026-12-19-claude-moran-score'))
import moran as M                                   # noqa: E402  (the registered scorer, unchanged)

DRY_RADIUS_UM = 40.                                 # embryo/live_cavity.py LiveCavityParams.dry_radius_um
SCALES = (0.75, 1.0, 1.25, 1.5)

# Ollertz et al., their own experimental Moran's index for NANOG (raw, no null subtracted).
THEIRS = {'early': (-.02, -.07, .03), 'mid': (-.02, -.07, .05), 'late': (.22, .06, .37)}
THEIR_ICM = {'early': 22, 'mid': 25, 'late': 42}    # Fischer et al. 2023 mean ICM sizes


def radii(pts, n_total, how, scale):
    """A uniform per-cell radius for one row, by either reconstruction, times `scale`."""
    if how == 'vol':
        return scale * DRY_RADIUS_UM / np.cbrt(float(n_total))
    d = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    np.fill_diagonal(d, np.inf)
    return scale * float(np.median(d.min(axis=1))) / 2.


def ollertz_adjacency(pts, r):
    """Delaunay on these points, then delete every edge longer than the sum of the two radii."""
    if len(pts) < 5:
        return None
    try:
        tri = Delaunay(pts)
    except Exception:
        return None
    A = np.zeros((len(pts), len(pts)))
    for s in tri.simplices:
        for i in range(4):
            for j in range(i+1, 4):
                A[s[i], s[j]] = A[s[j], s[i]] = 1.
    d = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
    A[d > 2.*r] = 0.                                # uniform radius, so r_i + r_j = 2r
    return A


def rows(r, how, scale):
    out = []
    for w in r['rows']:
        if 'ctr' not in w:
            continue
        icm, ng = M.row_indices(w)
        if icm.sum() < 5:
            continue
        stage = next((s for s, lo, hi in M.STAGES if lo <= int(w['n']) <= hi), None)
        if stage is None:
            continue
        pts = np.asarray(w['ctr'], float)
        k = np.flatnonzero(icm)
        rad = radii(pts[k], int(w['n']), how, scale)
        A = ollertz_adjacency(pts[k], rad)
        if A is None:
            continue
        pos = {'NANOG': (ng[icm, 0] >= M.N_LO).astype(float),
               'GATA6': (ng[icm, 1] >= M.G_LO).astype(float)}
        rec = dict(n=int(w['n']), icm=int(icm.sum()), stage=stage, radius=rad,
                   degree=float(A.sum()/len(A)), edges=float(A.sum()/2.),
                   minority={m: int(min(v.sum(), len(v)-v.sum())) for m, v in pos.items()})
        for m, v in pos.items():
            rec[m] = M.moran(v, A)
        out.append(rec)
    return out


def load(how, scale):
    return {k: rows(__import__('json').loads((M.BENCH / rel).read_text()), how, scale)
            for k, rel in M.RUNS.items()}


def summarise(allrec, stage, marker):
    """Median raw I, median excess over the -1/(n-1) null, and the ICM size, per history."""
    out = {}
    for k, rec in allrec.items():
        s = [r for r in rec if r['stage'] == stage and r[marker] is not None]
        if not s:
            out[k] = None
            continue
        raw = float(np.median([r[marker] for r in s]))
        exc = float(np.median([r[marker] + 1./(r['icm']-1) for r in s]))
        out[k] = (raw, exc, float(np.mean([r['icm'] for r in s])), len(s))
    return out


if __name__ == '__main__':
    print('POST HOC.  The registered moran-score scorecard (2 of 8, Brier 0.465) is unchanged.')
    print('Graph rule: Delaunay on ICM centroids, edges longer than r_i + r_j deleted (Ollertz et al.).\n')

    print('=== A. the reconstructed radius, and how much the rule prunes (scale 1.0) ===')
    print('  how   history  stage   rows  ICM    radius um  2r um   mean degree  edges')
    for how in ('vol', 'nn'):
        rec = load(how, 1.0)
        for stage, _, _ in M.STAGES:
            for k in sorted(rec):
                s = [r for r in rec[k] if r['stage'] == stage]
                if s:
                    print('  %-5s %-8s %-7s %-5d %-6.1f %-10.2f %-7.2f %-12.2f %.0f'
                          % (how, k, stage, len(s), np.mean([r['icm'] for r in s]),
                             np.mean([r['radius'] for r in s]), 2*np.mean([r['radius'] for r in s]),
                             np.mean([r['degree'] for r in s]), np.mean([r['edges'] for r in s])))
        print()

    print('=== B. for comparison, the registered variants\' mean degree (same rows) ===')
    for k, rel in M.RUNS.items():
        r = __import__('json').loads((M.BENCH / rel).read_text())
        for stage, lo, hi in M.STAGES:
            degs = {}
            for w in r['rows']:
                if 'ctr' not in w or not (lo <= int(w['n']) <= hi):
                    continue
                icm, _ = M.row_indices(w)
                if icm.sum() < 5:
                    continue
                for name, mat in M.variants(w).items():
                    degs.setdefault(name, []).append(mat.sum()/len(mat))
            if degs:
                print('  %-6s %-7s %s' % (k, stage, '  '.join(f'{a} {np.mean(b):.2f}' for a, b in sorted(degs.items()))))
    print()

    print('=== C. Moran\'s index on the Ollertz graph, median per history (scale 1.0) ===')
    print('      raw = as published; exc = raw + 1/(n-1), the excess over the randomisation null')
    for how in ('vol', 'nn'):
        allrec = load(how, 1.0)
        print(f'\n  -- radius reconstruction: {how} --')
        print('  stage   marker   1502               1503               1504               1505             | theirs (raw NANOG)')
        for stage, _, _ in M.STAGES:
            for m in ('NANOG', 'GATA6'):
                cells = []
                for k in ('1502', '1503', '1504', '1505'):
                    v = summarise(allrec, stage, m)[k]
                    cells.append('    n/a            ' if v is None else f'{v[0]:+7.4f}/{v[1]:+7.4f} ({v[2]:4.1f})')
                t = THEIRS[stage]
                tn = t[0] + 1./(THEIR_ICM[stage]-1)
                print('  %-7s %-8s %s | %+.2f raw, %+.3f exc (n~%d)'
                      % (stage, m, ' '.join(cells), t[0], tn, THEIR_ICM[stage]))

    print('\n=== D. sensitivity to the reconstructed radius (median over all four histories) ===')
    print('  how   scale  stage   NANOG raw  NANOG exc  GATA6 raw  GATA6 exc  mean degree  rows')
    for how in ('vol', 'nn'):
        for sc in SCALES:
            allrec = load(how, sc)
            for stage, _, _ in M.STAGES:
                vals, deg, cnt = {}, [], 0
                for m in ('NANOG', 'GATA6'):
                    raws, excs = [], []
                    for k, rec in allrec.items():
                        for r in rec:
                            if r['stage'] == stage and r[m] is not None:
                                raws.append(r[m]); excs.append(r[m] + 1./(r['icm']-1))
                    vals[m] = (np.median(raws) if raws else None, np.median(excs) if excs else None)
                for k, rec in allrec.items():
                    for r in rec:
                        if r['stage'] == stage:
                            deg.append(r['degree']); cnt += 1
                f = lambda v: '   n/a   ' if v is None else f'{v:+8.4f} '
                print('  %-5s %-6.2f %-7s %s %s %s %s %-12.2f %d'
                      % (how, sc, stage, f(vals['NANOG'][0]), f(vals['NANOG'][1]),
                         f(vals['GATA6'][0]), f(vals['GATA6'][1]),
                         np.mean(deg) if deg else float('nan'), cnt))
        print()

    print('=== E. minority-cell counts, the degeneracy caveat carried forward ===')
    allrec = load('vol', 1.0)
    print('  stage   marker   median minority cells of the ICM (1502/1503/1504/1505)')
    for stage, _, _ in M.STAGES:
        for m in ('NANOG', 'GATA6'):
            v = []
            for k in ('1502', '1503', '1504', '1505'):
                s = [r['minority'][m] for r in allrec[k] if r['stage'] == stage]
                v.append(f'{np.median(s):.0f}' if s else 'n/a')
            print('  %-7s %-8s %s' % (stage, m, ' / '.join(v)))
