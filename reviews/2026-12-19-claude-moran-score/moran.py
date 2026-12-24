"""Moran's index of the model's ICM fate pattern, against Fischer et al. iScience 26(11):108106.

    I = n (x-xbar)' A (x-xbar) / [ (sum_ij A_ij) (x-xbar)'(x-xbar) ],  x in {0,1}, A = Delaunay adjacency

Validated first on the paper's own synthetic cases (8x8 grid, 4-neighbour adjacency): a checkerboard
must give exactly -1, a spatial separation a value close to 1.
"""
import json
from pathlib import Path

import numpy as np
from scipy.spatial import Delaunay

HERE = Path(__file__).resolve().parent
BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
RUNS = {'1502': 'coupled-lead-confirmation-v1/runs/control_fine-1502.json',
        '1503': 'coupled-lead-step-convergence-v1/runs/half-1503.json',
        '1504': 'coupled-lead-step-convergence-v1/runs/half-1504.json',
        '1505': 'coupled-lead-step-convergence-v1/runs/half-1505.json'}
N_LO, G_LO = 1.82606/4.2252, .5          # the model's own progenitors() thresholds, in uniform-state units
CUTOFF = 30.                            # Fischer et al. 2020 cell-graph edge cutoff, micrometres
STAGES = (('early', 32, 64), ('mid', 65, 90), ('late', 91, 10**9))
TARGET = {('early', 'NANOG'): -.01, ('early', 'GATA6'): -.05,
          ('mid', 'NANOG'): -.001, ('mid', 'GATA6'): -.04}


def moran(x, A):
    """The paper's formula. Returns None where it is undefined (one fate only, or no edges)."""
    x = np.asarray(x, float)
    d = x - x.mean()
    denom = d @ d
    s = A.sum()
    if denom <= 0 or s <= 0:            # ICMs with only one cell type are excluded, as in the paper
        return None
    return float(len(x) * (d @ A @ d) / (s * denom))


def grid_adjacency(k):
    """4-neighbour adjacency of a k x k grid."""
    idx = np.arange(k*k).reshape(k, k)
    A = np.zeros((k*k, k*k))
    for a, b in ((idx[:, :-1], idx[:, 1:]), (idx[:-1], idx[1:])):
        A[a.ravel(), b.ravel()] = A[b.ravel(), a.ravel()] = 1.
    return A


def delaunay_adjacency(pts, keep=None, cutoff=None):
    """Adjacency of the 3D Delaunay cell graph. `keep` restricts to a subset AFTER triangulating all
    points (the induced subgraph); pass pts already subset to triangulate the subset alone."""
    n = len(pts)
    A = np.zeros((n, n))
    if n < 5:
        return None
    try:
        tri = Delaunay(pts)
    except Exception:
        return None
    for s in tri.simplices:
        for i in range(4):
            for j in range(i+1, 4):
                A[s[i], s[j]] = A[s[j], s[i]] = 1.
    if cutoff is not None:
        d = np.linalg.norm(pts[:, None, :] - pts[None, :, :], axis=-1)
        A[d > cutoff] = 0.
    if keep is not None:
        A = A[np.ix_(keep, keep)]
    return A


def row_indices(w):
    icm = np.array([c == 'I' for c in w['cls']])
    ng = np.asarray(w['ng'], float)
    return icm, ng


def variants(w):
    """The three graph variants, each as an ICM-by-ICM adjacency, or None."""
    icm, _ = row_indices(w)
    pts = np.asarray(w['ctr'], float)
    k = np.flatnonzero(icm)
    if len(k) < 5:
        return {}
    out = {}
    out['icm_only'] = delaunay_adjacency(pts[k])
    out['induced'] = delaunay_adjacency(pts, keep=k)
    out['induced_30um'] = delaunay_adjacency(pts, keep=k, cutoff=CUTOFF)
    return {a: b for a, b in out.items() if b is not None}


def score_rows(r):
    """Per row: stage, ICM count, positive fractions, and Moran's index per marker per variant."""
    out = []
    for w in r['rows']:
        if 'ctr' not in w:          # positions are saved only from n = 36 on; 8 rows of the early bin are lost
            continue
        icm, ng = row_indices(w)
        if icm.sum() < 5:
            continue
        stage = next((s for s, lo, hi in STAGES if lo <= int(w['n']) <= hi), None)
        if stage is None:
            continue
        pos = {'NANOG': (ng[icm, 0] >= N_LO).astype(float),
               'GATA6': (ng[icm, 1] >= G_LO).astype(float)}
        A = variants(w)
        rec = dict(t=float(w['t']), n=int(w['n']), icm=int(icm.sum()), stage=stage,
                   frac={m: float(v.mean()) for m, v in pos.items()})
        for name, mat in A.items():
            for m, v in pos.items():
                rec[f'{name}|{m}'] = moran(v, mat)
        out.append(rec)
    return out


def med(vals):
    vals = [v for v in vals if v is not None]
    return float(np.median(vals)) if vals else None


if __name__ == '__main__':
    print('=== A. validation on the paper\'s synthetic cases (8x8 grid, 4-neighbour) ===')
    A8 = grid_adjacency(8)
    ij = np.indices((8, 8))
    check = ((ij[0]+ij[1]) % 2).ravel().astype(float)
    split = (ij[1] >= 4).ravel().astype(float)
    print(f'  checkerboard        I = {moran(check, A8):+.6f}   (paper: exactly -1)')
    print(f'  spatial separation  I = {moran(split, A8):+.6f}   (paper: "close to 1")')
    print(f'  uniform (one fate)  I = {moran(np.ones(64), A8)}   (paper excludes these)')
    rng = np.random.default_rng(0)
    rnd = [moran((rng.random(64) < .5).astype(float), A8) for _ in range(2000)]
    rnd = [v for v in rnd if v is not None]
    print(f'  random, 2000 draws  median {np.median(rnd):+.4f}, 5-95% {np.percentile(rnd,5):+.4f} to {np.percentile(rnd,95):+.4f}')

    print('\n=== B. the model, four archived frozen controls ===')
    allrec = {}
    for k, rel in RUNS.items():
        allrec[k] = score_rows(json.loads((BENCH / rel).read_text()))
        print(f'  {k}: {len(allrec[k])} usable rows')

    print('\n=== C. ICM size and composition by stage (context) ===')
    print('  stage   history  rows  ICM cells      NANOG+ frac   GATA6+ frac   (embryo: ~22/25/42 cells, 0.70/0.70)')
    for stage, _, _ in STAGES:
        for k, rec in allrec.items():
            s = [r for r in rec if r['stage'] == stage]
            if s:
                print('  %-7s %-8s %-5d %-14.1f %-13.3f %-13.3f'
                      % (stage, k, len(s), np.mean([r['icm'] for r in s]),
                         np.mean([r['frac']['NANOG'] for r in s]), np.mean([r['frac']['GATA6'] for r in s])))

    print('\n=== D. Moran\'s index, median over rows within each stage ===')
    for name in ('induced_30um', 'induced', 'icm_only'):
        print(f'\n  -- graph variant: {name}{"  (primary)" if name == "induced_30um" else ""} --')
        print('  stage   marker   1502      1503      1504      1505      embryo')
        for stage, _, _ in STAGES:
            for m in ('NANOG', 'GATA6'):
                vals = [med([r[f'{name}|{m}'] for r in allrec[k] if r['stage'] == stage and f'{name}|{m}' in r])
                        for k in ('1502', '1503', '1504', '1505')]
                tgt = TARGET.get((stage, m))
                print('  %-7s %-8s %s %s' % (stage, m,
                      ' '.join(('  n/a    ' if v is None else f'{v:+8.4f} ') for v in vals),
                      f'{tgt:+.3f}' if tgt is not None else 'positive, no number'))
