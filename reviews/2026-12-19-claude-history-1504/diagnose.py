"""POST HOC diagnosis of archived history 1504, the outlier on two unrelated statistics.

1504 is the history with the reversed fate-prediction AUC (0.407, against 0.73/0.77/0.73 for
1502/1503/1505 -- docs/erk_spread_assessment.md) and the only history positive on every
Moran's-index variant at every stage (reviews/2026-12-19-claude-moran-score/,
reviews/2026-12-19-claude-moran-ollertz-posthoc/).

Hypothesis under test: 1504's ICM is spatially SPLIT, so fate correlates with which clump a
cell sits in.  A split ICM makes Moran's index positive for BOTH markers at once -- which is
what 1504 shows -- without any fate patterning, and it would also break a signal-to-fate
ranking computed across the whole ICM.

Nothing here is a registered forecast.  Archived runs only, no simulation.
Run:  PYTHONPATH=. python reviews/2026-12-19-claude-history-1504/diagnose.py
"""
import json, sys
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / '2026-12-19-claude-moran-score'))
import moran as M                                     # noqa: E402

DRY_R = 40.


def rowinfo(w):
    cls = w['cls']
    icm = np.array([c == 'I' for c in cls])
    pts = np.asarray(w['ctr'], float)
    ng = np.asarray(w['ng'], float)
    k = np.flatnonzero(icm)
    if len(k) < 5:
        return None
    r_env = float(w.get('r_env') or np.nan)
    cav = np.asarray(w.get('cav', [np.nan]*3), float)

    # the two graphs: registered primary (induced, 30 um) and the radius-sum rule
    A30 = M.delaunay_adjacency(pts, keep=k, cutoff=M.CUTOFF)
    rad = DRY_R/np.cbrt(float(w['n']))
    Ars = M.delaunay_adjacency(pts[k])
    if Ars is not None:
        d = np.linalg.norm(pts[k][:, None, :] - pts[k][None, :, :], axis=-1)
        Ars = Ars.copy()
        Ars[d > 2.*rad] = 0.

    out = dict(t=float(w['t']), n=int(w['n']), icm=int(icm.sum()),
               undecided=int(sum(c == 'U' for c in cls)), te=int(sum(c == 'T' for c in cls)),
               water=float(w['water_pl']), depth=float(w.get('cavity_depth') or np.nan),
               r_env=r_env, cav_norm=float(np.linalg.norm(cav)),
               nanog=float((ng[icm, 0] >= M.N_LO).mean()), gata6=float((ng[icm, 1] >= M.G_LO).mean()))

    c = pts[k] - pts[k].mean(0)
    out['spread'] = float(np.sqrt((c**2).sum(1).mean())/r_env)          # ICM RMS radius, in envelope radii
    out['icm_depth'] = float(np.linalg.norm(pts[k].mean(0))/r_env)      # how off-centre the ICM sits
    out['radial'] = float(np.mean(np.linalg.norm(pts[k], axis=1))/r_env)

    for tag, A in (('30', A30), ('rs', Ars)):
        if A is None:
            out[f'comp{tag}'] = out[f'big{tag}'] = out[f'split{tag}'] = None
            continue
        nc, lab = connected_components(csr_matrix(A > 0), directed=False)
        sizes = np.bincount(lab)
        out[f'comp{tag}'] = int(nc)
        out[f'big{tag}'] = float(sizes.max()/len(lab))
        # fate difference between the two largest components, per marker
        gaps = {}
        for mk, col, thr in (('N', 0, M.N_LO), ('G', 1, M.G_LO)):
            v = (ng[icm, col] >= thr).astype(float)
            order = np.argsort(-sizes)
            fr = [v[lab == j].mean() for j in order[:2] if sizes[j] >= 3]
            gaps[mk] = float(abs(fr[0]-fr[1])) if len(fr) == 2 else None
        out[f'split{tag}'] = gaps
    return out


def load(rel):
    r = json.loads((M.BENCH / rel).read_text())
    return [x for x in (rowinfo(w) for w in r['rows'] if 'ctr' in w) if x]


if __name__ == '__main__':
    data = {k: load(rel) for k, rel in M.RUNS.items()}
    print('POST HOC diagnosis of history 1504.  Archived runs, no simulation, no forecast.\n')
    print('Known outlier facts: AUC 0.407 (others 0.73/0.77/0.73); positive Moran at every stage and variant.\n')

    print('=== A. geometry and composition by stage ===')
    print('  stage   hist  rows  ICM    undec  TE     water pL  cav depth  r_env  ICM depth  ICM spread  radial')
    for stage, lo, hi in M.STAGES:
        for k in ('1502', '1503', '1504', '1505'):
            s = [r for r in data[k] if lo <= r['n'] <= hi]
            if not s:
                continue
            f = lambda key: np.nanmean([r[key] for r in s])
            print('  %-7s %-5s %-5d %-6.1f %-6.1f %-6.1f %-9.1f %-10.3f %-6.1f %-10.3f %-11.3f %.3f'
                  % (stage, k, len(s), f('icm'), f('undecided'), f('te'), f('water'), f('depth'),
                     f('r_env'), f('icm_depth'), f('spread'), f('radial')))
        print()

    print('=== B. is the ICM in one piece? connected components of the ICM graph ===')
    print('  rule 30 = registered primary (induced, 30 um);  rule rs = radius-sum (Ollertz)')
    print('  stage   hist  comp30  largest30  comp_rs  largest_rs  rows with >1 component (30 / rs)')
    for stage, lo, hi in M.STAGES:
        for k in ('1502', '1503', '1504', '1505'):
            s = [r for r in data[k] if lo <= r['n'] <= hi]
            if not s:
                continue
            m30 = [r for r in s if r['comp30'] and r['comp30'] > 1]
            mrs = [r for r in s if r['comprs'] and r['comprs'] > 1]
            print('  %-7s %-5s %-7.2f %-10.3f %-8.2f %-11.3f %d of %d / %d of %d'
                  % (stage, k, np.mean([r['comp30'] for r in s]), np.mean([r['big30'] for r in s]),
                     np.mean([r['comprs'] for r in s]), np.mean([r['bigrs'] for r in s]),
                     len(m30), len(s), len(mrs), len(s)))
        print()

    print('=== C. when the ICM IS split, does fate differ between the clumps? ===')
    print('  |fraction positive in largest clump - second clump|, median over split rows')
    print('  stage   hist  rule  split rows  NANOG gap  GATA6 gap')
    for stage, lo, hi in M.STAGES:
        for k in ('1502', '1503', '1504', '1505'):
            for tag in ('30', 'rs'):
                s = [r for r in data[k] if lo <= r['n'] <= hi and r[f'comp{tag}'] and r[f'comp{tag}'] > 1
                     and r[f'split{tag}'] and r[f'split{tag}']['N'] is not None]
                if not s:
                    continue
                gn = np.median([r[f'split{tag}']['N'] for r in s])
                gg = np.median([r[f'split{tag}']['G'] for r in s if r[f'split{tag}']['G'] is not None])
                print('  %-7s %-5s %-5s %-11d %-10.3f %.3f' % (stage, k, tag, len(s), gn, gg))
        print()

    print('=== D. fate composition by stage (for context) ===')
    print('  stage   hist  NANOG+ frac  GATA6+ frac')
    for stage, lo, hi in M.STAGES:
        for k in ('1502', '1503', '1504', '1505'):
            s = [r for r in data[k] if lo <= r['n'] <= hi]
            if s:
                print('  %-7s %-5s %-12.3f %.3f' % (stage, k, np.mean([r['nanog'] for r in s]),
                                                   np.mean([r['gata6'] for r in s])))
        print()

    print('=== E. 1504 late rows in detail, against 1502 ===')
    print('  hist  t      n    ICM  water  depth  r_env  ICMdepth  spread  comp30  big30  comp_rs  big_rs')
    for k in ('1504', '1502'):
        s = [r for r in data[k] if r['n'] >= 91]
        for r in s[::max(1, len(s)//6)][:6]:
            print('  %-5s %-6.2f %-4d %-4d %-6.1f %-6.3f %-6.1f %-9.3f %-7.3f %-7d %-6.3f %-8d %.3f'
                  % (k, r['t'], r['n'], r['icm'], r['water'], r['depth'], r['r_env'],
                     r['icm_depth'], r['spread'], r['comp30'], r['big30'], r['comprs'], r['bigrs']))
