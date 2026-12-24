"""Independent re-computation of blastocyst-calibrated-nucleation-v1 from the saved snapshots.

Written after registration and before the run finished; it does not change the registered scoring.
It re-solves the primary stage with a separate dense implementation (numpy.linalg, no shared code
with the runner), recounts the openings at Pi = 4, the first opener and the spacing ratio's inputs,
and recomputes forecasts N1-N5 and N7.  N6 uses the runner's seeded random null and is compared
only through the mean hop distance.  Run from the repository root.
"""
import json
from pathlib import Path

import numpy as np

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-calibrated-nucleation-v1')
SEEDS = (1311, 1312, 1313, 1314, 1315)
GAPS = (5., 10., 20., 50., 100., 200.)
STAGE = '17.75'


def load(seed):
    path = OUT / 'snapshots' / f'{seed}.npz'
    if not path.exists():
        return None
    z = np.load(path)
    if f'{STAGE}/area_um2' not in z:
        return None
    return {k.split('/')[1]: z[k] for k in z.files if k.startswith(STAGE + '/')}


def ramp(s, gap_nm, phi, top=25.):
    n = len(s['area_um2'])
    K = 0.9e-12 * s['area_um2'] * 1e-12
    L = np.zeros((n, n))
    for (a, b), w in zip(s['edge'], s['length_um']):
        dist = np.linalg.norm(s['xyz_um'][a] - s['xyz_um'][b]) * 1e-6
        g = (gap_nm * 1e-9)**3 * w * 1e-6 / (12e-3 * dist)
        L[a, b] += g; L[b, a] += g
    M = np.diag(K + L.sum(axis=1)) - L
    src = float(s['seal_factor']) * s['supply']
    th = 1. + .22 * s['rho']
    open_ = np.zeros(n, bool)
    out, level = [], 0.
    while not open_.all():
        u, o = np.flatnonzero(~open_), np.flatnonzero(open_)
        A = M[np.ix_(u, u)]
        slope = np.linalg.solve(A, K[u] * src[u])
        base = np.linalg.solve(A, L[np.ix_(u, o)] @ (phi * th[o])) if len(o) else np.zeros(len(u))
        need = np.full(len(u), np.inf)
        ok = slope > 1e-300
        need[ok] = (th[u][ok] - base[ok]) / slope[ok]
        need = np.maximum(need, level)
        j = int(np.argmin(need))
        if not np.isfinite(need[j]) or need[j] > top:
            break
        level = float(need[j]); open_[u[j]] = True; out.append((level, int(u[j])))
    return out, th


def main():
    snaps = {s: load(s) for s in SEEDS}
    runs = {s: json.loads((OUT / 'runs' / f'{s}.json').read_text()) for s in SEEDS if (OUT / 'runs' / f'{s}.json').exists()}
    usable = [s for s in SEEDS if snaps[s] is not None and runs.get(s, {}).get('stages', {}).get(STAGE, {}).get('qualification', {}).get('passed')]
    table, firsts, mismatch = {}, {}, []
    for s in usable:
        for h in GAPS:
            for phi in (.1, 1.):
                if phi == 1. and h != 50.:
                    continue
                ev, th = ramp(snaps[s], h, phi)
                c4 = sum(l <= 4. for l, _ in ev)
                table[(s, h, phi)] = c4
                theirs = next(r for r in runs[s]['stages'][STAGE]['results'] if r['gap_nm'] == h and r['phi'] == phi)
                if theirs['counts']['4'] != c4:
                    mismatch.append((s, h, phi, c4, theirs['counts']['4']))
                if h == 50. and phi == .1 and ev:
                    i = ev[0][1]
                    firsts[s] = (float(np.linalg.norm(snaps[s]['xyz_um'][i]) / np.linalg.norm(snaps[s]['xyz_um'], axis=1).max()),
                                 float(snaps[s]['radius'][i]), float((th < th[i]).mean()))
    out = dict.fromkeys(('N1', 'N2', 'N3', 'N4', 'N5', 'N7'))
    if len(usable) >= 4:
        need = 4
        out['N1'] = all(table[(s, 50., .1)] <= 5 for s in usable)
        out['N2'] = all(table[(s, 5., .1)] >= .5 * len(snaps[s]['area_um2']) for s in usable)
        out['N3'] = all(all(table[(s, a, .1)] >= table[(s, b, .1)] for a, b in zip(GAPS, GAPS[1:])) for s in usable)
        out['N4'] = sum(s in firsts and firsts[s][1] >= .5 for s in usable) >= need
        out['N5'] = all(s in firsts and firsts[s][2] <= .25 for s in usable)
        out['N7'] = all(table[(s, 50., 1.)] >= 10 * max(table[(s, 50., .1)], 1) for s in usable)
    summary = json.loads((OUT / 'summary.json').read_text())
    theirs = (summary.get('score') or {}).get('outcomes') or {}
    res = dict(usable=usable, independent=out, reported={k: theirs.get(k) for k in out},
               agree=all(theirs.get(k) == v for k, v in out.items()), count_mismatches=mismatch,
               counts_at_4={f'{s}-{h:g}-{phi:g}': v for (s, h, phi), v in table.items()}, firsts=firsts)
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps(res, indent=1, default=str))


if __name__ == '__main__':
    main()
