"""Independent re-computation of part of blastocyst-nucleation-race-v1.

Written after registration and before the run finished; it does not change the registered scoring.
A separate dense implementation (numpy.linalg, LSODA, volumes rather than log-volumes, no shared
code with the runner) re-integrates the 1-hour ramp at each gap for histories 1314 and 1311 and
compares contacts ever opened, the peak open and the leader's share at 3 pL with the runner.
Run from the repository root.
"""
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = BASE / 'blastocyst-nucleation-race-v1'
SRC = BASE / 'blastocyst-calibrated-nucleation-v1' / 'snapshots'
P0 = 2 * 500. * np.sin(np.deg2rad(35.)) / 1.
H = np.tan(np.deg2rad(17.5)); VS = 2 * np.pi * H * (3 + H * H) / 6
PIMAX, RAMP, END = 1990. / P0, 3600., 3600. + 14400.


def run(seed, gap_nm):
    z = np.load(SRC / f'{seed}.npz')
    s = {k.split('/')[1]: z[k] for k in z.files if k.startswith('17.75/')}
    n = len(s['area_um2'])
    K = 0.9e-6 * s['area_um2']
    L = np.zeros((n, n))
    for (a, b), w in zip(s['edge'], s['length_um']):
        g = (gap_nm * 1e-3)**3 * w / (12e-3 * np.linalg.norm(s['xyz_um'][a] - s['xyz_um'][b]))
        L[a, b] += g; L[b, a] += g
    deg = L.sum(axis=1)
    src = float(s['seal_factor']) * s['supply']
    th = (1 + .22 * s['rho']) * P0
    opened = np.zeros(n, bool); v = np.full(n, VS)
    lvl = lambda t: PIMAX * min(t / RAMP, 1.)

    def seeds(t, vo, u, o, inv):
        po = th[o] * (VS / vo)**(1 / 3)
        pu = inv @ (K[u] * src[u] * lvl(t) * P0 + L[np.ix_(u, o)] @ po) if len(u) else np.zeros(0)
        return pu, po

    unit = np.linalg.solve(np.diag(K + deg) - L, K * src * P0)
    first = (th / unit).min()
    if first > PIMAX:
        return dict(ever=0, peak=0, share3=None)
    t = first / PIMAX * RAMP
    ever, peak, share3, closures = set(), 0, None, 0
    for _ in range(20000):
        while True:
            u, o = np.flatnonzero(~opened), np.flatnonzero(opened)
            inv = np.linalg.inv(np.diag(K[u] + deg[u]) - L[np.ix_(u, u)]) if len(u) else None
            if not len(u):
                break
            pu, _ = seeds(t, v[o], u, o, inv)
            m = pu - th[u]
            j = int(np.argmax(m))
            if m[j] < -1e-9 * P0:
                break
            opened[u[j]] = True; v[u[j]] = VS
        ever.update(o.tolist()); peak = max(peak, len(o))

        def rhs(time, y):
            pu, po = seeds(time, y, u, o, inv)
            d = K[o] * (src[o] * lvl(time) * P0 - po) - deg[o] * po + L[np.ix_(o, o)] @ po
            return d + (L[np.ix_(o, u)] @ pu if len(u) else 0.)
        e1 = lambda time, y: float((seeds(time, y, u, o, inv)[0] - th[u]).max()) if len(u) else -1.
        e1.terminal, e1.direction = True, 1.
        e2 = lambda time, y: float(y.min() - VS) + 1e-9 * VS
        e2.terminal, e2.direction = True, -1.
        target = 3000. if share3 is None else 10000.
        e3 = lambda time, y: float(y.sum() - target)
        e3.terminal, e3.direction = True, 1.
        stop = RAMP if t < RAMP * (1 - 1e-12) else END
        sol = solve_ivp(rhs, (t, stop), v[o], method='LSODA', rtol=1e-7, atol=1e-9, events=(e1, e2, e3))
        t = float(sol.t[-1]); v[o] = sol.y[:, -1]
        if sol.status == 0:
            if stop >= END:
                break
            continue
        if len(sol.t_events[2]):
            if share3 is None:
                share3 = float(v[o].max() / v[o].sum())
                continue
            break
        if len(sol.t_events[1]):
            i = o[int(np.argmin(v[o]))]
            opened[i] = False; v[i] = VS; closures += 1
            if not opened.any():
                break
    return dict(ever=len(ever), peak=peak, share3=share3, closures=closures)


def main():
    rows = json.loads((OUT / 'runs.json').read_text())
    table = {(r['job']['seed'], r['job']['gap'], r['job']['ramp'], r['job']['a0'], r['job']['rtol']): r['result'] for r in rows}
    out = []
    for seed in (1314, 1311):
        for gap in (5., 10., 20., 50.):
            mine = run(seed, gap)
            theirs = table[(seed, gap, 3600., 1., 1e-6)]
            m3 = (theirs.get('marks') or {}).get('3000')
            out.append(dict(seed=seed, gap=gap, mine=mine,
                            runner=dict(ever=theirs.get('ever_opened'), peak=theirs.get('peak_open'),
                                        share3=None if m3 is None else m3['leader_share'], closures=theirs.get('closures')),
                            agree=mine['ever'] == theirs.get('ever_opened') and mine['peak'] == theirs.get('peak_open')))
    res = dict(rows=out, agree=sum(r['agree'] for r in out), total=len(out))
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
