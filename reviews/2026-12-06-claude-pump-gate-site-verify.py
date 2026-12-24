"""Independent re-scoring of blastocyst-pump-gate-site-v1.

Written after registration and before any outcome was read.  It does not import the runner.  Contact
types, radii and threshold ranks of each selected contact are recomputed from the pinned snapshots and
pair lists, and the tolerance gate and forecasts are recomputed from runs.json.  Run from the repo root.
"""
import json
from pathlib import Path
import numpy as np

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, SRC = BASE / 'blastocyst-pump-gate-site-v1', BASE / 'blastocyst-calibrated-nucleation-v1'
SEEDS, GATES, GAPS, TOLS = (1311, 1312, 1313, 1314, 1315), ('supply', 'uniform', 'polar', 'basal'), (50., 20.), (1e-6, 1e-8)
P = dict(G1=.80, G2=.55, G3=.60, G4=.80, G5=.75, G6=.40, G7=.60)


def geometry(seed):
    z = np.load(SRC / 'snapshots' / f'{seed}.npz')
    pairs = [tuple(p) for p in json.loads((SRC / 'runs' / f'{seed}.json').read_text())['stages']['17.75']['pairs']]
    rim, radius, rho = z['17.75/rim'].astype(bool), z['17.75/radius'], z['17.75/rho']
    surface = set()
    for (a, b), r in zip(pairs, rim):
        if r:
            surface |= {a, b}
    kind = {p: (p[0] in surface) + (p[1] in surface) for p in pairs}
    theta = 1 + .22 * rho
    return dict(index={p: i for i, p in enumerate(pairs)}, kind=kind, radius=radius, theta=theta)


def main():
    rows = json.loads((OUT / 'runs.json').read_text())
    T = {(r['job']['seed'], r['job']['gate'], r['job']['gap'], r['job']['rtol']): r['result'] for r in rows}
    geo = {s: geometry(s) for s in SEEDS}
    ok = lambda r: r is not None and 'error' not in r and r.get('selected')
    agree = 0
    for s in SEEDS:
        for g in GATES:
            for h in GAPS:
                a, b = T.get((s, g, h, TOLS[0])), T.get((s, g, h, TOLS[1]))
                agree += bool(ok(a) and ok(b) and a['selected']['contact'] == b['selected']['contact']
                              and a['ever_opened'] == b['ever_opened'] and a['selected']['open'] == b['selected']['open'])
    mismatch, table = [], {}
    for s in SEEDS:
        G = geo[s]
        for g in GATES:
            for h in GAPS:
                r = T.get((s, g, h, TOLS[0]))
                if not ok(r):
                    continue
                x = r['selected']; p = tuple(x['contact']); i = G['index'][p]
                mine = dict(kind=int(G['kind'][p]), radius=float(G['radius'][i]),
                            q=float((G['theta'] < G['theta'][i]).mean()), share=x['share'], open=x['open'],
                            ever=r['ever_opened'], t_h=r['marks']['1000']['t'] / 3600, closures=r['closures'],
                            first_kind=r['first'].get('kind'), first_radius=r['first'].get('radius'))
                if mine['kind'] != x['kind'] or abs(mine['radius'] - x['radius']) > 1e-12 or abs(mine['q'] - x['theta_quantile']) > 1e-12:
                    mismatch.append((s, g, h))
                table[(s, g, h)] = mine
    use = [s for s in SEEDS if all((s, g, 50.) in table for g in GATES)]
    out = dict.fromkeys(P)
    if len(use) >= 4 and agree >= 38:
        c = lambda s, g: table[(s, g, 50.)]
        out = dict(G1=all(c(s, 'polar')['share'] >= .8 for s in use),
                   G2=all(c(s, 'polar')['kind'] == 2 for s in use),
                   G3=sum(c(s, 'basal')['kind'] == 1 for s in use) >= 4,
                   G4=all(c(s, 'uniform')['q'] <= .05 for s in use),
                   G5=sum(c(s, 'basal')['radius'] < c(s, 'supply')['radius'] for s in use) >= 4,
                   G6=sum(.6 <= c(s, 'basal')['radius'] <= .85 for s in use) >= 4,
                   G7=all(c(s, g)['share'] >= .8 for s in use for g in GATES))
    sc = {k: v for k, v in out.items() if v is not None}
    brier = sum((P[k] - v)**2 for k, v in sc.items()) / len(sc) if sc else None
    summ = json.loads((OUT / 'summary.json').read_text())
    rep = (summ.get('score') or {})
    res = dict(tolerance_agree=agree, reported_agree=summ['gate']['agree'], usable=use, outcomes=out, brier=brier,
               reported_outcomes=rep.get('outcomes'), reported_brier=rep.get('brier'),
               agree_with_runner=rep.get('outcomes') == out and agree == summ['gate']['agree'], field_mismatches=mismatch,
               errors=[k for k, v in T.items() if v is None or 'error' in v], reasons=sorted({v.get('reason') for v in T.values()}, key=str),
               table={f'{s}-{g}-{h:g}': v for (s, g, h), v in table.items()})
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != 'table'}, indent=1))
    for g in GATES:
        for h in GAPS:
            print(g, h, ' | '.join(f"{s}:k{v['kind']} r{v['radius']:.2f} q{v['q']:.2f} sh{v['share']:.2f} o{v['open']}/{v['ever']} t{v['t_h']:.2f}h"
                                   for s in SEEDS if (v := table.get((s, g, h)))))


if __name__ == '__main__':
    main()
