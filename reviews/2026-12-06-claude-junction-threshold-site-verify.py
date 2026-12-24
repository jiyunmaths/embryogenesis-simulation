"""Independent re-scoring of blastocyst-junction-threshold-site-v1.

Written after registration and before the run.  It does not import the runner.  Contact types and radii
of the selected contacts are recomputed from the pinned snapshots; gates and forecasts from runs.json.
"""
import json
from pathlib import Path
import numpy as np

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, PREV, SRC = (BASE / n for n in ('blastocyst-junction-threshold-site-v1', 'blastocyst-pump-gate-site-v1',
                                     'blastocyst-calibrated-nucleation-v1'))
SEEDS, TAUS, GAPS, TOLS = (1311, 1312, 1313, 1314, 1315), (1., 1.25, 1.5, 1.75, 2., 2.5, 3., 4.), (50., 20.), (1e-6, 1e-8)
P = dict(J1=.80, J2=.45, J3=.55, J4=.50, J5=.35, J6=.85, J7=.75, J8=.70)


def geometry(seed):
    z = np.load(SRC / 'snapshots' / f'{seed}.npz')
    pairs = [tuple(p) for p in json.loads((SRC / 'runs' / f'{seed}.json').read_text())['stages']['17.75']['pairs']]
    surface = set()
    for (a, b), r in zip(pairs, z['17.75/rim'].astype(bool)):
        if r:
            surface |= {a, b}
    return {p: ((p[0] in surface) + (p[1] in surface), float(z['17.75/radius'][i])) for i, p in enumerate(pairs)}


def main():
    T = {(r['job']['seed'], r['job']['tau'], r['job']['gap'], r['job']['rtol']): r['result']
         for r in json.loads((OUT / 'runs.json').read_text())}
    V = {(r['job']['seed'], r['job']['gate'], r['job']['gap'], r['job']['rtol']): r['result']
         for r in json.loads((PREV / 'runs.json').read_text())}
    ok = lambda r: r is not None and 'error' not in r and r.get('selected')
    same = lambda a, b: bool(ok(a) and ok(b) and a['selected']['contact'] == b['selected']['contact'] and a['ever_opened'] == b['ever_opened'])
    agree = sum(same(T.get((s, x, h, TOLS[0])), T.get((s, x, h, TOLS[1])))
                and T[(s, x, h, TOLS[0])]['selected']['open'] == T[(s, x, h, TOLS[1])]['selected']['open']
                for s in SEEDS for x in TAUS for h in GAPS)
    repro = sum(same(T.get((s, 1., h, r)), V.get((s, 'polar', h, r))) for s in SEEDS for h in GAPS for r in TOLS)
    geo = {s: geometry(s) for s in SEEDS}
    table, mismatch = {}, []
    for (s, x, h, r), v in T.items():
        if r != TOLS[0] or not ok(v):
            continue
        c = v['selected']; kind, radius = geo[s][tuple(c['contact'])]
        if kind != c['kind'] or abs(radius - c['radius']) > 1e-12:
            mismatch.append((s, x, h))
        table[(s, x, h)] = dict(contact=c['contact'], kind=kind, radius=radius, share=c['share'], open=c['open'],
                                ever=v['ever_opened'], kinds=v['opened_kinds'], t_h=v['marks']['1000']['t'] / 3600,
                                first_kind=v['first']['kind'], first_t_h=v['first']['t'] / 3600, closures=v['closures'])
    use = [s for s in SEEDS if all((s, x, 50.) in table for x in TAUS)]
    out, star = dict.fromkeys(P), {}
    if len(use) >= 4 and agree >= 76 and repro == 20:
        c = lambda s, x, h=50.: table[(s, x, h)]
        star = {s: next((x for x in TAUS if c(s, x)['kind'] == 1), None) for s in use}
        out['J1'] = all(star[s] is not None and star[s] <= 2 for s in use)
        out['J2'] = sum(star[s] is not None and star[s] <= 1.5 for s in use) >= 4
        out['J3'] = all(c(s, x)['share'] >= .8 for s in use for x in TAUS)
        out['J4'] = sum(c(s, 2.5)['kind'] == 1 and .67 <= c(s, 2.5)['radius'] <= .77 for s in use) >= 4
        out['J5'] = sum(ok(V.get((s, 'basal', 50., 1e-6))) and c(s, 2.5)['contact'] == V[(s, 'basal', 50., 1e-6)]['selected']['contact'] for s in use) >= 3
        out['J6'] = all(star[s] is not None and all(c(s, x)['kind'] == 1 for x in TAUS if x >= star[s]) for s in use)
        out['J7'] = all(c(s, 4.)['contact'] == c(s, 3.)['contact'] for s in use)
        if all((s, x, 20.) in table for s in use for x in TAUS):
            out['J8'] = all(c(s, x, 20.)['share'] < .8 for s in use for x in TAUS)
    sc = {k: v for k, v in out.items() if v is not None}
    summ = json.loads((OUT / 'summary.json').read_text()); rep = summ.get('score') or {}
    res = dict(tolerance_agree=agree, reported_agree=summ['gate']['agree'], reproduction=repro,
               reported_reproduction=summ['reproduction']['agree'], usable=use, crossover={str(k): v for k, v in star.items()},
               outcomes=out, brier=sum((P[k] - v)**2 for k, v in sc.items()) / len(sc) if sc else None,
               reported_outcomes=rep.get('outcomes'), reported_brier=rep.get('brier'),
               agree_with_runner=rep.get('outcomes') == out and agree == summ['gate']['agree'] and repro == summ['reproduction']['agree'],
               field_mismatches=mismatch, errors=[str(k) for k, v in T.items() if v is None or 'error' in v],
               reasons=sorted({str(v.get('reason')) for v in T.values()}),
               table={f'{s}-{x:g}-{h:g}': v for (s, x, h), v in table.items()})
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != 'table'}, indent=1))
    for h in GAPS:
        for x in TAUS:
            print(h, x, ' | '.join(f"{s}:k{v['kind']} r{v['radius']:.2f} sh{v['share']:.2f} o{v['open']}/{v['ever']}{v['kinds']} 1st k{v['first_kind']}@{v['first_t_h']:.2f} t{v['t_h']:.2f}"
                                   for s in SEEDS if (v := table.get((s, x, h)))))
    for s in SEEDS:
        b = V[(s, 'basal', 50., 1e-6)]['selected']
        print(s, 'basal v1', b['contact'], round(b['radius'], 2), '| tau2.5', table[(s, 2.5, 50.)]['contact'], '| tau4', table[(s, 4., 50.)]['contact'])


if __name__ == '__main__':
    main()
