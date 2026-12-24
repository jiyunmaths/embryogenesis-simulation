"""Independent re-scoring of blastocyst-live-cavity-timestep-convergence-v1.

Written after registration and before the run finished; it does not change the registered scoring.
It recomputes the read-outs from the full saved results (not the runner's reduced files) with its
own implementation of the agreement rule, horizons, verdicts and forecasts, and compares them with
the runner's summary.  Run from the repository root.
"""
import json
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-live-cavity-timestep-convergence-v1')
TIMES = (12., 18., 24., 30., 36., 42., 48.)
STEPS = ('0.5', '0.25', '0.125', '0.0625')
P = dict(T1=.15, T2=.15, T3=.85, T4=.65, T5=.35, T6=.50, T7=.50, T8=.40)


def load(name):
    p = OUT / 'full' / f'{name}.json'
    if not p.exists():
        return None
    d = json.loads(p.read_text())
    if d['neck_failures'] or d['max_crossing'] != 0:
        return None
    back = {tuple(e['compartment']): frozenset(e['old_contact']) for e in d.get('persistent_events', [])}
    rows = {}
    for s in d['snapshots']:
        if round(s['t'], 9) in TIMES:
            lead = {back.get(tuple(x), frozenset(x)) for x in s['lead']}
            rows[round(s['t'], 9)] = (lead, s['share'] or 0., s['wet'], s['water'], tuple(zip(s['addresses'], s['labels'])))
    return rows


def same(a, b):
    lead = bool(a[0] & b[0]) or (a[2] == 0 and b[2] == 0)
    water = abs(a[3] - b[3]) <= .05 * max(abs(a[3]), abs(b[3]))
    return lead and abs(a[1] - b[1]) <= .05 and a[2] == b[2] and water and dict(a[4]) == dict(b[4])


def horizon(a, b):
    h = None
    for t in TIMES:
        if not same(a[t], b[t]):
            return h, False
        h = t
    return h, True


def main():
    runs = {n: load(n) for n in [f'L-{s}-{d}' for s in (1314, 1315) for d in STEPS] + ['C1', 'C2', 'H1', 'H2', 'P1']}
    out, hz, verd = {}, {}, {}
    for s in (1314, 1315):
        ladder = [runs[f'L-{s}-{d}'] for d in STEPS]
        pairs = [None if a is None or b is None else horizon(a, b) for a, b in zip(ladder, ladder[1:])]
        hz[s] = pairs
        if pairs[1] is None or pairs[2] is None:
            verd[s] = 'unscored'
        elif pairs[1][1] and pairs[2][1]:
            verd[s] = 'converged at 0.125'
        elif pairs[2][1]:
            verd[s] = 'provisional at 0.0625'
        else:
            verd[s] = 'not converged'
    out['T1'] = None if verd[1314] == 'unscored' else verd[1314] == 'converged at 0.125'
    out['T2'] = None if verd[1315] == 'unscored' else verd[1315] == 'converged at 0.125'
    lad = [runs[f'L-{s}-{d}'] for s in (1314, 1315) for d in STEPS]
    out['T3'] = None if None in lad else all(dict(runs[f'L-{s}-{d}'][48.][4]) == dict(runs[f'L-{s}-0.5'][48.][4])
                                             for s in (1314, 1315) for d in STEPS)
    fine = [hz[s][2] for s in (1314, 1315)]
    out['T4'] = None if None in fine else all((h or 0) >= 18. for h, _ in fine)
    out['T5'] = None if hz[1314][2] is None else hz[1314][2][1]
    c = runs['L-1314-0.5']
    out['T6'] = None if c is None else c[48.][1] >= .8
    h1, b = runs['H1'], runs['L-1314-0.25']
    out['T7'] = None if h1 is None or b is None else bool(h1[48.][0] & b[48.][0]) or (h1[48.][2] == 0 and b[48.][2] == 0)
    p1, b = runs['P1'], runs['L-1314-0.125']
    out['T8'] = None if p1 is None or b is None else not same(p1[48.], b[48.])
    scored = {k: v for k, v in out.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    summary = json.loads((OUT / 'summary.json').read_text())
    theirs = summary.get('score') or {}
    table = {n: None if r is None else [(t, sorted(map(sorted, r[t][0])), round(r[t][1], 4), r[t][2], round(r[t][3], 4)) for t in TIMES]
             for n, r in runs.items()}
    res = dict(independent=out, reported=theirs.get('outcomes'), agree=theirs.get('outcomes') == out,
               verdicts=verd, reported_verdicts=theirs.get('verdicts'), horizons={str(k): v for k, v in hz.items()},
               brier=brier, reported_brier=theirs.get('brier'), gates=summary.get('gates'), table=table)
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps(res, indent=1, default=str))


if __name__ == '__main__':
    main()
