"""Independent re-scoring of blastocyst-identity-step-convergence-v1 from the saved run files.

Written after registration and before any run had finished.  It does not import the runner.
"""
import json
from pathlib import Path
import numpy as np

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-identity-step-convergence-v1')
SEEDS, DTS, FINE = (1311, 1312, 1313, 1314, 1315), (.25, .125, .0625, .03125), .03125
P = dict(C1=.80, C2=.50, C3=.55, C4=.70, C5=.60, C6=.50, C7=.65, C8=.50)


def read(s, d, c='default'):
    p = OUT / 'runs' / f'{s}-dt{d:g}-{c}.json'
    if not p.exists():
        return None
    r = json.loads(p.read_text())
    if 'error' in r or '18' not in r['stages'] or r['stages']['18']['n'] != 64 or r['water'] != 0.:
        return None
    return r


def table(r, stage, field):
    s = r['stages'][stage]
    return dict(zip(s['addresses'], s[field]))


def diff(a, b, stage='18', field='labels'):
    x, y = table(a, stage, field), table(b, stage, field)
    assert set(x) == set(y)
    return sorted(k for k in x if x[k] != y[k])


def gap(a, b, stage='18'):
    x, y = table(a, stage, 'state'), table(b, stage, 'state')
    f = lambda v: np.log(max(v[0], 1e-300) / max(v[1], 1e-300))
    return float(max(abs(f(x[k]) - f(y[k])) for k in x))


def main():
    R = {(s, d): read(s, d) for s in SEEDS for d in DTS}
    out = dict.fromkeys(P)
    full = lambda seeds: all(R[(s, d)] for s in seeds for d in DTS)
    D = {s: {d: diff(R[(s, d)], R[(s, FINE)]) for d in DTS[:-1]} for s in SEEDS if full([s])}
    st = dict(valid=sum(v is not None for v in R.values()), label_differences={s: {f'{d:g}': len(v) for d, v in x.items()} for s, x in D.items()})
    if full(SEEDS[:4]):
        out['C1'] = all(not D[s][d] for s in SEEDS[:4] for d in DTS[:-1])
        st['contrast_gap'] = {s: gap(R[(s, .0625)], R[(s, FINE)]) for s in SEEDS[:4]}
        out['C6'] = all(v < .05 for v in st['contrast_gap'].values())
    if full([1315]):
        n = [len(D[1315][d]) for d in DTS[:-1]]
        union = sorted(set().union(*D[1315].values()))
        early = diff(R[(1315, .25)], R[(1315, FINE)], '12')
        out.update(C2=n[2] == 0, C3=n[0] >= n[1] >= n[2], C5=len(union) <= 4, C7=len(early) >= 1)
        st.update(target_union=union, target_early=len(early), target_contrast_gap=gap(R[(1315, .0625)], R[(1315, FINE)]))
    clocks = [(R[(s, .125)], read(s, .125, c)) for s in (1314, 1315) for c in ('tight', 'radau')]
    if all(a and b for a, b in clocks):
        st['clock_differences'] = [len(diff(a, b)) for a, b in clocks]
        st['clock_contrast_gap'] = [gap(a, b) for a, b in clocks]
        out['C4'] = not any(st['clock_differences'])
    if full(SEEDS):
        st['inner_differences'] = {s: [len(diff(R[(s, d)], R[(s, FINE)], field='inner')) for d in DTS[:-1]] for s in SEEDS}
        out['C8'] = not any(n for v in st['inner_differences'].values() for n in v)
    sc = {k: v for k, v in out.items() if v is not None}
    summ = json.loads((OUT / 'summary.json').read_text())
    res = dict(stats=st, outcomes=out, brier=sum((P[k] - v)**2 for k, v in sc.items()) / len(sc) if sc else None,
               reported_outcomes=summ['outcomes'], reported_brier=summ['brier'], agree_with_runner=summ['outcomes'] == out)
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps(res, indent=1, default=str))
    print('label / inner differences against the finest step, and largest |d log(N/G)|, by stage')
    for s in SEEDS:
        for d in DTS[:-1]:
            a, b = R[(s, d)], R[(s, FINE)]
            if a and b:
                print(s, d, ' '.join('t%s: %d/%d/%.3g' % (t, len(diff(a, b, t)), len(diff(a, b, t, 'inner')), gap(a, b, t))
                                     for t in ('6', '9', '12', '15', '18') if t in a['stages'] and t in b['stages']
                                     and set(a['stages'][t]['addresses']) == set(b['stages'][t]['addresses'])))
    for s in SEEDS:
        if R[(s, FINE)]:
            x = R[(s, FINE)]['stages']['18']
            lg = sorted(abs(np.log(max(v[0], 1e-300) / max(v[1], 1e-300))) for v in x['state'])
            print(s, 'finest: counts', x['counts'], 'inner', sum(x['inner']), 'smallest |log(N/G)|', [round(v, 3) for v in lg[:4]],
                  'wall', {f'{d:g}': round(json.loads((OUT / 'runs' / f'{s}-dt{d:g}-default.json').read_text())['wall']) for d in DTS})
    if 1315 in D:
        b = R[(1315, FINE)]
        st18 = table(b, '18', 'state'); inner = table(b, '18', 'inner')
        for k in sorted(set().union(*D[1315].values())):
            print('1315 cell', k, 'inner', inner[k], 'finest log(N/G) %.3f' % np.log(st18[k][0] / st18[k][1]),
                  {f'{d:g}': table(R[(1315, d)], '18', 'labels')[k] for d in DTS})


if __name__ == '__main__':
    main()
