"""Independent re-scoring of blastocyst-inner-contact-site-v1.

Written after registration and before the run.  It does not import the runner.  Contact types and radii
of the selected contacts are recomputed from the pinned snapshots; gates and forecasts from runs.json.
"""
import json
from pathlib import Path
import numpy as np

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, SS, SRC = (BASE / n for n in ('blastocyst-inner-contact-site-v1', 'blastocyst-seed-spread-site-v1', 'blastocyst-calibrated-nucleation-v1'))
SEEDS, CONS, ARMS, SIG, D = (1311, 1312, 1313, 1314, 1315), ('none', 'no-seed', 'gap-0.1', 'gap-0.01', 'gap-0.001'), ('open', 'sealed'), (.03, .1), 8
P = dict(I1=.80, I2=.25, I3=.90, I4=.85, I5=.60, I6=.60, I7=.20, I8=.75)


def geometry(seed):
    z = np.load(SRC / 'snapshots' / f'{seed}.npz')
    pairs = [tuple(p) for p in json.loads((SRC / 'runs' / f'{seed}.json').read_text())['stages']['17.75']['pairs']]
    surface = set()
    for (a, b), r in zip(pairs, z['17.75/rim'].astype(bool)):
        if r:
            surface |= {a, b}
    return pairs, np.array([(a in surface) + (b in surface) for a, b in pairs]), z['17.75/radius']


def main():
    T = {(j['seed'], j['constraint'], j['arm'], j['sigma'], j['draw'], j['rtol']): r['result']
         for r in json.loads((OUT / 'runs.json').read_text()) for j in [r['job']]}
    V = {(j['seed'], j['arm'], j['sigma'], j['draw'], j['gap'], j['rtol']): r['result']
         for r in json.loads((SS / 'runs.json').read_text()) for j in [r['job']]}
    ok = lambda r: r is not None and 'error' not in r and r.get('selected')
    same = lambda a, b: bool(ok(a) and ok(b) and a['selected']['contact'] == b['selected']['contact'] and a['ever_opened'] == b['ever_opened'])
    tol = sum(same(T.get((s, c, a, x, 0, 1e-6)), T.get((s, c, a, x, 0, 1e-8))) for s in SEEDS for c in CONS for a in ARMS for x in SIG)
    rep = sum(same(T.get((s, 'none', a, x, d, 1e-6)), V.get((s, a, x, d, 50., 1e-6))) for s in SEEDS for a in ARMS for x in SIG for d in range(D))
    geo = {s: geometry(s) for s in SEEDS}
    R, bad = {}, []
    for (s, c, a, x, d, r), v in T.items():
        if r != 1e-6 or not ok(v):
            continue
        q = v['selected']; pairs, kind, radius = geo[s]; i = q['index']
        if tuple(q['contact']) != pairs[i] or kind[i] != q['kind'] or abs(radius[i] - q['radius']) > 1e-12:
            bad.append((s, c, a, x, d))
        R[(s, c, a, x, d)] = dict(i=i, kind=int(kind[i]), radius=float(radius[i]), share=q['share'], ever=v['ever_opened'],
                                  open=q['open'], kinds=v['opened_kinds'], t=v['marks']['1000']['t'] / 3600)
    pool = lambda cons, arms, sig: [R.get((s, c, a, x, d)) for s in SEEDS for c in cons for a in arms for x in sig for d in range(D)]
    frac = lambda rows, f: sum(r is not None and bool(f(r)) for r in rows) / len(rows)
    st = dict(valid_fraction=frac(pool(CONS, ARMS, SIG), lambda r: True))
    out = dict.fromkeys(P)
    if st['valid_fraction'] >= .95 and tol >= 95 and rep == 160:
        inner = {c: {x: frac(pool([c], ARMS, [x]), lambda r: r['kind'] == 0) for x in SIG} for c in CONS}
        rad = sorted(r['radius'] for r in pool(['gap-0.01'], ['sealed'], [.03]) if r)
        cmp = [(R.get((s, 'none', 'open', .03, d)), R.get((s, 'gap-0.01', 'open', .03, d))) for s in SEEDS for d in range(D)]
        cmp = [(a, b) for a, b in cmp if a and b and a['kind'] != 0]
        st.update(inner={c: {str(x): v for x, v in d.items()} for c, d in inner.items()},
                  single=frac(pool(CONS, ARMS, SIG), lambda r: r['share'] >= .8),
                  no_seed_open_oi=frac(pool(['no-seed'], ['open'], [.03]), lambda r: r['kind'] == 1),
                  sealed_median_radius=float(np.median(rad)),
                  sealed_in_band=frac(pool(['gap-0.01'], ['sealed'], [.03]), lambda r: .67 <= r['radius'] <= .77),
                  compared=len(cmp), changed=sum(a['i'] != b['i'] for a, b in cmp))
        out = dict(I1=inner['gap-0.1'][.03] == 0, I2=inner['gap-0.1'][.1] >= .025, I3=inner['gap-0.01'][.03] == 0 and inner['gap-0.01'][.1] == 0,
                   I4=st['single'] >= .95, I5=.30 <= st['no_seed_open_oi'] <= .55, I6=st['sealed_median_radius'] >= .58,
                   I7=st['sealed_in_band'] >= .30, I8=None if len(cmp) < 20 else st['changed'] / len(cmp) <= .30)
    sc = {k: v for k, v in out.items() if v is not None}
    summ = json.loads((OUT / 'summary.json').read_text()); rp = summ.get('score') or {}
    res = dict(tolerance=tol, reported_tolerance=summ['gate']['agree'], reproduction=rep, reported_reproduction=summ['reproduction']['agree'],
               stats=st, outcomes=out, brier=sum((P[k] - v)**2 for k, v in sc.items()) / len(sc) if sc else None,
               reported_outcomes=rp.get('outcomes'), reported_brier=rp.get('brier'),
               agree_with_runner=rp.get('outcomes') == out and tol == summ['gate']['agree'] and rep == summ['reproduction']['agree'],
               field_mismatches=bad, errors=sum(v is None or 'error' in v for v in T.values()),
               no_seed_inner_sites=sum(r is not None and r['kind'] == 0 for r in pool(['no-seed'], ARMS, SIG)))
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1, default=int))
    print(json.dumps(res, indent=1, default=int))
    print('constraint arm sigma | II/OI/OO | radius q25 med q75 | in band | single | mean ever | mean t(h) | same site as none')
    for c in CONS:
        for a in ARMS:
            for x in SIG:
                rows = [r for r in pool([c], [a], [x]) if r]
                rd = np.array([r['radius'] for r in rows])
                pairs_ = [(R.get((s, 'none', a, x, d)), R.get((s, c, a, x, d))) for s in SEEDS for d in range(D)]
                print(c, a, x, '|', [sum(r['kind'] == k for r in rows) for k in (0, 1, 2)], '| %.2f %.2f %.2f' % tuple(np.percentile(rd, [25, 50, 75])),
                      '| %.2f' % np.mean((rd >= .67) & (rd <= .77)), '| %.2f' % np.mean([r['share'] >= .8 for r in rows]),
                      '| %.2f' % np.mean([r['ever'] for r in rows]), '| %.3f' % np.mean([r['t'] for r in rows]),
                      '| %.2f' % np.mean([p and q and p['i'] == q['i'] for p, q in pairs_]))


if __name__ == '__main__':
    main()
