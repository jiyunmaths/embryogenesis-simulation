"""Independent re-scoring of blastocyst-seed-spread-site-v1.

Written after registration and before the run.  It does not import the runner.  Contact types, radii,
thresholds and seed deviates of the selected contacts are recomputed from the pinned snapshots; gates
and forecasts from runs.json.
"""
import json
from pathlib import Path
import numpy as np

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, PG, JT, SRC = (BASE / n for n in ('blastocyst-seed-spread-site-v1', 'blastocyst-pump-gate-site-v1',
                                       'blastocyst-junction-threshold-site-v1', 'blastocyst-calibrated-nucleation-v1'))
SEEDS, ARMS, SIG, GAPS, D = (1311, 1312, 1313, 1314, 1315), ('open', 'sealed'), (.01, .03, .1, .3), (50., 20.), 8
P = dict(S1=.85, S2=.75, S3=.80, S4=.45, S5=.70, S6=.25, S7=.75, S8=.40, S9=.30)


def geometry(seed):
    z = np.load(SRC / 'snapshots' / f'{seed}.npz')
    pairs = [tuple(p) for p in json.loads((SRC / 'runs' / f'{seed}.json').read_text())['stages']['17.75']['pairs']]
    surface = set()
    for (a, b), r in zip(pairs, z['17.75/rim'].astype(bool)):
        if r:
            surface |= {a, b}
    kind = np.array([(a in surface) + (b in surface) for a, b in pairs])
    return dict(pairs=pairs, kind=kind, radius=z['17.75/radius'], theta=1 + .22 * z['17.75/rho'])


def main():
    T = {(j['seed'], j['arm'], j['sigma'], j['draw'], j['gap'], j['rtol']): r['result']
         for r in json.loads((OUT / 'runs.json').read_text()) for j in [r['job']]}
    V = {(r['job']['seed'], r['job']['gate'], r['job']['gap'], r['job']['rtol']): r['result'] for r in json.loads((PG / 'runs.json').read_text())}
    W = {(r['job']['seed'], r['job']['tau'], r['job']['gap'], r['job']['rtol']): r['result'] for r in json.loads((JT / 'runs.json').read_text())}
    ok = lambda r: r is not None and 'error' not in r and r.get('selected')
    same = lambda a, b: bool(ok(a) and ok(b) and a['selected']['contact'] == b['selected']['contact'] and a['ever_opened'] == b['ever_opened'])
    tol = sum(same(T.get((s, a, x, 0, h, 1e-6)), T.get((s, a, x, 0, h, 1e-8))) for s in SEEDS for a in ARMS for x in SIG for h in GAPS)
    rep = sum(same(T.get((s, 'open', 0., 0, h, 1e-6)), V.get((s, 'polar', h, 1e-6))) for s in SEEDS for h in GAPS) \
        + sum(same(T.get((s, 'sealed', 0., 0, h, 1e-6)), W.get((s, 2., h, 1e-6))) for s in SEEDS for h in GAPS)
    geo = {s: geometry(s) for s in SEEDS}
    R, mismatch = {}, []
    for (s, a, x, d, h, r), v in T.items():
        if r != 1e-6 or not ok(v):
            continue
        c, G = v['selected'], geo[s]; i = c['index']
        scale = np.exp(x * np.random.default_rng([s, d]).standard_normal(len(G['pairs']))) if x > 0 else np.ones(len(G['pairs']))
        if tuple(c['contact']) != G['pairs'][i] or G['kind'][i] != c['kind'] or abs(G['radius'][i] - c['radius']) > 1e-12 \
                or abs(G['theta'][i] - c['theta']) > 1e-12 or abs(scale[i] - c['scale']) > 1e-12:
            mismatch.append((s, a, x, d, h))
        floor = G['theta'] <= .80
        R[(s, a, x, d, h)] = dict(i=i, kind=int(G['kind'][i]), radius=float(G['radius'][i]), theta=float(G['theta'][i]),
                                  share=c['share'], first=v['first']['contact'], ever=v['ever_opened'], open=c['open'],
                                  floor_rank=int((scale[floor] > scale[i]).sum()), n_floor=int(floor.sum()),
                                  best_ratio=bool(i == int(np.argmax(scale / G['theta'] / np.where((G['kind'] == 2) & (a == 'sealed'), 2., 1.)))))
    pool = lambda arms, sig, h=50.: [R.get((s, a, x, d, h)) for s in SEEDS for a in arms for x in sig for d in range(D)]
    frac = lambda rows, f: sum(r is not None and bool(f(r)) for r in rows) / len(rows)
    usable = frac(pool(ARMS, SIG) + pool(ARMS, SIG, 20.), lambda r: True)
    out, st = dict.fromkeys(P), dict(valid_fraction=usable)
    if usable >= .95 and tol >= 76 and rep == 20:
        base = {s: R.get((s, 'open', 0., 0, 50.)) for s in SEEDS}
        mv = [(r := R.get((s, 'open', .01, d, 50.))) is not None and base[s] is not None and r['i'] != base[s]['i'] for s in SEEDS for d in range(D)]
        rad = sorted(r['radius'] for r in pool(['sealed'], [.03]) if r)
        st.update(moved=sum(mv) / len(mv), single_50=frac(pool(ARMS, SIG[:3]), lambda r: r['share'] >= .8),
                  first_wins=frac(pool(ARMS, SIG), lambda r: r['i'] == r['first']),
                  open_oi=frac(pool(['open'], [.03]), lambda r: r['kind'] == 1), open_ii=frac(pool(['open'], SIG[1:]), lambda r: r['kind'] == 0),
                  sealed_in_band=frac(pool(['sealed'], [.03]), lambda r: .67 <= r['radius'] <= .77),
                  sealed_median_radius=float(np.median(rad)), open_above_floor=frac(pool(['open'], [.3]), lambda r: r['theta'] > .80),
                  single_20=frac(pool(ARMS, [.1], 20.), lambda r: r['share'] >= .8))
        out = dict(S1=st['moved'] >= .75, S2=st['single_50'] >= .95, S3=st['first_wins'] >= .90, S4=.2 <= st['open_oi'] <= .6,
                   S5=st['open_ii'] >= .05, S6=st['sealed_in_band'] >= .30, S7=st['sealed_median_radius'] < .67,
                   S8=st['open_above_floor'] >= .30, S9=st['single_20'] >= .50)
    sc = {k: v for k, v in out.items() if v is not None}
    summ = json.loads((OUT / 'summary.json').read_text()); rp = summ.get('score') or {}
    res = dict(tolerance=tol, reported_tolerance=summ['gate']['agree'], reproduction=rep, reported_reproduction=summ['reproduction']['agree'],
               stats=st, outcomes=out, brier=sum((P[k] - v)**2 for k, v in sc.items()) / len(sc) if sc else None,
               reported_outcomes=rp.get('outcomes'), reported_brier=rp.get('brier'),
               agree_with_runner=rp.get('outcomes') == out and tol == summ['gate']['agree'] and rep == summ['reproduction']['agree'],
               field_mismatches=mismatch, errors=sum(v is None or 'error' in v for v in T.values()),
               reasons={str(k): n for k, n in zip(*np.unique([str(v.get('reason')) for v in T.values()], return_counts=True))})
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1, default=int))
    print(json.dumps(res, indent=1, default=int))
    print('descriptive table: arm gap sigma | kinds II/OI/OO | radius q25 med q75 | in band | single | first wins | theta>floor | floor-rank 0 | best a/theta | mean ever/open')
    for a in ARMS:
        for h in GAPS:
            for x in SIG:
                rows = [r for r in pool([a], [x], h) if r]
                rd = np.array([r['radius'] for r in rows])
                print(a, h, x, '|', [sum(r['kind'] == k for r in rows) for k in (0, 1, 2)], '| %.2f %.2f %.2f' % tuple(np.percentile(rd, [25, 50, 75])),
                      '| %.2f' % np.mean((rd >= .67) & (rd <= .77)), '| %.2f' % np.mean([r['share'] >= .8 for r in rows]),
                      '| %.2f' % np.mean([r['i'] == r['first'] for r in rows]), '| %.2f' % np.mean([r['theta'] > .8 for r in rows]),
                      '| %.2f' % np.mean([r['floor_rank'] == 0 for r in rows]), '| %.2f' % np.mean([r['best_ratio'] for r in rows]),
                      '| %.1f/%.1f' % (np.mean([r['ever'] for r in rows]), np.mean([r['open'] for r in rows])))
    for s in SEEDS:
        G = geo[s]; f = G['theta'] <= .80
        print(s, 'floor contacts', int(f.sum()), 'of', len(f), 'by kind', [int((f & (G['kind'] == k)).sum()) for k in (0, 1, 2)],
              'floor radius by kind', [round(float(G['radius'][f & (G['kind'] == k)].mean()), 2) if (f & (G['kind'] == k)).any() else None for k in (0, 1, 2)],
              'floor OI in band', round(float(((G['radius'] >= .67) & (G['radius'] <= .77))[f & (G['kind'] == 1)].mean()), 2))


if __name__ == '__main__':
    main()
