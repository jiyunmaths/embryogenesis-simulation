"""Independent re-scoring of blastocyst-low-water-refinement-v1 from raw saved trajectories.

Written after registration and before the run finished; it does not change the registered scoring.
It reimplements dominance, winner, containment, classification and the forecasts directly from the
saved snapshots and compares them with summary.json.  Run from the repository root.
"""
import json
from pathlib import Path

BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
NEW = BASE / 'blastocyst-low-water-refinement-v1'
OLD = BASE / 'blastocyst-pressure-law-comparison-v1' / 'runs'


def readout(arm, seed, dt):
    p = (NEW / 'runs' if dt in (0.125, 0.0625) else OLD) / f'{arm}-{seed}-{dt:g}.json'
    return json.loads(p.read_text())['readout']


def snap(r, t):
    return min(r['snapshots'], key=lambda s: abs(s['t'] - t))


def dominant(r, lo, hi):
    tail = [s for s in r['snapshots'] if lo - 1e-9 <= s['t'] <= hi + 1e-9]
    ok = all(s['share'] >= 0.8 and (s['lead_clearance'] or 0) >= 0.01 and s['crossing'] == 0 for s in tail)
    sets = [set(map(tuple, s['lead'])) for s in tail]
    return bool(ok and all(a & b for a, b in zip(sets, sets[1:])))


def describe(r):
    s36, s48 = snap(r, 36), snap(r, 48)
    return dict(dom=dominant(r, 31, 36), dom2=dominant(r, 43, 48), win=sorted(map(tuple, s36['lead'])),
                win48=sorted(map(tuple, s48['lead'])),
                contained=s36['crossing'] == 0 and (s36['lead_clearance'] or 0) >= 0.01,
                share36=s36['share'], share48=s48['share'], wet36=s36['wet'], wet48=s48['wet'],
                water36=s36['water'], clear36=s36['lead_clearance'], clear48=s48['lead_clearance'],
                first80=next((s['t'] for s in r['snapshots'] if s['t'] >= 18 and s['share'] >= 0.8), None),
                maxshare=max(s['share'] for s in r['snapshots'] if s['t'] >= 18))


def main():
    rows = {}
    for arm, seeds, dts in (('W40', (1314, 1315), (0.5, 0.25, 0.125, 0.0625)), ('L0', (1314, 1315), (0.5, 0.25, 0.125))):
        for s in seeds:
            for dt in dts:
                r = readout(arm, s, dt)
                rows[(arm, s, dt)] = None if r is None else describe(r)
    verdicts = {}
    for s in (1314, 1315):
        ladder = [rows[('W40', s, dt)] for dt in (0.25, 0.125, 0.0625)]
        if None in ladder:
            verdicts[s] = 'unresolved'
            continue
        same = (len({x['dom'] for x in ladder}) == 1 and len({tuple(x['win']) for x in ladder}) == 1
                and len({x['contained'] for x in ladder}) == 1)
        d = [abs(ladder[1]['share36'] - ladder[0]['share36']), abs(ladder[2]['share36'] - ladder[1]['share36'])]
        verdicts[s] = ('robust cavity' if ladder[0]['dom'] else 'robust no cavity') if same and max(d) <= 0.05 else 'unresolved'
    g = rows.get
    out = dict(R1=g(('W40', 1314, 0.125))['dom'], R2=g(('W40', 1314, 0.0625))['dom'],
               R3=verdicts[1314] == 'robust cavity',
               R4=not any(g(('W40', 1315, dt))['dom'] for dt in (0.125, 0.0625)),
               R5=not any(g(('L0', s, 0.125))['dom'] for s in (1314, 1315)))
    summ = json.loads((NEW / 'summary.json').read_text())
    rep = summ['score']['outcomes']
    rv = {k: v[0] for k, v in summ['verdicts'].items()}
    res = dict(independent=out, reported=rep, agree=out == rep, verdicts=verdicts, reported_verdicts=rv,
               gate=summ['gate'], rows={f'{a}-{s}-{dt:g}': v for (a, s, dt), v in rows.items()})
    (NEW / 'verification.json').write_text(json.dumps(res, indent=1, default=str))
    print('independent', out); print('reported   ', rep, 'agree', out == rep)
    print('verdicts', verdicts, 'reported', rv); print('gate', summ['gate'])
    print(f"{'run':16s} {'dom31-36':>8s} {'dom43-48':>8s} {'share36':>8s} {'share48':>8s} {'wet36':>5s} {'wet48':>5s} {'first80':>7s} {'clear36':>7s} {'clear48':>7s} winner36")
    for (a, s, dt), v in rows.items():
        c48 = 'None' if v['clear48'] is None else f"{v['clear48']:.3f}"
        c36 = 'None' if v['clear36'] is None else f"{v['clear36']:.3f}"
        print(f"{a}-{s}-{dt:<8g} {str(v['dom']):>8s} {str(v['dom2']):>8s} {v['share36']:8.3f} {v['share48']:8.3f} {v['wet36']:5d} {v['wet48']:5d} {str(v['first80']):>7s} {c36:>7s} {c48:>7s} {v['win'][:2]}")


if __name__ == '__main__':
    main()
