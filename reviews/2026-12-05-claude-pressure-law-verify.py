"""Independent re-scoring of blastocyst-pressure-law-comparison-v1 from the raw saved trajectories.

Written after registration and before the run finished; it does not change the registered scoring.
It recomputes each forecast directly from the saved model snapshots (not from the runner's summaries)
and compares with summary.json.  Run from the repository root.
"""
import json
from pathlib import Path

import numpy as np

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pressure-law-comparison-v1')
ARMS = ('L0', 'L1', 'L2', 'L3', 'W40', 'W60')
SEEDS, CLOCKS = (1314, 1315), (0.5, 0.25)


def load():
    runs = {}
    for p in sorted((OUT / 'runs').glob('*.json')):
        d = json.loads(p.read_text())
        arm, seed, dt = p.stem.split('-')
        runs[(arm, int(seed), float(dt))] = d
    return runs


def snap(readout, t):
    return min(readout['snapshots'], key=lambda s: abs(s['t'] - t))


def dominant(readout, lo=31.0, hi=36.0):
    tail = [s for s in readout['snapshots'] if lo - 1e-9 <= s['t'] <= hi + 1e-9]
    ok = True
    for s in tail:
        ok &= s['share'] >= 0.8 and (s['lead_clearance'] or 0) >= 0.01 and s['crossing'] == 0
    leads = [set(map(tuple, s['lead'])) for s in tail]
    ok &= all(a & b for a, b in zip(leads, leads[1:]))
    return bool(ok)


def main():
    runs = load()
    qual = {k: v['readout'] is not None for k, v in runs.items()}
    def r(a, s, dt):
        return runs[(a, s, dt)]['readout'] if qual.get((a, s, dt)) else None
    def robust(a, s):
        x = [r(a, s, dt) for dt in CLOCKS]
        if None in x:
            return None
        c = [dominant(y) for y in x]
        return c[0] if c[0] == c[1] else 'unresolved'
    out = {}
    v = [robust('L3', s) for s in SEEDS]
    out['P1'] = None if None in v else any(x is True for x in v)
    x = [r('L3', 1314, dt) for dt in CLOCKS]
    out['P2'] = None if None in x else all(snap(y, 36)['wet'] >= 4 for y in x)
    pr = [(r('L1', s, dt), r('L3', s, dt)) for s in SEEDS for dt in CLOCKS]
    out['P3'] = None if any(a is None or b is None for a, b in pr) else \
        sum(dominant(a) == dominant(b) for a, b in pr) >= 3
    p4 = [(r('L2', s, 0.5), r('L0', s, 0.5)) for s in SEEDS]
    out['P4'] = None if any(a is None or b is None for a, b in p4) else all(
        snap(a, 36)['water'] > snap(b, 36)['water'] and snap(a, 36)['share'] < snap(b, 36)['share'] for a, b in p4)
    v = [robust('W40', s) for s in SEEDS]
    out['P5'] = None if None in v else any(x is True for x in v)
    same = []
    for (a, s, dt), d in runs.items():
        if a == 'L0' or d['readout'] is None or r('L0', s, dt) is None:
            continue
        base = r('L0', s, dt)
        same.append(snap(d['readout'], 36)['labels'] == snap(base, 36)['labels'] and
                    [f['final_match'] for f in d['readout']['families']] == [f['final_match'] for f in base['families']])
    out['P6'] = None if len(same) < 20 else all(same)
    summary = json.loads((OUT / 'summary.json').read_text())
    reported = (summary.get('score') or {}).get('outcomes')
    table = []
    for a in ARMS:
        for s in SEEDS:
            for dt in CLOCKS:
                d = runs.get((a, s, dt))
                if d is None or d['readout'] is None:
                    table.append(dict(arm=a, seed=s, dt=dt, qualified=False,
                                      error=None if d is None else d['summary'].get('error')))
                    continue
                y = d['readout']
                rows = {}
                for t in (36.0, 48.0):
                    q = snap(y, t)
                    rows[t] = dict(t=q['t'], water=q['water'], wet=q['wet'], share=q['share'], leader=q['share'] * q['water'])
                table.append(dict(arm=a, seed=s, dt=dt, qualified=True, dom_31_36=dominant(y),
                                  dom_43_48=dominant(y, 43.0, 48.0), at36=rows[36.0], at48=rows[48.0],
                                  max_share_after_18=max(q['share'] for q in y['snapshots'] if q['t'] >= 18),
                                  crossing=y['max_crossing'], water_salt_error=y['water_salt_error'],
                                  mergers=sum(len(q['new_wet_pairs']) for q in y['snapshots'] if q['t'] >= 18)))
    res = dict(independent=out, reported=reported, agree=reported == out, gate=summary.get('reproduction_gate'),
               table=table)
    (OUT / 'verification.json').write_text(json.dumps(res, indent=1))
    print('independent', out)
    print('reported   ', reported, 'agree:', reported == out)
    print('gate', {k: v['passed'] for k, v in (summary.get('reproduction_gate') or {}).items()})
    print(f"{'arm':4s} {'seed':5s} {'dt':5s} {'W36':>6s} {'wet':>4s} {'share36':>8s} {'L36':>6s} {'dom31-36':>9s} "
          f"{'W48':>6s} {'wet':>4s} {'share48':>8s} {'dom43-48':>9s} {'maxshare':>9s} {'merg':>5s}")
    for row in table:
        if not row['qualified']:
            print(row['arm'], row['seed'], row['dt'], 'UNQUALIFIED', row.get('error'))
            continue
        a, b = row['at36'], row['at48']
        print(f"{row['arm']:4s} {row['seed']:5d} {row['dt']:<5g} {a['water']:6.3f} {a['wet']:4d} {a['share']:8.3f} "
              f"{a['leader']:6.3f} {str(row['dom_31_36']):>9s} {b['water']:6.3f} {b['wet']:4d} {b['share']:8.3f} "
              f"{str(row['dom_43_48']):>9s} {row['max_share_after_18']:9.3f} {row['mergers']:5d}")


if __name__ == '__main__':
    main()
