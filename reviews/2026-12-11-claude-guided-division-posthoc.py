"""POST HOC (written after the outcomes of guided-division-v1 were known): where the guided arms' inner cells come
from, and whether the low-YAP result is more than its construction.

1. Per guided round (8->16 at birth 6.0, 16->32 later): how many cap-deprived daughters (smaller apical-patch share)
   were born exposed, and their birth polarity.
2. Inner counts at the end of the 16-cell and 32-cell stages beside the comparison runs of oriented-division-v1.
3. Polarity of inner and outer cells at 32 cells (t = 9.125): are the inner cells the apolar lineage?

Run: PYTHONPATH=. python reviews/2026-12-11-claude-guided-division-posthoc.py
"""
import json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
NEW, OLD = B / 'guided-division-v1/runs', B / 'oriented-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = ('g_full', 'g_half', 'g_half8', 'g_half_seal')
T32 = 9.125


def load(p):
    return json.loads(p.read_text())


def stage_end(r, n):
    hs = [h for h in r['history'] if h.get('cells') == n]
    return hs[-1]['inner'] if hs else None


def main():
    print('POST HOC.  1. Cap-deprived daughters born exposed, by round (birth time), and their birth polarity\n')
    for arm in ARMS:
        for k in SEEDS:
            r = load(NEW / f'{arm}-early-{k}.json')
            rounds = {}
            for e in r['guided']:
                low = int(np.argmin(e['shares']))
                rounds.setdefault(round(e['birth'], 3), []).append((e['birth_outside'][low], e['born'][low], e['tilt']))
            print(f'{arm}-{k}  ' + '  '.join(
                f'birth {t}: {sum(x[0] for x in v)}/{len(v)} exposed, birth polarity {min(x[1] for x in v):.2f}-{max(x[1] for x in v):.2f}'
                for t, v in sorted(rounds.items())))
        print()

    print('2. Inner cells at the end of the 16-cell and 32-cell stages\n')
    for arm in ARMS:
        print(arm.ljust(12), [(stage_end(load(NEW / f'{arm}-early-{k}.json'), 16), stage_end(load(NEW / f'{arm}-early-{k}.json'), 32)) for k in SEEDS])
    for arm in ('radial', 'none'):
        print((arm + ' (comp.)').ljust(12), [(stage_end(load(OLD / f'{arm}-early-{k}.json'), 16), stage_end(load(OLD / f'{arm}-early-{k}.json'), 32)) for k in SEEDS])

    print('\n3. Polarity at 32 cells (t = 9.125): inner cells vs outer cells\n')
    for arm in ARMS:
        for k in SEEDS:
            r = load(NEW / f'{arm}-early-{k}.json')
            c = next(c for c in r['cells'] if abs(c['t'] - T32) < 1e-9)
            pin = [p for p, i in zip(c['polarity'], c['inner']) if i]
            pout = [p for p, i in zip(c['polarity'], c['inner']) if not i]
            low_out = sum(p < .5 for p in pout)
            print(f'{arm}-{k}  inner {len(pin)} polarity max {max(pin) if pin else float("nan"):.2f}  |  outer {len(pout)}'
                  f' polarity median {np.median(pout):.2f}, below 0.5: {low_out}')
        print()


if __name__ == '__main__':
    main()
