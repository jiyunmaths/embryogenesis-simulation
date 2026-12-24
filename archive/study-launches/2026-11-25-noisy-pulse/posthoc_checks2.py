"""Post hoc 2: what decides K7, K8 and the memory in the low pulse? Also where do whole-tissue targets go, and preparation-level spread."""
import numpy as np, json
from pathlib import Path
from benchmarks.stage_response import noisy_pulse as N
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noisy-pulse-v1'); ids, st, o = N.cohort(); L = {a: np.load(OUT/f'{a}.npz') for a in N.ARMS}; E = lambda a, om: L[a][f'fine_{om}'][:, :, -1]
for om in (100, 400):
    for a, cls in (('one_high48', 1), ('one_low24', 0)):
        t = [N.target_of(o, k, 1-cls) for k in range(40)]; f = lambda arm: np.array([[int(E(arm, om)[k, r, t[k]]) for r in range(5)] for k in range(40)]); g = f(a); w = f(a[4:])
        print(om, a, 'target end classes one-cell', np.bincount(g.ravel(), minlength=4), 'whole', np.bincount(w.ravel(), minlength=4), 'preparations with the target flipped in all 5 replicates', int((g == cls).all(1).sum()))
for arm, cls in (('high48', 0), ('low24', 1)):
    for om in (100, 400):
        m = N.memory_by_prep(E(arm, om), o, cls); print(arm, om, 'M by preparation: mean %.3f SD %.3f share>0 %.2f' % (m.mean(), m.std(), (m > 0).mean()), 'bootstrap', N.interval(E(arm, om), o, cls))
# within low24 the origin difference: chance of ending G by origin class including untagged cells
for om in (100, 400):
    e = E('low24', om); print('low24', om, 'P(end G) by origin N, G, untagged', [round(float((e[:, :, :][np.broadcast_to((o == c)[:, None], e.shape)] == 1).mean()), 3) for c in (0, 1, -1)])
    for a in ('sham', 'high48', 'fresh'): print('  ', a, om, 'P(end G) by origin', [round(float((E(a, om)[np.broadcast_to((o == c)[:, None], e.shape)] == 1).mean()), 3) for c in (0, 1, -1)])
print('tissue N count (mean, SD over histories) at Omega 100:', {a: (round(float((E(a, 100) == 0).sum(-1).mean()), 2), round(float((E(a, 100) == 0).sum(-1).std()), 2)) for a in ('sham', 'high48', 'low24', 'fresh')}, 'at 400', {a: (round(float((E(a, 400) == 0).sum(-1).mean()), 2), round(float((E(a, 400) == 0).sum(-1).std()), 2)) for a in ('sham', 'high48', 'low24', 'fresh')})
for om in (100, 400):
    s = {a: L[a][f'fine_{om}'] for a in ('high48', 'fresh')}; two = {a: ((s[a] == 0).sum(-1) >= 2) & ((s[a] == 1).sum(-1) >= 2) for a in s}; print(om, 'R at t=20,30,40,50,60,100', {a: [round(float(two[a][:, :, t-1].mean()), 2) for t in (20, 30, 40, 50, 60, 100)] for a in s})
