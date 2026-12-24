"""Does a cell's ERK (deviation from its embryo's ICM mean at the same frame) predict its end identity,
window by window through the 12-h movies? Tracks = parent or daughter; identity from the tracked cell."""
import sys; sys.path.insert(0, sys.argv[2])
from load import load
import numpy as np
from collections import defaultdict
L = load(f'{sys.argv[1]}/Lineage_12hr.csv')
frame = defaultdict(list)
for r in L:
    if r['TE.ICM'] == 'ICM': frame[(r['Embryo.Id'], r['TimeM'])].append(r)
dev = defaultdict(list)   # (track) -> list of (time, deviation, identity)
for key, rows in frame.items():
    if len(rows) < 4: continue
    m = np.mean([r['Value'] for r in rows])
    for r in rows: dev[r['UniqueID'] + r['Mitosis']].append((r['TimeM'], r['Value']/m - 1, r['Identity']))
def auc(p, q):
    p, q = np.array(p), np.array(q)
    return float(np.mean(p[:, None] > q[None, :]) + .5*np.mean(p[:, None] == q[None, :]))
rng = np.random.default_rng(0)
print('window (h) | PrE cells | EPI cells | mean dev PrE | EPI | AUC  [bootstrap 95%]')
for lo in range(0, 12, 2):
    P, E = [], []
    for tr, v in dev.items():
        x = [d for t, d, i in v if lo*60 <= t < (lo+2)*60]; ident = v[0][2]
        if len(x) >= 4:
            (P if ident == 'PrE' else E if ident == 'EPI' else []).append(np.mean(x))
    if len(P) < 5 or len(E) < 5: continue
    a = auc(P, E); bs = [auc(rng.choice(P, len(P)), rng.choice(E, len(E))) for _ in range(1000)]
    print(f'  {lo:2d}-{lo+2:2d}     | {len(P):4d}      | {len(E):4d}      | {100*np.mean(P):+5.1f}%      | {100*np.mean(E):+5.1f}% | {a:.2f}  [{np.percentile(bs,2.5):.2f}, {np.percentile(bs,97.5):.2f}]')
