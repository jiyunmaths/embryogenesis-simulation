"""Post hoc for noise-gain-settled-v1 (written after scoring)."""
import json, numpy as np
from benchmarks.stage_response import noise_gain_settled as W, noise_gain_map as Q
from pathlib import Path
out = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/noise-gain-settled-v1'); r = json.load(open(out/'result.json')); A, B = r['parts']['A']['all_batches'], r['parts']['B']['all_batches']
CA, CB = Q.Cases(out/'A'), Q.Cases(out/'B')
print('S, V, pooled S [90%]: point  A  B'); d = []
for t in Q.tasks():
    k = Q.name_of(t); a, b = A[k], B[k]; p = r['pooled'].get(k)
    if t[2] > 0: d.append((t, a['S'], b['S']))
    print(f"{k:24s} S {a['S'] if a['S'] is None else round(a['S'],3)} {b['S'] if b['S'] is None else round(b['S'],3)} pooled {None if not p else [round(p[x],3) for x in ('S','low','high')]} V {a['V'] if a['V'] is None else round(a['V'],3)} {b['V'] if b['V'] is None else round(b['V'],3)} both {a.get('both')} {b.get('both')}")
x = np.array([(s, u) for _, s, u in d]); print('S, A against B over 27 points: r', round(np.corrcoef(x.T)[0, 1], 3), 'mean |diff|', np.abs(x[:, 0]-x[:, 1]).mean().round(3), 'max', np.abs(x[:, 0]-x[:, 1]).max().round(3), 'mean (B-A)', (x[:, 1]-x[:, 0]).mean().round(3))
from scipy.stats import spearmanr
for q, c in (('A', 0), ('B', 1)):
    for kin in Q.KINETICS:
        pts = [(t[2]*np.sqrt(t[1]), d[i][c+1]) for i, (t, _, _) in enumerate(d) if t[0] == kin]; print(q, kin, 'spearman S vs CV*sqrt(Omega)', round(spearmanr(*zip(*pts))[0], 3))
for q, c in (('A', CA), ('B', CB)):
    for t in Q.tasks():
        l = r['parts'][q]['late'][Q.name_of(t)]
        if l[0]['last_change'] > 200: print('late', q, Q.name_of(t), [(x['last_change'], x['changed_after_300']) for x in l])
rng = np.random.default_rng(1)
def boot(c, t):
    e = np.asarray(c(t)['cls'][0][-1]).reshape(Q.VECTORS, Q.REPLICATES, 16); return np.quantile([W.share_general(e[rng.integers(0, 6, 6)], 6) for _ in range(2000)], (.05, .95)).round(3)
for t in (('vsn1x2', 100, .1), ('kin2x0.5', 100, .1), ('none', 100, .05), ('kin2x0.5', 100, .05)): print('bootstrap over 6 vectors', t, 'A', boot(CA, t), 'B', boot(CB, t))
