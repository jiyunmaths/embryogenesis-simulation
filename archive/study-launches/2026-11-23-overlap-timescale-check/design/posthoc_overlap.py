"""POST HOC (after outcomes), overlap-timescale-check-v1: readouts the draft listed but the registered
protocol omitted, and which criterion drives A2. Changes no verdict."""
import json
import numpy as np
from benchmarks.stage_response import overlap_timescale_check as T
p = T.H.params(); d = T.load_data(); med = T.medians(d); cuts = T.cuts_from(med)
res = json.load(open(T.H.OUTROOT/'overlap-timescale-check-v1/result.json'))['part_A']
iv = res['data_intervals']; c = T.quadrant(d['x'], cuts)
sd = lambda x, q, j: float(x[q == j[0]][:, j[1]].std(ddof=1))
K = {'EPI_N': (T.EPI, 0), 'EPI_G': (T.EPI, 1), 'PRE_N': (T.PRE, 0), 'PRE_G': (T.PRE, 1)}
fr = lambda q: [round(float((q == k).mean()), 3) for k in range(4)]
print('data fractions EPI,PRE,DP,DN', fr(c), {k: round(sd(d['x'], c, v), 2) for k, v in K.items()},
      'pooled rho', round(float(T.H.X.rho(d['x'][:, 0], d['x'][:, 1])), 3))
lev = T.reference_levels(p); mp = T.affine_map(lev, med); pools = T.part_a_pools(p); counts = T.mixture_counts(d['label'])
def sim(name, sn, sg, n=200):
    out = []
    for k in range(n):
        rng = np.random.default_rng([T.SEED, 1, {'M0': 0, 'M1': 1}[name], k])
        gn = np.concatenate([pools[name][t][rng.integers(0, len(pools[name][t]), counts[t])] for t in 'NGD'])
        x = T.to_signal(gn, mp)+rng.standard_normal((len(gn), 2))*[sn, sg]; q = T.quadrant(x, cuts)
        out.append([*fr(q), *[sd(x, q, v) for v in K.values()], T.H.X.rho(x[:, 0], x[:, 1])])
    return np.nanmean(out, 0).round(3)
att = res['models']['M0/affine']['attaining_pairs']
print('M0 attaining pairs', len(att), 's_N', sorted({a[0] for a in att}), 's_G', sorted({a[1] for a in att}))
for a in att[::max(1, len(att)//4)]:
    print('M0', a, 'fractions EPI,PRE,DP,DN', sim('M0', *a)[:4], 'SD EPI_N,EPI_G,PRE_N,PRE_G', sim('M0', *a)[4:8], 'rho', sim('M0', *a)[8])
for m in ('M0/affine', 'M1/affine', 'M0/anchor'):
    s = res['models'][m]['matching_statistics']
    n_ok = sum(iv['sd_dp_N']['lo'] <= r['sd_dp_N'] <= iv['sd_dp_N']['hi'] for r in s); g_ok = sum(iv['sd_dp_G']['lo'] <= r['sd_dp_G'] <= iv['sd_dp_G']['hi'] for r in s)
    print(m, 'matching', len(s), 'NANOG SD ok', n_ok, 'GATA6 SD ok', g_ok)
for m in ('M0', 'M1'):
    x = T.to_signal(pools[m]['D'], mp); print(m, 'latent DP log signal median', np.median(x, 0).round(2), 'SD', x.std(0).round(2), 'data DP median', np.median(d['x'][c == T.DP], 0).round(2))
