"""Post hoc checks on commitment-speed-v1, written after scoring. Not registered."""
import sys
from pathlib import Path
import numpy as np
from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-speed-v1')
C = M.Cases(OUT); B = H.published_bounds(H.params()); print('published bounds', B)
ARMS = [('kin2x0.5', 'c', 'main'), ('kin2x0.5', 'b', 'main'), ('kin2x0.5', 'a', 'main'), ('candidate1', 'c', 'main'), ('candidate1', 'b', 'main'), ('kin2x0.5', 'b', 'ramp'), ('candidate1', 'b', 'ramp'), ('vsn1x2', 'b', 'main'), ('kin2x0.7', 'b', 'main'), ('none', 'b', 'main')]
print('\n1. class fractions N G coactive other, and committed, over time (fine level)')
for t in ARMS:
    d = C(t); cls, T = d['cls'][0], d['times']; print(M.name_of(t))
    for u in (0, .5, 1, 2, 3, 5, 7.25, 10, 15, 20, 30, 45, 60, 100, 300):
        i = int(np.argmin(abs(T-u))); f = [(cls[i] == k).mean() for k in range(4)]; print(f'   t {T[i]:6.2f}  '+'  '.join(f'{x:.3f}' for x in f)+f'   C {f[0]+f[1]:.3f}   mean G {d["GN"][0,i,...,0].mean():.2f} N {d["GN"][0,i,...,1].mean():.2f}')
print('\n2. pilot statistic: coexpressing loss, 0.77 to 0.10, and first time at or below 0.10; own (published) bounds')
def first(x, T, line):
    k = np.flatnonzero(x <= line); return T[k[0]] if k.size else np.nan
for k in M.KINETICS:
    for v in M.VARIATIONS:
        d = C((k, v, 'main')); co = (d['cls'][0] == 2).mean((1, 2)); T = d['times']; print(f'   {k:10s} {v}  D {first(co,T,.10)-first(co,T,.77):7.2f}  T10 {first(co,T,.10):7.2f}')
print('\n3. reversals: committed cells that later leave the class or swap, fine level; share of cells whose first commitment is not their final class')
for t in ARMS:
    d = C(t); cls = d['cls'][0]; S, h, n = cls.shape; first_c = np.full((h, n), -1); final = cls[-1]
    for a in range(h):
        for b in range(n):
            k = np.flatnonzero((cls[:, a, b] == 0) | (cls[:, a, b] == 1)); first_c[a, b] = cls[k[0], a, b] if k.size else -1
    m = (first_c >= 0) & ((final == 0) | (final == 1)); sw = (first_c[m] != final[m]); nn = [(final[m] == 0)[(first_c[m] == 0)].mean() if (first_c[m] == 0).any() else np.nan, (final[m] == 1)[(first_c[m] == 1)].mean() if (first_c[m] == 1).any() else np.nan]
    print(f'   {M.name_of(t):22s} changed lineage {sw.mean():.3f}  (first N keep {nn[0]:.2f}, first G keep {nn[1]:.2f})  first N {np.mean(first_c==0):.2f} G {np.mean(first_c==1):.2f} none {np.mean(first_c<0):.2f}')
print('\n4. first-commitment time and last time uncommitted, per cell')
for t in ARMS:
    d = C(t); c = (d['cls'][0] <= 1); T = d['times']; n = c.shape[1]*c.shape[2]; f = c.reshape(len(T), n); fi = np.array([T[np.flatnonzero(f[:, j])[0]] if f[:, j].any() else np.nan for j in range(n)]); un = np.array([T[np.flatnonzero(~f[:, j])[-1]] for j in range(n)])
    print(f'   {M.name_of(t):22s} first commit median {np.nanmedian(fi):6.2f} 90% {np.nanquantile(fi,.9):6.2f}  last uncommitted median {np.median(un):6.2f} 90% {np.quantile(un,.9):6.2f}')
print('\n5. where "other" sits, Kin2 x0.5 b: G and N of other cells at t = 3 and 10')
d = C(('kin2x0.5', 'b', 'main')); T = d['times']
for u in (1, 2, 3, 5, 10, 20, 30):
    i = int(np.argmin(abs(T-u))); m = d['cls'][0][i] == 3; g = d['GN'][0][i]; print(f'   t {u:3}  other {m.mean():.3f}  G {g[...,0][m].mean() if m.any() else np.nan:.2f}  N {g[...,1][m].mean() if m.any() else np.nan:.2f}')
print('\n6. bootstrap over histories (20000), b unless stated: Dc, T90 cannot be bootstrapped per cell; resample histories')
rng = np.random.default_rng(1)
for k, v in (('kin2x0.5', 'b'), ('kin2x0.5', 'a'), ('kin2x0.5', 'c'), ('candidate1', 'b'), ('vsn1x2', 'b')):
    d = C((k, v, 'main')); T = d['times']; per = ((d['cls'][0] <= 1) & (d['cls'][0] >= 0)).mean(2); D = []; R = []
    for _ in range(400):
        i = rng.integers(0, per.shape[1], per.shape[1]); s = per[:, i].mean(1); a, b = M.first_time(s, T, M.C_LO), M.first_time(s, T, M.C_HI); D.append(b-a if a is not None and b is not None else np.nan); R.append(b if b is not None else np.nan)
    print(f'   {k} {v}  Dc 90% interval {np.nanquantile(D,.05):.1f}-{np.nanquantile(D,.95):.1f}  T90 {np.nanquantile(R,.05):.1f}-{np.nanquantile(R,.95):.1f}')
print('\n7. revert candidate1 b: flips after t = 60')
for k in ('kin2x0.5', 'candidate1'):
    d = C((k, 'b', 'revert')); T = d['times']; i = int(np.flatnonzero(T == 60)[0]); a, b = d['cls'][0][i], d['cls'][0][-1]
    print('   ', k, [[int(((a == x) & (b == y)).sum()) for y in range(4)] for x in range(4)], '(rows class at 60, columns at 300: N G coactive other)')
print('\n8. gains: AUC within history, b, candidate1; mean AUC by number of histories; N cells gain vs G cells gain, and committed order')
for k in M.KINETICS:
    d = C((k, 'b', 'main')); e = d['cls'][0][-1]; g = d['gains']; per = [H.auc(gg[ee == 1], gg[ee == 0]) for ee, gg in zip(e, g) if (ee == 0).any() and (ee == 1).any()]
    print(f'   {k:10s} AUC mean {np.mean(per):.3f}  SD over histories {np.std(per):.3f}  min {np.min(per):.2f}')
