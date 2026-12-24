"""Second post hoc script: half-commitment times, the transient, an alternative reading of 'other', an independent item recount, ligand. Not registered."""
import numpy as np, json
from benchmarks.stage_response import commitment_speed as M
OUT = '/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-speed-v1'; C = M.Cases(OUT)
H_PER = 2.3/np.log(2)
print('1. T50, T75, T90 of C, the first time, and Dc in units and hours; and the half-life at which T90 is 24 h')
for k in M.KINETICS:
    for v in M.VARIATIONS:
        d = C((k, v, 'main')); s = M.committed_series(d['cls'][0]); T = d['times']; f = [M.first_time(s, T, x) for x in (.5, .75, .9)]; dc, t9 = M.durations(s, T)
        print(f'   {k:10s} {v}  T50 {f[0]}  T75 {f[1]}  T90 {f[2]}  Dc {dc}  hours T90 {t9*H_PER if t9 else None}  half-life for T90 in 24 h {24/t9*np.log(2) if t9 else None}')
print('2. lowest C after first reaching .90 (does commitment hold?), b')
for k in M.KINETICS[1:]:
    d = C((k, 'b', 'main')); s = M.committed_series(d['cls'][0]); T = d['times']; i = np.flatnonzero(s >= .9)[0]; print('   ', k, 'min after', s[i:].min().round(3), 'at t', T[i:][np.argmin(s[i:])])
print('3. alternative: count "other" cells with G > 2N as G and N > 2G as N; T90 and when (first time)')
for k in ('none', 'kin2x0.7', 'kin2x0.5', 'vsn1x2', 'candidate1'):
    d = C((k, 'b', 'main')); c, GN, T = d['cls'][0].copy(), d['GN'][0], d['times']; o = c == 3; c[o & (GN[..., 0] > 2*GN[..., 1])] = 1; c[o & (GN[..., 1] > 2*GN[..., 0])] = 0
    s = M.committed_series(c); i = int(np.argmin(abs(T-7.25))); print(f'   {k:10s} alt C(7.25) {s[i]:.3f} (N {(c[i]==0).mean():.2f} G {(c[i]==1).mean():.2f})  alt T90 {M.first_time(s,T,.9)}  final N {(c[-1]==0).mean():.2f};  share of cells in alt-G at 7.25 that end N {((c[i]==1)&(c[-1]==0)).sum()/max(1,(c[i]==1).sum()):.2f}')
print('4. independent recount of S4-S9')
d = C(('kin2x0.5', 'b', 'main')); e = d['cls'][0][-1]; n = (e == 0).sum(1); g = (e == 1).sum(1); print('   S4', ((n >= 2) & (g >= 2)).mean(), 'S7', ((n/(n+g) >= .25) & (n/(n+g) <= .75)).mean())
a = C(('kin2x0.5', 'a', 'main')); e2 = a['cls'][0][-1]; print('   S5', (((e2 == 0).sum(1) >= 2) & ((e2 == 1).sum(1) >= 2)).mean())
aucs = []
for hh in range(24):
    x, y = d['gains'][hh][e[hh] == 1], d['gains'][hh][e[hh] == 0]; aucs.append(np.mean([(u > w)+.5*(u == w) for u in x for w in y]))
print('   S6', np.mean(aucs), len(aucs))
ft = []
for hh in range(24):
    m = {}
    for kk in (0, 1):
        t = [d['times'][np.argmax(d['cls'][0][:, hh, c] == kk)] for c in range(16) if (d['cls'][0][:, hh, c] == kk).any()]; m[kk] = np.median(t)
    ft.append(m[0] < m[1])
print('   S8', np.mean(ft))
r = C(('kin2x0.5', 'b', 'revert')); i = int(np.flatnonzero(r['times'] == 60)[0]); x, y = r['cls'][0][i], r['cls'][0][-1]; c = x <= 1; print('   S9', (x[c] == y[c]).mean(), c.sum())
print('5. first-N share of committing lineage: order by arm, median first N and G times pooled, b')
for k in M.KINETICS:
    d = C((k, 'b', 'main')); cl, T = d['cls'][0], d['times']; f = {kk: [T[np.argmax(cl[:, h, c] == kk)] for h in range(24) for c in range(16) if (cl[:, h, c] == kk).any()] for kk in (0, 1)}; print(f'   {k:10s} first N median {np.median(f[0]):.2f}  first G median {np.median(f[1]):.2f}')
