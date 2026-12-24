"""Post hoc checks on noise-gain-map-v1 (unqualified run), written after scoring. Not registered; no verdict changes."""
import json
import numpy as np
from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import noise_gain_map as Q
OUT = H.OUTROOT/'noise-gain-map-v1'; C = Q.Cases(OUT); rows = json.loads((OUT/'rows.json').read_text()); B = H.published_bounds(H.params())
print('1. batches failing the constant-tail gate, and every cell that changes class in the last 101 samples (t 199.. 300)')
tot = 0
for r in rows:
    t = tuple(r['task']); t = (t[0], t[1], t[2])
    for li, lv in enumerate(r['levels']):
        if lv['constant_tail']: continue
        c = C(t); cls, GN, T = c['cls'][li], c['GN'][li], c['times']; ch = np.argwhere((cls[-101:] != cls[-1]).any(0))
        for h, n in ch:
            q = cls[-101:, h, n]; k = np.flatnonzero(q[1:] != q[:-1]); tot += 1
            print(f'   {Q.name_of(t)} level {li} history {h} cell {n}: classes {[int(q[0])]+[int(q[i+1]) for i in k]} at t {[float(T[-101:][i+1]) for i in k]}; G/B {GN[-1,h,n,0]/B[0]:.4f} N/B {GN[-1,h,n,1]/B[1]:.4f} now, G/B {GN[-101,h,n,0]/B[0]:.4f} N/B {GN[-101,h,n,1]/B[1]:.4f} at t=200')
print('   total cell-level events', tot, 'of', 36*2*768, 'cell-levels')
print('2. share S with those cells excluded / with class at t = 200 instead of 300; change')
for r in rows:
    t = tuple(r['task']); c = C(t); a = Q.gain_share(c['cls'][0][-1]); b = Q.gain_share(c['cls'][0][-101])
    if any(not lv['constant_tail'] for lv in r['levels']): print('  ', Q.name_of(t), 'S(300)', a, 'S(200)', b)
print('3. bootstrap over the six gain vectors (2000): S at the items, 90% interval')
rng = np.random.default_rng(0)
def boot(t, n=2000):
    e = Q.blocks(C(t)['cls'][0][-1]); out = []
    for _ in range(n):
        i = rng.integers(0, 6, 6); out.append(Q.gain_share(e[i].reshape(48, 16)))
    return np.quantile([x for x in out if x is not None], [.05, .5, .95])
for lab, t in (('I1 vsn1x2 100 .10', ('vsn1x2', 100, .1)), ('I2 kin2x0.5 100 .10', ('kin2x0.5', 100, .1)), ('I4 none 100 .05', ('none', 100, .05)), ('none 100 .10', ('none', 100, .1))): print('  ', lab, np.round(boot(t), 3))
print('4. collapse: S by x = CV sqrt(Omega), and the range on each diagonal')
for k in Q.KINETICS:
    print('  ', k, {f'x={c*np.sqrt(o):.1f}': [round(Q.gain_share(C((k, o2, c2))['cls'][0][-1]), 3) for c2, o2 in d] for d in Q.DIAGONALS for c, o in [d[0]]})
print('5. S against x across all 9 CV>0 points, Spearman within kinetics; and pooled S differences at equal x between kinetics')
from scipy.stats import spearmanr
for k in Q.KINETICS:
    pts = [(c*np.sqrt(o), Q.gain_share(C((k, o, c))['cls'][0][-1])) for o in Q.OMEGAS for c in Q.CVS if c > 0]; print('  ', k, 'Spearman', round(spearmanr(*zip(*pts))[0], 3), sorted((round(x, 2), round(s, 2)) for x, s in pts))
print('6. both-lineage fraction and N share at CV 0 by Omega; N share by vector SD')
for k in Q.KINETICS:
    print('  ', k, [(o, round(M.both_fraction(C((k, o, 0.))['cls'][0][-1]), 2), round(float((C((k, o, 0.))['cls'][0][-1] == 0).mean()), 2)) for o in Q.OMEGAS])
print('7. committed share and AUC by Omega at CV .10: AUC is not S (both high AUC and low S can occur); within-vector SD of N count', [(k, o, round(np.mean([b.sum(1).std(ddof=1) for b in (Q.blocks(C((k, o, .1))['cls'][0][-1]) == 0)]), 2)) for k in Q.KINETICS for o in Q.OMEGAS])
