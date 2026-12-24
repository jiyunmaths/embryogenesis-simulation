"""Post hoc: all ten items recomputed with the class at t = 200 (index -101) and at t = 60 instead of t = 300; where the swapping cells sit in gain; V with and without the late swaps."""
import numpy as np
from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import noise_gain_map as Q
C = Q.Cases(H.OUTROOT/'noise-gain-map-v1')
def trunc(idx):
    def get(t):
        c = C(t); return dict(c, cls=np.concatenate([c['cls'][:, :idx], c['cls'][:, idx:idx+1]], axis=1) if idx != -1 else c['cls'], times=c['times'])
    return get
T = C(('none', 25, 0.))['times']; i60 = int(np.flatnonzero(T == 60)[0])
def at(idx):
    def get(t):
        c = C(t); cls = c['cls'][:, :idx+1]; return dict(c, cls=cls, times=T[:idx+1] if idx != len(T)-1 else T)
    return get
for nm, idx in (('t=300', len(T)-1), ('t=200', int(np.flatnonzero(T == 200)[0])), ('t=60', i60)):
    v = Q.items(at(idx))['level0']; print(nm, {k: bool(v[k]) for k in v if k.startswith('I')}, 'collapse', v['collapse'])
print('V kin2x0.5 O100 CV.10 at t=300', Q.composition(C(('kin2x0.5', 100, .1))['cls'][0][-1]), 'at t=200', Q.composition(C(('kin2x0.5', 100, .1))['cls'][0][-101]))
for t, h, n in ((('kin2x0.5', 100, .1), 12, 14), (('kin2x0.5', 400, .1), 31, 11), (('kin2x0.5', 400, .2), 12, 11)):
    g = C(t)['gains'][h]; print(Q.name_of(t), 'gain of the swapping cell', round(float(g[n]), 3), 'rank among 16 (1 lowest)', int((g < g[n]).sum()+1))
print('cells still N with G/B above 0.03 and N/B below 0.97 at t=300 in Kin2 x0.5 (possible later swaps):')
B = H.published_bounds(H.params())
for o in Q.OMEGAS:
    for c in Q.CVS:
        d = C(('kin2x0.5', o, c)); g = d['GN'][0][-1]; k = (d['cls'][0][-1] == 0)&(g[..., 0]/B[0] > .03); print('  ', o, c, int(k.sum()), 'max G/B in N', round(float((g[..., 0]/B[0])[d['cls'][0][-1] == 0].max()), 4))
