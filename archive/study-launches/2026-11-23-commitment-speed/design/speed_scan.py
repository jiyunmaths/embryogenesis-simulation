"""Design-stage algebra (no integration), commitment-speed draft: antisymmetric growth rate at the
homogeneous coexpressing state of the shared-pool circuit under parameter changes."""
import json, sys
import numpy as np
from benchmarks.stage_response import high_both_progenitor as H
p0, l0 = H.params(), H.lig()
base = H.homogeneous_point(p0, l0, 0., np.r_[.96, 1.50, 3., .5, .0585])
print('published A=0:', base['state'].round(4).tolist(), 'F', round(base['F'], 5), 'hom', round(base['homogeneous_max_real'], 4), 'anti', round(base['antisymmetric_max_real'], 4), 'res', base['residual'])
B = H.published_bounds(p0)
KEYS = ['vsg1','vsg2','vsn1','vsn2','Kig','Kin2','Kin1','Kag1','Kag2','Kan','va','vin','vsfr1','vsfr2','kdfr','kdg','kdn']
LK = ['vsf','Kaf','kdf']
def modify(fac):
    p, l = dict(p0), dict(l0)
    for k, v in fac.items():
        if k in l: l[k] *= v
        else: p[k] *= v
    return p, l
def follow(fac, steps=24):
    """Continuation from the published root along log-linear factors; None if the root is lost."""
    g = np.r_[base['state'], base['F']]
    for s in np.linspace(0, 1, steps+1)[1:]:
        p, l = modify({k: v**s for k, v in fac.items()})
        hp = H.homogeneous_point(p, l, 0., g)
        z = np.r_[hp['state'], hp['F']]
        if hp['residual'] > 1e-9 or (z < 0).any() or hp['state'][3] > 1 or np.abs(z-g).max() > .35: return None
        g = z
    b = H.published_bounds(p); r = dict(state=hp['state'].tolist(), F=hp['F'], hom=hp['homogeneous_max_real'], anti=hp['antisymmetric_max_real'])
    r['coexpressing'] = bool(hp['state'][0]/b[0] >= .25 and hp['state'][1]/b[1] >= .25)
    return r
print('single-parameter sweeps: anti rate (hom) by factor; "-" root lost, * not in coexpressing band')
for k in KEYS+LK:
    row = []
    for f in (.5, .7, .85, .95, 1.05, 1.2, 1.5, 2.):
        r = follow({k: f})
        row.append(f'{f}:-' if r is None else f"{f}:{r['anti']:+.3f}({r['hom']:+.2f}){'' if r['coexpressing'] else '*'}")
    print(f'{k:6s}', ' '.join(row))
rng = np.random.default_rng([20261127, 1]); best = []
n = int(sys.argv[1]); span = 2.
allk = [k for k in KEYS if k not in ('kdg','kdn')]+LK
lost = co = pos = 0
for i in range(n):
    fac = {k: float(np.exp(rng.uniform(-np.log(span), np.log(span)))) for k in allk}
    r = follow(fac, 8)
    if r is None: lost += 1; continue
    if not r['coexpressing']: continue
    co += 1
    if r['anti'] > 0 and r['hom'] < 0:
        pos += 1; best.append((r['anti'], fac, r))
best.sort(key=lambda t: -t[0])
print('random', n, 'lost', lost, 'coexpressing', co, 'anti>0 & hom<0', pos)
for a, fac, r in best[:8]:
    ch = {k: round(v, 2) for k, v in fac.items()}
    print(round(a, 3), 'G,N', np.round(r['state'][:2], 2).tolist(), 'F', round(r['F'], 4), ch)
json.dump([dict(anti=a, factors=f, root=r) for a, f, r in best], open(sys.argv[2], 'w'), indent=1)
