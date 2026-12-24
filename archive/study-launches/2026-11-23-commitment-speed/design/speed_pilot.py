"""Design-stage pilot (seeds [20261127, 2, h], never for a registered run): D, lineages and end classes after abrupt
release for gain heterogeneity (deterministic), and for unstable parameter candidates with 5% state spread."""
import json, sys
import numpy as np
from scipy.integrate import solve_ivp
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import overlap_timescale_check as T
HS, TEND = 8, 400
def run(p, l, start, F, gains, x0mult):
    N = 16; x0 = np.tile(start, (N, 1))*x0mult; x0[:, 3] = np.clip(x0[:, 3], 0, .999)
    def rhs(t, y):
        dx, dF, _ = H.drift(p, l, y[:64].reshape(N, 4), y[64], np.zeros(N), gains)
        return np.r_[dx.ravel(), dF]
    s = solve_ivp(rhs, (0, TEND), np.r_[x0.ravel(), F], method='LSODA', t_eval=np.arange(0, TEND+.1, .25), rtol=1e-8, atol=1e-10)
    return s.y[:64].T.reshape(-1, N, 4), s.y[64] 
def summary(name, p, l, start, F, cv, spread):
    fr, ends = [], []
    for h in range(HS):
        rng = np.random.default_rng([20261127, 2, h])
        g = H.X.lognormal(rng, cv, 16) if cv else np.ones(16)
        m = np.exp(spread*rng.standard_normal((16, 4))) if spread else np.ones((16, 4))
        X, _ = run(p, l, start, F, g, m); c = H.activity_bands(X[:, :, 0], X[:, :, 1], H.published_bounds(p)); hb = (X[:,:,0] >= .8*1.9252) & (X[:,:,1] >= .8*1.8436)
        co = (c == 2) | (hb if p is p0 else False); fr.append(co.mean(1)); ends.append([int((c[-1] == k).sum()) for k in range(4)])
    s = np.mean(fr, 0); i, j = np.flatnonzero(s <= .77+1e-12), np.flatnonzero(s <= .10+1e-12)
    d = .25*(j[0]-i[0]) if i.size and j.size else None
    e = np.array(ends); both = int(((e[:, 0] > 0) & (e[:, 1] > 0)).sum())
    print(f'{name:34s} t(77%)={.25*i[0] if i.size else None} t(10%)={.25*j[0] if j.size else None} D={d} end coexpr={s[-1]:.2f} both lineages {both}/{HS} mean end N,G,C,O {e.mean(0).round(1).tolist()}', flush=True)
p0, l0 = H.params(), H.lig()
hb = H.homogeneous_point(p0, l0, 1.)
co = H.homogeneous_point(p0, l0, 0., np.r_[.96, 1.50, 3., .5, .0585])
for cv in (.1, .2, .3, .5):
    summary(f'HB start, abrupt, gain CV {cv}', p0, l0, hb['state'], hb['F'], cv, 0)
for cv in (.1, .3, .5):
    summary(f'coactive start, gain CV {cv}', p0, l0, co['state'], co['F'], cv, 0)
summary('coactive start, 5% state spread', p0, l0, co['state'], co['F'], 0, .05)
cand = json.load(open(sys.argv[1]))[:6]
def mod(f):
    p, l = dict(p0), dict(l0)
    for k, v in f.items():
        if k in l: l[k] *= v
        else: p[k] *= v
    return p, l
tests = [(f"candidate {i} anti {c['anti']:.2f}", c['factors']) for i, c in enumerate(cand)]+[('vsn1 x2', {'vsn1': 2.}), ('Kan x2', {'Kan': 2.}), ('Kin2 x0.5', {'Kin2': .5}), ('Kin2 x0.7', {'Kin2': .7})]
for nm, f in tests:
    p, l = mod(f); g = np.r_[co['state'], co['F']]
    for s in np.linspace(0, 1, 25)[1:]:
        pp, ll = mod({k: v**s for k, v in f.items()}); h = H.homogeneous_point(pp, ll, 0., g); g = np.r_[h['state'], h['F']]
    summary(nm+', 5% spread', p, l, h['state'], h['F'], 0, .05)
    summary(nm+', gain CV 0.1', p, l, h['state'], h['F'], .1, 0)
