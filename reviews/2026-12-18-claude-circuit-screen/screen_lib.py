"""Desk screen: graded vs cliff dose response, Bessonnard 2014 circuit vs the frozen circuit, same 5x5 grid."""
import sys, json, numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, '/tmp/claude-1000/s/496707558058/scratchpad/screen')
import bess
from bess import P, NB, n, classify
SEEDS = range(20)

def bess_run(p, seed, T=100., fs0=.07, gamma=.1, pulse=None):
    rng = np.random.default_rng(seed); g0 = rng.uniform(-gamma, gamma, n)
    f = (lambda t, y: bess.rhs(t, y, p, g0)) if pulse is None else (lambda t, y: bess.rhs(t, y, p, g0 if t < pulse else 0*g0))
    y0 = np.r_[np.zeros(n), np.zeros(n), np.full(n, 2.8), np.full(n, .25), np.full(n, fs0)]
    ts = np.linspace(0, T, 401)
    s = solve_ivp(f, (0, T), y0, method='LSODA', t_eval=ts, rtol=1e-7, atol=1e-10)
    return s.t, s.y.reshape(5, n, -1)

def bess_read(p, **kw):
    rows = []
    for sd in SEEDS:
        t, y = bess_run(p, sd, **kw); G, N = y[0], y[1]
        c = classify(G, N)                      # class at every saved time
        i30 = np.searchsorted(t, 30.); i10 = np.searchsorted(t, 10.)
        pre_t = [t[np.argmax(c[k] == -1)] for k in range(n) if c[k, -1] == -1]
        rows.append(dict(pre30=(c[:, i30] == -1).mean(), epi30=(c[:, i30] == 1).mean(),
                         pre=(c[:, -1] == -1).mean(), epi=(c[:, -1] == 1).mean(), icm=(c[:, -1] == 0).mean(),
                         icm10=(c[:, i10] == 0).mean(), both10=((G[:, i10] > .3) & (N[:, i10] > .3)).mean(),
                         tpre=float(np.median(pre_t)) if pre_t else None))
    out = {k: float(np.mean([r[k] for r in rows if r[k] is not None])) if any(r[k] is not None for r in rows) else None for k in rows[0]}
    out['pre_sd'] = float(np.std([r['pre'] for r in rows])); return out

# frozen circuit (embryo/regulation.py), same grid and same gamma, secretion dose d, start at uniform state
alpha, K, tg, tf = 10., .9, .1, .1
Nu = 4.2250; XM = alpha/(1+(2*K)**-4)
from scipy.optimize import brentq
Nu = brentq(lambda x: alpha/(1+(x*x/(K**2*(1+x*x)))**2)-x, 1e-12, alpha); GU = Nu/(1+Nu*Nu)
def ours_run(d, gdose, seed, T=100., gamma=.1, gain=1.):
    rng = np.random.default_rng(seed); g0 = rng.uniform(-gamma, gamma, n)
    def f(t, y):
        N, G, F = y.reshape(3, n); S = gain*d*(1+g0)*(NB@F); z = S*G/K**2
        return np.r_[alpha/(1+z*z)-N, (gdose*S/(1+N*N)-G)/tg, (N-F)/tf]
    y0 = np.r_[np.full(n, Nu), np.full(n, GU), np.full(n, Nu)]
    s = solve_ivp(f, (0, T), y0, method='LSODA', t_eval=[T], rtol=1e-8, atol=1e-11)
    N, G, F = s.y[:, -1].reshape(3, n)
    c = np.where((N > .8*XM) & (G < GU), 1, np.where((N < .2*XM) & (G > GU), -1, 0))
    return (c == -1).mean(), (c == 1).mean(), (c == 0).mean()
def ours_read(d, gdose, **kw):
    a = np.array([ours_run(d, gdose, s, **kw) for s in SEEDS]); return dict(pre=a[:, 0].mean(), epi=a[:, 1].mean(), und=a[:, 2].mean(), pre_sd=a[:, 0].std())

