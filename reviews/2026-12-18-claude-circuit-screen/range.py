"""Frozen circuit on an 8x8 periodic sheet. Each cell reads a distance-weighted average of secreted signal,
weight exp(-d/lam), d in cell diameters; no random spread in reading. One tiny fluctuation at t = 0 only
(N multiplied by 1 + U[-1e-3, 1e-3]). Secretion dose d, gain 1.15. Question: does a short signalling range
by itself give a graded dose response?"""
import sys, json, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
alpha, K, tg, tf, gain = 10., .9, .1, .1, 1.15
Nu = brentq(lambda x: alpha/(1+(x*x/(K**2*(1+x*x)))**2)-x, 1e-12, alpha); GU = Nu/(1+Nu*Nu); XM = alpha/(1+(2*K)**-4)
L = 8; n = L*L; ij = np.array([(i, j) for i in range(L) for j in range(L)], float)
dd = np.abs(ij[:, None, :]-ij[None, :, :]); dd = np.minimum(dd, L-dd); D = np.sqrt((dd**2).sum(-1))
def kernel(lam):
    if lam is None: return np.full((n, n), 1/n)
    w = np.exp(-D/lam); return w/w.sum(1, keepdims=True)
def run(lam, d, seed, T=200.):
    W = kernel(lam); rng = np.random.default_rng(seed)
    def f(t, y):
        N, G, F = y.reshape(3, n); S = gain*d*(W@F); z = S*G/K**2
        return np.r_[alpha/(1+z*z)-N, (S/(1+N*N)-G)/tg, (N-F)/tf]
    N0 = Nu*(1+rng.uniform(-1e-3, 1e-3, n)); y0 = np.r_[N0, np.full(n, GU), N0]
    s = solve_ivp(f, (0, T), y0, method='LSODA', t_eval=[T/4, T], rtol=1e-8, atol=1e-11)
    N, G, F = s.y[:, -1].reshape(3, n)
    c = np.where((N > .8*XM) & (G < GU), 1, np.where((N < .2*XM) & (G > GU), -1, 0))
    Sr = gain*d*(W@F); self_w = W[0, 0]
    return (c == -1).mean(), (c == 1).mean(), (c == 0).mean(), Sr.std()/Sr.mean(), self_w
out = {}
print('lam = signalling range in cell diameters (None = well mixed). PrE / NANOG / undecided %, and the')
print('cell-to-cell spread (CV) of the signal read at the end. 10 histories each.')
for lam in (None, 3., 1.5, 1., .75, .5, .35, .25):
    self_w = kernel(lam)[0, 0]; line = f' range {str(lam):5s} (self weight {self_w:.2f}) |'
    for d in (1., .75, .5, .25):
        a = np.array([run(lam, d, s)[:4] for s in range(10)])
        out[f'{lam}-{d}'] = a.mean(0).tolist()
        line += f' d {d:4.2f}: {100*a[:,0].mean():4.1f}/{100*a[:,1].mean():4.1f}/{100*a[:,2].mean():4.1f} cv {100*a[:,3].mean():4.1f}% |'
    print(line, flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
