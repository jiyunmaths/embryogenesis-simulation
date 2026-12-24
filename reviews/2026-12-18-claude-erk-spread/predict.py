"""Frozen circuit on the 5x5 grid with a spread in perceived signal, either fixed per cell or fluctuating
(Ornstein-Uhlenbeck, correlation time tc model units; 1 unit ~ 1.6 h). Reports PrE % at full and half dose and how
well a cell's early signal (first 1.25 units ~ 2 h) predicts its final fate (AUC, PrE vs NANOG-high), as in the
embryo data (AUC 0.54, n = 47)."""
import sys, numpy as np, screen_lib as S
def run(d, sd, tc, seed, T=60., dt=.004, gain=1.15):
    rng = np.random.default_rng(seed); n = S.n
    g = rng.normal(0, sd, n); N = np.full(n, S.Nu); G = np.full(n, S.GU); F = np.full(n, S.Nu)
    early = np.zeros(n); k_early = int(1.25/dt)
    a = np.exp(-dt/tc) if tc else 1.; b = sd*np.sqrt(1-a*a) if tc else 0.
    for k in range(int(T/dt)):
        Sg = gain*d*np.clip(1+g, .05, None)*(S.NB@F); z = Sg*G/S.K**2
        N, G, F = N+dt*(S.alpha/(1+z*z)-N), G+dt*(Sg/(1+N*N)-G)/S.tg, F+dt*(N-F)/S.tf
        if k < k_early: early += Sg
        if tc: g = a*g + b*rng.normal(size=n)
    pre = (N < .2*S.XM) & (G > S.GU); epi = (N > .8*S.XM) & (G < S.GU)
    return pre, epi, early/k_early
def auc(x, pre, epi):
    p, q = x[pre], x[epi]
    if not len(p) or not len(q): return np.nan
    return np.mean([[1. if u > v else .5 if u == v else 0. for v in q] for u in p])
print('spread SD | correlation time | PrE% full | PrE% half (kept) | AUC early signal -> fate (full dose)')
for sd in (.05, .10, .20):
    for tc in (None, 4., 1.25, .6):
        res = {d: [run(d, sd, tc, s) for s in range(12)] for d in (1., .5)}
        pf = 100*np.mean([r[0].mean() for r in res[1.]]); ph = 100*np.mean([r[0].mean() for r in res[.5]])
        # pool cells across histories, deviation of early signal from the embryo mean
        xs, P, E = [], [], []
        for pre, epi, e in res[1.]: xs.append(e/e.mean()-1); P.append(pre); E.append(epi)
        A = auc(np.concatenate(xs), np.concatenate(P), np.concatenate(E))
        print(f'  {sd:4.2f}    | {"fixed" if tc is None else f"{tc:4.2f} units":10s} | {pf:6.1f} | {ph:5.1f} ({ph/pf:.2f}) | {A:.2f}', flush=True)
