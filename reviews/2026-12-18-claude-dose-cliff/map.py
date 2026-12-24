"""Dose response of the frozen circuit, from the equations only (no 3D runs).

One cell at fixed read signal S has steady state  N = g(N,S) = alpha (1+N^2)^2/((1+N^2)^2+(S/K)^4),
G = S/(1+N^2), F = N.  Shared pool with secretion dose d:  S = d * mean(F) = d * mean(N).
One cell's deviation does not move the mean in a large pool, so the population can split into two
fates only where the one-cell map at fixed S is unstable (slope > 1).
"""
import numpy as np
from scipy.optimize import brentq

alpha, K = 10., .9
g  = lambda N, S: alpha*(1+N*N)**2/((1+N*N)**2+(S/K)**4)
dg = lambda N, S, h=1e-7: (g(N+h,S)-g(N-h,S))/(2*h)
XS = np.linspace(1e-9, alpha, 4001)

def branches(S):
    f = g(XS,S) - XS; s = np.sign(f); idx = np.nonzero(s[:-1]*s[1:] < 0)[0]
    return [brentq(lambda x: g(x,S)-x, XS[i], XS[i+1]) for i in idx]

XM = alpha/(1+(2*K)**-4)
Nu = brentq(lambda x: alpha/(1+(x*x/(K**2*(1+x*x)))**2)-x, 1e-12, alpha)
print(f'label thresholds: NANOG-high N > {0.8*XM:.2f}   GATA6-high N < {0.2*XM:.2f} and G > g* = {Nu/(1+Nu*Nu):.3f}')

# the two-branch window in S, and the mixture a given dose can hold
SS = np.linspace(.05, 10., 1991); win = []
for S in SS:
    st = [r for r in branches(S) if dg(r,S) < 1]
    if len(st) >= 2 and max(st) > .8*XM and min(st) < .2*XM: win.append((S, min(st), max(st)))
print(f'two-fate window in the read signal S: {win[0][0]:.2f} to {win[-1][0]:.2f}')

print('\n dose | uniform N  G     | slope | splits | NANOG fraction of mixtures the dose can hold')
for d in (1., .9, .8, .75, .7, .6, .55, .5, .4, .25, .1):
    Nstar = brentq(lambda x: g(x, d*x)-x, 1e-12, alpha); S = d*Nstar; sl = dg(Nstar, S)
    ps = [(S0/d - lo)/(hi-lo) for S0, lo, hi in win if 0 <= (S0/d - lo)/(hi-lo) <= 1]
    rng = f'{min(ps):.2f} to {max(ps):.2f}' if ps else 'none'
    print(f' {d:4.2f} | {Nstar:8.3f} {S/(1+Nstar*Nstar):6.3f} | {sl:5.2f} | {"YES   " if sl>1 else "no    "} | {rng}')

print('\ndose at which the uniform state stops splitting:')
lo, hi = .5, 1.
for _ in range(40):
    m = (lo+hi)/2; Nm = brentq(lambda x: g(x, m*x)-x, 1e-12, alpha)
    lo, hi = (m, hi) if dg(Nm, m*Nm) <= 1 else (lo, m)
print(f'  d* = {hi:.4f}   (below this the uniform state is stable and no cell leaves it)')
