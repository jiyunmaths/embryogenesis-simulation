"""Step-size check on the case the result leans on (frozen circuit, OU noise, gain 1.15).  Same noise path at
every step size: the OU process is advanced on a fixed 0.002 grid and held between, so only the ODE step changes.
Usage: python3 -I stepcheck.py"""
import numpy as np
from scipy.optimize import brentq
A, K, TG, TF, SD, TAU, FLOOR, T = 10., .9, .1, .1, .17, 3.9, .05, 30.
L = 5; n = L * L
NB = np.zeros((n, n))
for i in range(L):
    for j in range(L):
        k = i * L + j; NB[k, k] = 1.
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            NB[k, ((i + di) % L) * L + (j + dj) % L] = 1.
NB /= 5.
x = brentq(lambda x: A / (1 + (x * x / (K**2 * (1 + x * x)))**2) - x, 1e-12, A)
Nu, Gu, xm = x, x / (1 + x * x), A / (1 + (2 * K)**-4)

def run(dt, gain, dose, seed):
    rng = np.random.default_rng(seed)
    N = np.full(n, Nu); G = np.full(n, Gu); F = np.full(n, Nu)
    base = .002; a = np.exp(-base / TAU); b = SD * np.sqrt(1. - a * a)
    sp = rng.normal(0., SD, n); nxt = 0.
    t = 0.; unres_max = 0.; stage = 0.
    while t < T - 1e-12:
        if t >= nxt - 1e-12:                       # advance the noise on the common grid
            sp = a * sp + b * rng.normal(0., 1., n); nxt += base
        S = gain * dose * np.maximum(1. + sp, FLOOR) * (NB @ F)
        z = S * G / K**2
        N = N + dt * (A / (1 + z * z) - N); G = G + dt * ((S / (1 + N * N) - G) / TG); F = F + dt * ((N - F) / TF)
        t += dt
        lab = np.where((N > .8 * xm) & (G < Gu), 1, np.where((N < .2 * xm) & (G > Gu), -1, 0))
        u = (lab == 0).mean(); unres_max = max(unres_max, u); stage += dt * (u >= .5)
    lab = np.where((N > .8 * xm) & (G < Gu), 1, np.where((N < .2 * xm) & (G > Gu), -1, 0))
    return (lab == -1).mean(), stage, unres_max

print('frozen circuit, OU noise, gain 1.15, 20 seeds, same noise path at every step size\n')
print(f"{'dt':>8s} {'wild PrE':>9s} {'half PrE':>9s} {'kept':>6s} {'stage':>7s}")
for dt in (.004, .002, .001, .0005):
    w = np.array([run(dt, 1.15, 1., s) for s in range(20)])
    h = np.array([run(dt, 1.15, .5, s) for s in range(20)])
    print(f"{dt:8.4f} {w[:,0].mean():9.3f} {h[:,0].mean():9.3f} {h[:,0].mean()/w[:,0].mean():6.2f} {w[:,1].mean():7.2f}")
