"""Part 2: the grid test.  5x5 periodic sheet, 20 seeds, per-cell multiplier on the read gain, two noise kinds at
the measured SD 0.17 (fixed per cell, and OU with correlation time 3.9 as in erk-spread-v1).  Frozen circuit and
the soft variant.  Measures the progenitor (coexpressing) stage, the wild-type split, the half-dose response and
the signal-to-fate AUC, against the five embryo criteria of prediction.md.  Usage: python3 -I grid.py"""
import json, numpy as np

A, K, TG, TF = 10., .9, .1, .1
L = 5; n = L * L
NB = np.zeros((n, n))
for i in range(L):
    for j in range(L):
        k = i * L + j; NB[k, k] = 1.
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            NB[k, ((i + di) % L) * L + (j + dj) % L] = 1.
NB /= 5.
from scipy.optimize import brentq
def consts(m):
    x = brentq(lambda x: A / (1 + (x * x / (K**2 * (1 + x**m)))**m) - x, 1e-12, A)
    return x, x / (1 + x**m), A / (1 + (2 * K)**-4)          # N_u, G_u(=gstar), xm
SD, TAU, FLOOR, DT, T = .17, 3.9, .05, .002, 30.
SEEDS = range(20)

def run(m, gain, dose, kind, seed):
    """Returns (times, unresolved fraction, progenitor fraction, PrE fraction, per-cell early noise, end label)."""
    Nu, Gu, xm = consts(m)
    rng = np.random.default_rng(seed)
    N = np.full(n, Nu); G = np.full(n, Gu); F = np.full(n, Nu)
    sp = rng.normal(0., SD, n)
    a = np.exp(-DT / TAU); b = SD * np.sqrt(1. - a * a)
    ts, unres, prog, pre, early = [], [], [], [], []
    steps = int(T / DT)
    for s in range(steps):
        t = s * DT
        if kind == 'ou':
            sp = a * sp + b * rng.normal(0., 1., n)
        mult = np.maximum(1. + sp, FLOOR)
        S = gain * mult * dose * (NB @ F)
        z = S * G / K**2
        N = N + DT * (A / (1 + z**m) - N)
        G = G + DT * ((S / (1 + N**m) - G) / TG)
        F = F + DT * ((N - F) / TF)
        if t < 6.:
            early.append(sp.copy())
        if s % 250 == 0:
            lab = np.where((N > .8 * xm) & (G < Gu), 1, np.where((N < .2 * xm) & (G > Gu), -1, 0))
            ts.append(t); unres.append((lab == 0).mean()); pre.append((lab == -1).mean())
            prog.append((((N >= .2 * xm) & (N <= .8 * xm) & (G >= .5 * Gu))).mean())
    lab = np.where((N > .8 * xm) & (G < Gu), 1, np.where((N < .2 * xm) & (G > Gu), -1, 0))
    return np.array(ts), np.array(unres), np.array(prog), np.array(pre), np.mean(early, 0), lab

def auc(pairs):
    p = [v for l, v in pairs if l == -1]; e = [v for l, v in pairs if l == 1]
    if not p or not e:
        return None
    return sum(1. if x > y else .5 if x == y else 0. for x in p for y in e) / (len(p) * len(e))

def read(m, gain, dose, kind):
    U = P = PR = None; pairs = []
    for sd in SEEDS:
        ts, u, pr, pe, ev, lab = run(m, gain, dose, kind, sd)
        U = u if U is None else U + u; P = pr if P is None else P + pr; PR = pe if PR is None else PR + pe
        pairs += list(zip(lab.tolist(), ev.tolist()))
    k = len(SEEDS)
    return dict(t=ts.tolist(), unres=(U / k).tolist(), prog=(P / k).tolist(), pre=(PR / k).tolist(),
                pre_end=float(PR[-1] / k), unres_max=float((U / k).max()), unres_end=float(U[-1] / k),
                prog_max=float((P / k).max()),
                stage=float(sum(1 for x in U / k if x >= .5) * (ts[1] - ts[0])), auc=auc(pairs))

out = {}
print('Part 2.  Grid, 20 seeds, SD 0.17.  "stage" = time (units) with at least half the cells unresolved;')
print('the embryo keeps its double-positive stage about 15 units.\n')
for m, tag in ((2, 'A frozen'), (1, 'C soft')):
    for kind in ('ou', 'fixed'):
        print(f"--- circuit {tag}, {kind} noise")
        print(f"   {'gain':>6s} {'wild PrE':>9s} {'half PrE':>9s} {'kept':>6s} {'null PrE':>9s} {'stage':>7s}"
              f" {'unres max':>10s} {'unres end':>10s} {'AUC':>6s}")
        for gain in (.7, .75, .8, .9, 1., 1.15, 1.3, 1.5):
            w = read(m, gain, 1., kind); h = read(m, gain, .5, kind); z = read(m, gain, 0., kind)
            kept = h['pre_end'] / w['pre_end'] if w['pre_end'] > 0 else float('nan')
            out[f'{tag}|{kind}|{gain}'] = dict(wild=w, half=h, null=z, kept=kept)
            print(f"   {gain:6.2f} {w['pre_end']:9.3f} {h['pre_end']:9.3f} {kept:6.2f} {z['pre_end']:9.3f}"
                  f" {w['stage']:7.1f} {w['unres_max']:10.2f} {w['unres_end']:10.2f}"
                  f" {('%.3f' % w['auc']) if w['auc'] is not None else '   -  ':>6s}")
        print()
json.dump(out, open('grid.json', 'w'))
