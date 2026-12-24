"""Part 2b: the Bessonnard / De Mot circuit on the same grid with the same noise (registered items Q4, Q5).
bess.py is imported unchanged from reviews/2026-12-18-claude-circuit-screen/.  Dose scales the perceived Fgf4,
the noise multiplies it per cell, exactly as for the frozen circuit.  Classes: Tosenberger 2017's 10x rule.
Correlation time 3.9 as registered; this circuit's own time constants are about 10x slower, which is noted in
the result.  Usage: python3 -I bgrid.py"""
import sys, json, numpy as np
sys.path.insert(0, '/home/sji/Documents/Programming/Python/embryogenesis-simulation/reviews/2026-12-18-claude-circuit-screen')
import bess
from bess import P, NB, n

SD, TAU, FLOOR, DT, T = .17, 3.9, .05, .005, 100.
SEEDS = range(20)

def run(gain, dose, kind, seed):
    rng = np.random.default_rng(seed)
    G = np.zeros(n); N = np.zeros(n); FR = np.full(n, 2.8); E = np.full(n, .25); Fs = np.full(n, .07)
    sp = rng.normal(0., SD, n)
    a = np.exp(-DT / TAU); b = SD * np.sqrt(1. - a * a)
    p = P; h = lambda x, Kk, mm: x**mm / (Kk**mm + x**mm)
    ts, unres, pre, early = [], [], [], []
    for s in range(int(T / DT)):
        t = s * DT
        if kind == 'ou':
            sp = a * sp + b * rng.normal(0., 1., n)
        Fp = gain * dose * np.maximum(1. + sp, FLOOR) * (NB @ Fs)
        dG = (p['vsg1'] * h(E, p['Kag1'], p['r']) + p['vsg2'] * h(G, p['Kag2'], p['s'])) * (1 - h(N, p['Kig'], p['q'])) - p['kdg'] * G
        dN = (p['vsn1'] * (1 - h(E, p['Kin1'], p['u'])) + p['vsn2'] * h(N, p['Kan'], p['v'])) * (1 - h(G, p['Kin2'], p['w'])) - p['kdn'] * N
        dFR = p['vsfr1'] * (1 - h(N, p['Kifr'], p['x'])) + p['vsfr2'] * h(G, p['Kafr'], p['y']) - p['kdfr'] * FR
        dE = p['va'] * FR * Fp / (p['Kd'] + Fp) * (1 - E) / (p['Ka'] + 1 - E) - p['vi'] * E / (p['Ki'] + E)
        dFs = p['vsf'] * h(N, p['Kaf'], p['z']) - p['kdf'] * Fs + p['vex']
        G, N, FR, E, Fs = G + DT * dG, N + DT * dN, FR + DT * dFR, E + DT * dE, Fs + DT * dFs
        if t < 20.:
            early.append(sp.copy())
        if s % 400 == 0:
            lab = np.where(N >= 10 * G, 1, np.where(G >= 10 * N, -1, 0))
            ts.append(t); unres.append((lab == 0).mean()); pre.append((lab == -1).mean())
    lab = np.where(N >= 10 * G, 1, np.where(G >= 10 * N, -1, 0))
    return np.array(ts), np.array(unres), np.array(pre), np.mean(early, 0), lab

def auc(pairs):
    p = [v for l, v in pairs if l == -1]; e = [v for l, v in pairs if l == 1]
    return None if not p or not e else sum(1. if x > y else .5 if x == y else 0. for x in p for y in e) / (len(p) * len(e))

def read(gain, dose, kind):
    U = PR = None; pairs = []
    for sd in SEEDS:
        ts, u, pe, ev, lab = run(gain, dose, kind, sd)
        U = u if U is None else U + u; PR = pe if PR is None else PR + pe
        pairs += list(zip(lab.tolist(), ev.tolist()))
    k = len(SEEDS); step = ts[1] - ts[0]
    return dict(pre_end=float(PR[-1] / k), unres_max=float((U / k).max()), unres_end=float(U[-1] / k),
                stage=float(sum(1 for x in U / k if x >= .5) * step), auc=auc(pairs), frac=float(sum(1 for x in U / k if x >= .5) * step / T))

out = {}
print('Part 2b.  Bessonnard / De Mot on the same grid, 20 seeds, SD 0.17, T = 100 (the published horizon).')
print('"stage" is in this circuit\'s own time units; its fraction of the run is given too.\n')
for kind in ('ou', 'fixed'):
    print(f"--- {kind} noise")
    print(f"   {'gain':>6s} {'wild PrE':>9s} {'half PrE':>9s} {'kept':>6s} {'null PrE':>9s} {'stage':>7s} {'frac':>6s}"
          f" {'unres max':>10s} {'unres end':>10s} {'AUC':>6s}")
    for gain in (1., 1.15, 1.5):
        w = read(gain, 1., kind); h = read(gain, .5, kind); z = read(gain, 0., kind)
        kept = h['pre_end'] / w['pre_end'] if w['pre_end'] > 0 else float('nan')
        out[f'B|{kind}|{gain}'] = dict(wild=w, half=h, null=z, kept=kept)
        print(f"   {gain:6.2f} {w['pre_end']:9.3f} {h['pre_end']:9.3f} {kept:6.2f} {z['pre_end']:9.3f}"
              f" {w['stage']:7.1f} {w['frac']:6.2f} {w['unres_max']:10.2f} {w['unres_end']:10.2f}"
              f" {('%.3f' % w['auc']) if w['auc'] is not None else '   -  ':>6s}")
    print()
json.dump(out, open('bgrid.json', 'w'))
