"""Independent scorer for coloured-formation-v1, written before any registered outcome.

Recomputes the fine-level end readouts (S, both, N share) from the saved cases with its own code, its own kappa-hat interpolation and its own items.
Lines, forecasts, grids and kappa_lin are typed from docs/coloured_formation_protocol_DRAFT.md, not imported from the runner.
Compares its items with the runner's result.json and reports agreement and the Brier score.

Usage: PYTHONPATH=. python archive/study-launches/2026-11-26-coloured-formation/design/score_coloured_formation.py <output>
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

FORECAST = dict(F1=.80, F2=.70, F3=.45, F4=.35, F5=.70, F6=.50, F7=.55, F8=.75, F9=.50, F10=.55)
KIN = ('none', 'kin2x0.5', 'vsn1x2')
WHITE = (12.5, 25, 50, 100, 200, 400)
COL = (25, 50, 100, 200, 400)
TAU = 4.72/2.1
TAU_ARM = (1.0, 5.0)
KLIN = {'none': 2.704, 'kin2x0.5': 1.562, 'vsn1x2': 2.924}   # draft table, three decimals
SUMMARY = (100, 200, 400)
VECTORS, REPS, CELLS = 6, 8, 16


def name(k, o, cv, noise, tau=None):
    o = f'{o:g}'
    return f'{k}-O{o}-CV{cv:.2f}-white' if noise == 'white' else f'{k}-O{o}-CV{cv:.2f}-coloured-tau{tau:.3f}'


def icc(end):
    """Two-way (cells x replicates) ICC of N and G indicators pooled over vectors; error SS by subtraction."""
    E = np.asarray(end).reshape(VECTORS, REPS, CELLS); msb_n = mse_n = 0.; ssb = sse = 0.
    for v in range(VECTORS):
        for k in (0, 1):
            y = (E[v] == k).astype(float); g = y.mean()
            tot = ((y-g)**2).sum(); cells = REPS*((y.mean(0)-g)**2).sum(); reps = CELLS*((y.mean(1)-g)**2).sum()
            ssb += cells; sse += tot-cells-reps; msb_n += CELLS-1; mse_n += (CELLS-1)*(REPS-1)
    msb, mse = ssb/msb_n, sse/mse_n; den = msb+(REPS-1)*mse
    return (msb-mse)/den if den > 1e-12 else None


def both(end):
    E = np.asarray(end); return float(np.mean([(e == 0).sum() >= 2 and (e == 1).sum() >= 2 for e in E]))


def kappa_hat(oc, yc, lad):
    """Smallest white Omega reaching yc on a monotone ladder (log-linear between neighbours); None when undefined or censored."""
    om = sorted(lad); y = [lad[o] for o in om]
    if yc is None or any(v is None for v in y) or len(set(y)) < 2:
        return None
    if not (all(a <= b for a, b in zip(y, y[1:])) or all(a >= b for a, b in zip(y, y[1:]))):
        return None
    if yc < min(y) or yc > max(y) or (yc == min(y) and y.count(min(y)) > 1) or (yc == max(y) and y.count(max(y)) > 1):
        return None
    sols = []
    for i in range(len(om)-1):
        if y[i] != y[i+1] and min(y[i], y[i+1]) <= yc <= max(y[i], y[i+1]):
            f = (yc-y[i])/(y[i+1]-y[i]); sols.append(math.exp((1-f)*math.log(om[i])+f*math.log(om[i+1])))
    return oc/min(sols) if sols else None


def gmean(xs, need):
    xs = [x for x in xs if x is not None]
    return math.exp(np.mean(np.log(xs))) if len(xs) >= need else None


def items_from(Sw, Sc, Bw, Bc):
    """Items from readout functions: Sw(k, Omega) and Sc(k, Omega, tau) at CV 0.10; Bw(Omega) = none, CV 0, white 'both'; Bc(k, Omega, CV) coloured 'both'."""
    kS = {}
    for k in KIN:
        lad = {o: Sw(k, o) for o in WHITE}; kS[k] = gmean([kappa_hat(o, Sc(k, o), lad) for o in SUMMARY], 2)
    ladb = {o: Bw(o) for o in WHITE}
    kB = gmean([kappa_hat(o, Bc('none', o, 0.), ladb) for o in SUMMARY], 1)
    lad = {o: Sw('none', o) for o in WHITE}; kt = [kappa_hat(200, Sc('none', 200, t), lad) for t in (TAU_ARM[0], TAU, TAU_ARM[1])]
    lower = lambda a, b: a is not None and b is not None and a < b
    it = dict(
        F1=sum(all(lower(Sc(k, o), Sw(k, o)) for o in SUMMARY) for k in KIN) >= 2,
        F2=sum(kS[k] is not None and 1.5 <= kS[k] <= 8. for k in KIN) >= 2,
        F3=sum(kS[k] is not None and KLIN[k]/1.5 <= kS[k] <= KLIN[k]*1.5 for k in KIN) >= 2,
        F4=None not in kS.values() and kS['kin2x0.5'] < min(kS['none'], kS['vsn1x2']),
        F5=Bc('none', 100, 0.) >= .75, F6=Bc('none', 400, 0.) >= .25,
        F7=kS['none'] is not None and kB is not None and .5 <= kS['none']/kB <= 2.,
        F8=min(Bc(k, o, .10) for k in KIN for o in (25, 50)) >= .75,
        F9=all(all(lower(Sc(k, a), Sc(k, b)) for a, b in zip(COL, COL[1:])) for k in KIN),
        F10=None not in kt and kt[0] < kt[1] < kt[2])
    return {k: bool(v) for k, v in it.items()}, kS, kB, kt


def score(out):
    out = Path(out); res = json.loads((out/'result.json').read_text())
    if not res.get('qualified'):
        return dict(qualified=False, items=None, runner_items=res.get('items'), agree=None, brier=None)
    q = {}
    def get(n):
        if n not in q:
            with np.load(out/'cases'/f'{n}.npz') as f:
                e = f['cls'][0][-1]
            q[n] = dict(S=icc(e), both=both(e), n_share=float((e == 0).mean()))
        return q[n]
    Sw = lambda k, o: get(name(k, o, .10, 'white'))['S']
    Sc = lambda k, o, tau=TAU: get(name(k, o, .10, 'coloured', tau))['S']
    Bw = lambda o: get(name('none', o, 0., 'white'))['both']
    Bc = lambda k, o, cv: get(name(k, o, cv, 'coloured', TAU))['both']
    it, kS, kB, kt = items_from(Sw, Sc, Bw, Bc)
    br = float(np.mean([(FORECAST[k]-float(it[k]))**2 for k in FORECAST]))
    return dict(qualified=True, items=it, runner_items=res['items'], agree=it == res['items'], brier=br, runner_brier=res.get('brier'),
                kappa_S=kS, kappa_both=kB, kappa_tau=kt, quantities=q)


if __name__ == '__main__':
    print(json.dumps(score(sys.argv[1]), indent=1, default=str))
