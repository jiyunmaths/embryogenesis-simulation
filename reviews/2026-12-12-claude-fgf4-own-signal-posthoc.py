"""POST HOC analysis of fgf4-own-signal-v1 (not registered; nothing here is scored).

Sections 1-4 were written while the runs were going, before any outcome was read.  Anything added after the outcomes
is marked as such below.

1. The split at the level of the reading: per cell at t = 8, the effective level (sensed + added) relative to the
   control's, and whether the own-read-only and field-only deviations add up to the full arm's (before labels part).
2. What the changed cells actually read: for every changed cell, the lineage mean over 4.5 < t <= 10 of its effective
   level relative to the control's, and the share of changed cells whose direction follows its sign (more read ->
   towards GATA6).  This is the mechanistic version of the exposure sign rule.
3. The blind arm: labelling time, first parting from the control, and the effective level at t = 8 by the cell's
   control label.
4. Shape couplings: cavity water at the end, inner cells at 64 cells, against the control.
"""
import json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = B / 'fgf4-own-signal-v1'
SEEDS = (1311, 1312, 1313, 1314, 1315)
PLACE = ('icm', 'mirror', 'rand1', 'rand2')
FULL = dict(icm='rad_icmsrc', mirror='rad_mirror', rand1='rad_rand1', rand2='rad_rand2')
T_C, T_W, T64, END = 4.5, 10., 18.625, 34.5


def load(arm, seed):
    p = OUT / 'runs' / f'{arm}-supply-{seed}.json'
    return json.loads(p.read_text()) if p.exists() else None


def snap(rows, t):
    return next((x for x in rows if abs(x['t'] - t) < 1e-9), None)


def eff(st):
    return np.array(st['sensed'], float) + np.array(st['added'], float)


def rel_eff(run, ctrl, t):
    a, c = snap(run['step_cells'], t), snap(ctrl['step_cells'], t)
    if a is None or c is None or a['addresses'] != c['addresses']:
        return None, None
    return a['addresses'], eff(a) / eff(c) - 1.


def lineage_rel(run, ctrl, address):
    vals = []
    for a, c in zip(run['step_cells'], ctrl['step_cells']):
        if T_C < a['t'] <= T_W + 1e-9 and a['addresses'] == c['addresses']:
            i = next(j for j, b in enumerate(a['addresses']) if address.startswith(b))
            vals.append(eff(a)[i] / eff(c)[i] - 1.)
    return float(np.mean(vals)) if vals else None


def moves(run, ctrl, t=T64):
    x, y = snap(ctrl['layer_cells'], t), snap(run['layer_cells'], t)
    if x['addresses'] != y['addresses']:
        return None
    return [(addr, 1 if q < p else -1) for addr, p, q in zip(x['addresses'], x['labels'], y['labels']) if p != q]


def t90(r):
    for h in r['history']:
        n, g, u = h['counts']
        if n + g >= .9 * (n + g + u):
            return h['t']
    return float('inf')


def section1():
    print('1. Effective level at t = 8 relative to the control (rms over cells), and the split')
    for p in PLACE:
        arms = (FULL[p], f'rad_{p}_self', f'rad_{p}_field')
        for k in SEEDS:
            ctrl, runs = load('rad_all', k), [load(a, k) for a in arms]
            if ctrl is None or any(r is None for r in runs):
                continue
            devs = [rel_eff(r, ctrl, 8.)[1] for r in runs]
            if any(d is None for d in devs):
                print(f'   {p} {k}: unaligned')
                continue
            f, s, fi = devs
            resid = float(np.sqrt(np.mean((s + fi - f)**2)) / max(np.sqrt(np.mean(f**2)), 1e-300))
            print(f'   {p:6s} {k}: rms full {np.sqrt(np.mean(f**2)):.4f} self {np.sqrt(np.mean(s**2)):.4f} field {np.sqrt(np.mean(fi**2)):.4f};'
                  f' corr(self, full) {np.corrcoef(s, f)[0, 1]:.3f}, corr(field, full) {np.corrcoef(fi, f)[0, 1]:.3f},'
                  f' corr(self, field) {np.corrcoef(s, fi)[0, 1]:.3f}; |self + field - full| / |full| {resid:.3f}')


def section2():
    print('\n2. What changed cells read: lineage mean effective level relative to control over 4.5 < t <= 10')
    pooled = {}
    for a in [x for p in PLACE for x in (FULL[p], f'rad_{p}_self', f'rad_{p}_field')] + ['rad_blind']:
        g, n, follow, total = [], [], 0, 0
        for k in SEEDS:
            ctrl, run = load('rad_all', k), load(a, k)
            if ctrl is None or run is None:
                continue
            for addr, d in moves(run, ctrl) or []:
                x = lineage_rel(run, ctrl, addr)
                if x is None:
                    continue
                (g if d == 1 else n).append(x)
                total += 1
                follow += (d == 1 and x > 0) or (d == -1 and x < 0)
        pooled[a] = (follow, total)
        fmt = lambda v: f'{np.mean(v):+.4f} (n {len(v)})' if v else 'none'
        print(f'   {a:17s} towards GATA6 {fmt(g)}; towards NANOG {fmt(n)}; read-sign rule {follow} of {total}')
    return pooled


def section3():
    print('\n3. Blind arm')
    for k in SEEDS:
        ctrl, run = load('rad_all', k), load('rad_blind', k)
        if ctrl is None or run is None:
            continue
        part = next((a['t'] for a, b in zip(ctrl['history'], run['history']) if a['counts'] != b['counts']), None)
        addrs, d = rel_eff(run, ctrl, 8.)
        c = snap(ctrl['step_cells'], 8.)
        lab = np.array(list(c['labels']))
        by = {x: (float(np.mean(d[lab == x])) if np.any(lab == x) else None) for x in 'NG.'}
        print(f'   {k}: t90 control {t90(ctrl)} blind {t90(run)}; counts part at {part};'
              f' effective level at t 8 vs control by control label N/G/unlabelled',
              {x: None if v is None else round(v, 4) for x, v in by.items()})


def section4():
    print('\n4. Shape couplings: end water (pL) and inner cells at 64 cells')
    for a in ['rad_all', 'rad_blind'] + [x for p in PLACE for x in (FULL[p], f'rad_{p}_self', f'rad_{p}_field')]:
        rows = []
        for k in SEEDS:
            r = load(a, k)
            if r is None:
                rows.append(None)
                continue
            w = next(h['water_pl'] for h in r['history'] if abs(h['t'] - END) < 1e-9)
            inner = sum(snap(r['layer_cells'], T64)['inner'])
            rows.append((round(w, 1), inner))
        print(f'   {a:17s}', rows)


# ----------------------------------------------------------------------------- ADDED AFTER THE OUTCOMES WERE READ
def section5():
    """Added after outcomes.  (a) The blind arm's moves by lineage: labels of every 8-cell blastomere's 8 descendants
    at 64 cells, control versus blind.  (b) Where the reversed arm's 1312 replay differs from the controls study's."""
    print('\n5a. (after outcomes) Labels at 64 cells by 8-cell blastomere (N/G/unlabelled), control -> blind')
    for k in SEEDS:
        ctrl, run = load('rad_all', k), load('rad_blind', k)
        x, y = snap(ctrl['layer_cells'], T64), snap(run['layer_cells'], T64)
        rows = []
        for pre in sorted({a[:3] for a in x['addresses']}):
            idx = [i for i, a in enumerate(x['addresses']) if a.startswith(pre)]
            tag = lambda c: ''.join('N' if c['labels'][i] == 1 else ('G' if c['labels'][i] == -1 else '.') for i in idx)
            rows.append(f'{pre}:{tag(x)}' + ('' if tag(x) == tag(y) else f'->{tag(y)}'))
        print(f'   {k}:', ' '.join(rows))
    print('\n5b. (after outcomes) The reversed arm, history 1312, against the controls study')
    new = load('rad_mirror', 1312)
    old = json.loads((B / 'fgf4-location-controls-v1/runs/rad_mirror-supply-1312.json').read_text())
    for a, b in zip(new['history'], old['history']):
        if a['counts'] != b['counts']:
            print('   first label-count difference at t', a['t'], 'new', a['counts'], 'old', b['counts'])
            break
    diff = [(a['t'], a['counts'], b['counts']) for a, b in zip(new['history'], old['history']) if a['counts'] != b['counts']]
    print('   steps with different counts:', len(diff), 'last at t', diff[-1][0] if diff else None)
    for t in (9.125, 12.125, 18.625, 28.125, 34.5):
        x, y = snap(new['layer_cells'], t), snap(old['layer_cells'], t)
        print(f'   labels at t {t}:', 'same' if x['labels'] == y['labels'] else f"{sum(p != q for p, q in zip(x['labels'], y['labels']))} differ")
    lay = [(a['t']) for a, b in zip(new['layer_steps'], old['layer_steps']) if a['inner'] != b['inner'] or a['cls'] != b['cls']]
    print('   steps with different inner flags or classes:', len(lay))


if __name__ == '__main__':
    section1()
    section2()
    section3()
    section4()
    section5()
