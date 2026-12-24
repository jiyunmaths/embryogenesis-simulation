#!/usr/bin/env python3
"""Independent verifier for gene-rate-scale-v1.

Recomputes every reading and every forecast outcome from the saved rows and the
registration, without using the runner's own readings or scoring.  Run:

    PYTHONPATH=. python reviews/2026-12-19-claude-gene-rate-scale-verify.py
"""
import json, sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/gene-rate-scale-v1')
ARCHIVED_BASE = (11.6, 15.1)        # frozen-control settling range quoted in docs/fate_timing_screen_assessment.md


def icm(w):
    return np.array([c == 'I' for c in w['cls']])


def half_time(r, sign, min_cells=3):
    last = r['rows'][-1]
    m = icm(last)
    final = int((np.array(last['labels'])[m] == sign).sum())
    if final < min_cells or not m.sum():
        return None
    goal = .5*final/m.sum()
    for w in r['rows']:
        if w['n'] >= 32:
            k = icm(w)
            if k.sum() and (np.array(w['labels'])[k] == sign).mean() >= goal:
                return float(w['t'])
    return None


def settle(r):
    a, b = half_time(r, 1), half_time(r, -1)
    return None if a is None or b is None else max(a, b)


def shares64(r):
    for w in reversed(r['rows']):
        if 64 <= w['n'] <= 89:
            m = icm(w)
            if not m.sum():
                return None
            lab = np.array(w['labels'])[m]
            return tuple(100.*float((lab == s).mean()) for s in (1, -1, 0))
    return None


def cavity_cos(w):
    out, ctr, cav = (np.array(w[k], float) for k in ('out_um2', 'ctr', 'cav'))
    inside = out < 10.
    axis = cav/max(np.linalg.norm(cav), 1e-9)
    mass = ctr[inside].mean(0) if inside.any() else np.zeros(3)
    return float(mass @ axis/max(np.linalg.norm(mass), 1e-9))


def labels_icm(r):
    w = r['rows'][-1]
    m = icm(w)
    return {a: int(l) for a, l, keep in zip(w['addresses'], w['labels'], m) if keep}


def main():
    reg = json.loads((OUT/'registration.json').read_text())
    seeds, factor = reg['seeds'], reg['factor']
    runs, missing = {}, []
    for arm in reg['arms']:
        for s in seeds:
            p = OUT/'runs'/f'{arm}-{s}.json'
            if p.exists():
                runs[(arm, s)] = json.loads(p.read_text())
            else:
                missing.append(f'{arm}-{s}')

    print(f'registration {reg["registered"]}  factor {factor}')
    print(f'runs present: {len(runs)} of {len(reg["arms"])*len(seeds)}'
          + (f'   MISSING {missing}' if missing else ''))

    # pins
    bad = [k for k, v in reg['pins'].items() if not (ROOT/k).exists() or
           __import__('hashlib').sha256((ROOT/k).read_bytes()).hexdigest() != v]
    print('pinned files unchanged:', 'yes' if not bad else f'NO -> {bad}')

    # factor actually recorded
    wrong = [f'{a}-{s}' for (a, s), r in runs.items()
             if r.get('gene_rate_scale') != reg['arms'][a].get('settings', {}).get('gene_rate_scale', 1.)]
    print('gene factor recorded correctly:', 'yes' if not wrong else f'NO -> {wrong}')

    rd = {k: dict(settle=settle(r), shares=shares64(r), water=float(r['rows'][-1]['water_pl']),
                  cos=cavity_cos(r['rows'][-1]), first_open=r.get('first_open'),
                  labels=labels_icm(r)) for k, r in runs.items()}
    for arm in reg['arms']:
        print(f'\n-- {arm}')
        for s in seeds:
            v = rd.get((arm, s))
            if v is None:
                print(f'  {s}: missing'); continue
            sh = v['shares']
            print(f'  {s}: settle {v["settle"]}  EPI/PrE/unres '
                  + (f'{sh[0]:.1f}/{sh[1]:.1f}/{sh[2]:.1f}' if sh else 'n/a')
                  + f'  water {v["water"]:.0f} pL  cos {v["cos"]:+.2f}  open {v["first_open"]}')

    def arm_vals(arm, key):
        return [rd[(arm, s)][key] for s in seeds if (arm, s) in rd and rd[(arm, s)][key] is not None]

    b, sl = arm_vals('base', 'settle'), arm_vals('slow', 'settle')
    pairs = [(rd[('base', s)]['settle'], rd[('slow', s)]['settle']) for s in seeds
             if ('base', s) in rd and ('slow', s) in rd
             and rd[('base', s)]['settle'] is not None and rd[('slow', s)]['settle'] is not None]
    o = {}
    o['G1'] = len(runs) == len(reg['arms'])*len(seeds) and not wrong
    o['G2'] = bool(b) and all(ARCHIVED_BASE[0]-1e-9 <= v <= ARCHIVED_BASE[1]+1e-9 for v in b)
    o['G3'] = sum(y > x for x, y in pairs) >= 4
    o['G4'] = bool(b) and bool(sl) and (float(np.median(sl))-float(np.median(b))) >= reg['thresholds']['delay']
    o['G5'] = all(sh is not None and sh[0] > 0 and sh[1] > 0
                  for sh in (rd[('slow', s)]['shares'] for s in seeds if ('slow', s) in rd))
    close = [abs(rd[('slow', s)]['shares'][1]-35.0) < abs(rd[('base', s)]['shares'][1]-35.0)
             for s in seeds if ('slow', s) in rd and ('base', s) in rd
             and rd[('slow', s)]['shares'] and rd[('base', s)]['shares']]
    o['G6'] = sum(close) >= 3
    lo, hi = reg['thresholds']['water']
    o['G7'] = all(lo <= rd[('slow', s)]['water'] <= hi for s in seeds if ('slow', s) in rd)
    o['G8'] = all(rd[('slow', s)]['cos'] <= reg['thresholds']['side'] for s in seeds if ('slow', s) in rd)
    kept = []
    for s in seeds:
        if ('slow', s) in rd and ('slow_gata6_half', s) in rd:
            a = sum(1 for v in rd[('slow', s)]['labels'].values() if v == -1)
            c = sum(1 for v in rd[('slow_gata6_half', s)]['labels'].values() if v == -1)
            kept.append(c/a if a else None)
    o['G9'] = sum(1 for k in kept if k is not None and k >= reg['thresholds']['kept']) >= 4
    o['G10'] = all(rd[('slow', s)]['shares'][2] > rd[('base', s)]['shares'][2]
                   for s in seeds if ('slow', s) in rd and ('base', s) in rd
                   and rd[('slow', s)]['shares'] and rd[('base', s)]['shares'])
    o['G11'] = all(rd[('slow', s)]['first_open'] is None or rd[('slow', s)]['settle'] is None
                   or rd[('slow', s)]['settle'] < rd[('slow', s)]['first_open']
                   for s in seeds if ('slow', s) in rd)
    diffs = []
    for s in seeds:
        if ('slow', s) in rd and ('base', s) in rd:
            x, y = rd[('base', s)]['labels'], rd[('slow', s)]['labels']
            diffs.append(sum(1 for a in set(x) | set(y) if x.get(a) != y.get(a)))
    o['G12'] = bool(diffs) and all(d >= 1 for d in diffs)

    print(f'\nkept ratios (slow_gata6_half / slow): {[None if k is None else round(k,3) for k in kept]}')
    print(f'fate-map differences vs base: {diffs}')
    print(f'settle pairs (base, slow): {pairs}')
    print('\n  id  p      outcome')
    brier, n = 0., 0
    for k in sorted(o, key=lambda z: int(z[1:])):
        p = reg['forecasts'][k]
        brier += (p-(1. if o[k] else 0.))**2
        n += 1
        print(f'  {k:4s} {p:.2f}  {o[k]}')
    print(f'\nscored {n}  true {sum(o.values())}  Brier {brier/n:.3f}')
    rule = o['G2'] and o['G5'] and o['G7'] and o['G8'] and o['G3'] and o['G9']
    print(f'reading rule (adopt): {"MET" if rule else "NOT met"}'
          f'  [G2 {o["G2"]} G3 {o["G3"]} G5 {o["G5"]} G7 {o["G7"]} G8 {o["G8"]} G9 {o["G9"]}]')
    return 0


if __name__ == '__main__':
    sys.exit(main())
