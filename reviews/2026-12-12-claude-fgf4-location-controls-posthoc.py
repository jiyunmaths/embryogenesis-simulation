"""POST HOC for fgf4-location-controls-v1 (written while the runs were going, before any outcome was read; not
registered; descriptive only).

1. Per history and arm: changed cells at 64 cells split by class (ICM/TE/unresolved) and direction, the founder
   clone of each changed cell, and the whole-embryo and ICM counts.
2. When each arm's label counts first part from the control, and the 90% labelling time.
3. Per changed cell: lineage exposure (mean factor, 4.5 < t <= 10) and the sensed deviation from the control at t = 8,
   by direction, for every arm; and the same for unchanged cells, to see whether changed cells were singled out.
4. Do the arms re-sort the same histories?  (any change at 64 cells, per history)
5. Mean sensed ICM/TE ratio relative to the control over 8 <= t <= 12.125 from the per-step class means.
6. (Added after the outcomes were read.)  Lineage exposure of changed cells by their class at 64 cells and by their
   lineage's inside/outside status at t = 8, with every cell's exposure by class for comparison.
"""
import json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fgf4-location-controls-v1/runs')
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = ('rad_all', 'rad_icmsrc', 'rad_mirror', 'rad_tesrc', 'rad_rand1', 'rad_rand2')
T64, CUT, T_C, T_W = 18.625, .4, 4.5, 10.


def load(a, k):
    return json.loads((B / f'{a}-supply-{k}.json').read_text())


def kind(u, v):
    return 'TE' if (u > CUT and u > v) else ('ICM' if (v > CUT and v > u) else 'U')


def snap(rows, t):
    return next(x for x in rows if abs(x['t'] - t) < 1e-9)


def lineage(r, address, key, lo=T_C, hi=T_W):
    vals = []
    for s in r['step_cells']:
        if lo < s['t'] <= hi + 1e-9:
            i = next(j for j, b in enumerate(s['addresses']) if address.startswith(b))
            vals.append(s[key][i])
    return float(np.mean(vals))


def sensed_dev(c, r, address, t=8.):
    x, y = snap(c['step_cells'], t), snap(r['step_cells'], t)
    i = next(j for j, b in enumerate(x['addresses']) if address.startswith(b))
    return y['sensed'][i] / x['sensed'][i] - 1.


def t90(r):
    return next((h['t'] for h in r['history'] if h['counts'][0] + h['counts'][1] >= .9 * sum(h['counts'])), None)


def main():
    runs = {(a, k): load(a, k) for a in ARMS for k in SEEDS}
    print('== 1. changed cells at 64 cells (class: towards GATA6 / towards NANOG), founders, counts')
    pooled = {a: dict(g=[], n=[], same=[], dg=[], dn=[]) for a in ARMS[1:]}
    for k in SEEDS:
        c = runs['rad_all', k]
        cc = snap(c['layer_cells'], T64)
        lab = np.array(cc['labels'])
        icm = [kind(u, v) == 'ICM' for u, v in zip(cc['u'], cc['v'])]
        print(f"\n  {k} control: whole N:G {int((lab == 1).sum())}:{int((lab == -1).sum())}, ICM N:G "
              f"{sum(i and x == 1 for i, x in zip(icm, lab))}:{sum(i and x == -1 for i, x in zip(icm, lab))}, t90 {t90(c)}")
        for a in ARMS[1:]:
            r = runs[a, k]
            rc = snap(r['layer_cells'], T64)
            tally, founders = {}, {'0': 0, '1': 0}
            for addr, x, y, u, v in zip(rc['addresses'], cc['labels'], rc['labels'], rc['u'], rc['v']):
                e = lineage(r, addr, 'factor')
                if x == y:
                    pooled[a]['same'].append(e)
                    continue
                d = 'G' if y < x else 'N'
                tally[kind(u, v), d] = tally.get((kind(u, v), d), 0) + 1
                founders[addr[0]] += 1
                pooled[a]['g' if d == 'G' else 'n'].append(e)
                pooled[a]['dg' if d == 'G' else 'dn'].append(sensed_dev(c, r, addr))
            y = np.array(rc['labels'])
            ricm = [kind(u, v) == 'ICM' for u, v in zip(rc['u'], rc['v'])]
            part = next((h1['t'] for h1, h2 in zip(c['history'], r['history']) if h1['counts'] != h2['counts']), None)
            print(f"    {a:10s} changed {sum(tally.values()):2d} {dict(sorted(tally.items()))} founders {founders}; whole "
                  f"{int((y == 1).sum())}:{int((y == -1).sum())}; ICM N:G {sum(i and x == 1 for i, x in zip(ricm, y))}:"
                  f"{sum(i and x == -1 for i, x in zip(ricm, y))}; counts part at {part}; t90 {t90(r)}")
    print('\n== 3. lineage exposure (mean factor 4.5 < t <= 10) and sensed deviation at t = 8, by direction')
    f = lambda x: f'{np.mean(x):.3f} (n {len(x)})' if x else '-'
    for a, p in pooled.items():
        print(f"  {a:10s} exposure: towards GATA6 {f(p['g'])}, towards NANOG {f(p['n'])}, unchanged {f(p['same'])}; "
              f"sensed dev at t 8: towards GATA6 {f(p['dg'])}, towards NANOG {f(p['dn'])}")
    print('\n== 4. histories with any change at 64 cells')
    for a in ARMS[1:]:
        hit = []
        for k in SEEDS:
            x, y = snap(runs['rad_all', k]['layer_cells'], T64), snap(runs[a, k]['layer_cells'], T64)
            hit.append(sum(p != q for p, q in zip(x['labels'], y['labels'])))
        print(f'  {a:10s}', dict(zip(SEEDS, hit)))
    print('\n== 5. mean ICM/TE sensed ratio relative to the control, 8 <= t <= 12.125 (per-step class means)')
    for a in ARMS[1:]:
        out = []
        for k in SEEDS:
            c = {round(h['t'], 6): h for h in runs['rad_all', k]['fgf_history']}
            vals = []
            for h in runs[a, k]['fgf_history']:
                h0 = c.get(round(h['t'], 6))
                if 8. <= h['t'] <= 12.125 + 1e-9 and h0 and h['icm'] and h['te'] and h0['icm'] and h0['te']:
                    vals.append((h['icm'] / h['te']) / (h0['icm'] / h0['te']))
            out.append(round(float(np.mean(vals)), 4) if vals else None)
        print(f'  {a:10s}', out)


def inner_at(r, address, t):
    s = next(x for x in r['layer_steps'] if abs(x['t'] - t) < 1e-9)
    i = next(j for j, b in enumerate(s['addresses']) if address.startswith(b))
    return s['inner'][i] == '1'


def by_class():
    print('\n== 6. exposure of changed cells by class at 64 cells and by inside/outside at t = 8 (added after the outcomes)')
    for a in ARMS[1:]:
        rows, every = {}, {}
        for k in SEEDS:
            c, r = load('rad_all', k), load(a, k)
            x, y = snap(c['layer_cells'], T64), snap(r['layer_cells'], T64)
            for addr, p, q, u, v in zip(y['addresses'], x['labels'], y['labels'], y['u'], y['v']):
                e, cls = lineage(r, addr, 'factor'), kind(u, v)
                every.setdefault(cls, []).append(e)
                if p != q:
                    d = 'G' if q < p else 'N'
                    rows.setdefault((cls, d), []).append(e)
                    rows.setdefault(('inner@8' if inner_at(r, addr, 8.) else 'outer@8', d), []).append(e)
        print(f'  {a:10s}', ' '.join(f'{k[0]}->{k[1]} {np.mean(v):.2f} (n {len(v)})' for k, v in sorted(rows.items())) or '-')
        print(f'  {"":10s} every cell by class:', ' '.join(f'{k} {np.mean(v):.2f} (n {len(v)})' for k, v in sorted(every.items())))


if __name__ == '__main__':
    main()
    by_class()
