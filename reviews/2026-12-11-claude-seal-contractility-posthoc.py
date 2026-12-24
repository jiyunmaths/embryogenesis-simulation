"""POST HOC (written after the outcomes of seal-contractility-v1 were known): describe the runs the registered score
could not use.

The registered scorer leaves an item unscored when any of the arm's five runs did not finish.  Three early arms lost
runs (sc15 2, sc2 2, sc3 1), so 11 of 13 items are unscored.  This script does not change that.  It:

1. lists, for every run, the measures at the end (finished runs) or at the last cavity record (failed runs), beside
   the same history's sealed run without contractility (sealed-outer-layer-v1 seal-{clock}-{k});
2. compares the cavity's placement over time (depth, inner cells lining it, side cosine) with the comparison at the
   same times, up to each run's last step;
3. asks, for each unscored item, whether its outcome would be the same whatever the missing runs had done (a bound,
   not a score).

Run: PYTHONPATH=. python reviews/2026-12-11-claude-seal-contractility-posthoc.py
"""
import json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
NEW, OLD = B / 'seal-contractility-v1/runs', B / 'sealed-outer-layer-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
END, MASS = 34.5, 8
ARMS = (('sc15', .5, 'early'), ('sc2', 1., 'early'), ('sc3', 2., 'early'), ('sc2', 1., 'supply'))


def load(path):
    return json.loads(path.read_text())


def finished(r):
    return 'error' not in r and r['reached'] == r['planned_end']


def cav_at(r, t):
    return next((c for c in r['cavity'] if abs(c['t'] - t) < 1e-9), None)


def cells_at(r, t):
    return next((c for c in r['cells'] if abs(c['t'] - t) < 1e-9), None)


def hist_at(r, t):
    """The last per-step history record at or before t."""
    return max((h for h in r['history'] if h['t'] <= t + 1e-9), key=lambda h: h['t'], default=None)


def water_at(r, t):
    h = hist_at(r, t)
    return None if h is None else h['water_pl']


def inner_at(r, t):
    """Inner count from the per-step history (cells records exist only at the marks)."""
    h = hist_at(r, t)
    return None if h is None else int(h['inner'])


def row(r, t):
    c, cells = cav_at(r, t), cells_at(r, t)
    n_in = inner_at(r, t)
    i, o = (c.get('inner_cells') or 0), (c.get('outer_cells') or 0)
    return dict(t=t, inner=n_in, lining=c.get('inner_cells'), off=None if n_in is None else n_in - i,
                share=round(i / (i + o), 2) if i + o else None, area=c.get('inner_area_fraction'),
                depth=round(c['depth'], 3), cos=None if c.get('inner_side_cos') is None else round(c['inner_side_cos'], 2),
                near=round(c['near_um'], 1), far=round(c['far_um'], 1), water=round(water_at(r, t), 1),
                high=None if cells is None else cells['labels'].count(1),
                sided=bool(n_in is not None and n_in >= MASS and c.get('inner_side_cos') is not None
                           and c['inner_side_cos'] <= -.5 and c['depth'] >= .15))


def main():
    print('POST HOC.  1. Per run: end (or last record) beside the comparison at the same time\n')
    table = {}
    for arm, m, clock in ARMS:
        for k in SEEDS:
            r, o = load(NEW / f'{arm}-{clock}-{k}.json'), load(OLD / f'seal-{clock}-{k}.json')
            t = END if finished(r) else r['cavity'][-1]['t']
            table[arm, clock, k] = (r, o, t)
            a, b = row(r, t), row(o, t)
            if not finished(r):
                print(f'{arm}-{clock}-{k}  FAILED at t {r["reached"]}: {r["error"].splitlines()[0][:70]}')
            print(f'{arm}-{clock}-{k}  t {t:6}  ' + '  '.join(f'{f} {a[f]}/{b[f]}' for f in
                  ('inner', 'lining', 'off', 'share', 'depth', 'cos', 'near', 'far', 'water', 'high', 'sided')) +
                  (f'  area {a["area"]:.2f}' if a['area'] is not None else ''))
        print()

    print('2. Placement over time, contractility minus comparison, at shared times from the first body\n')
    for arm, m, clock in ARMS:
        for k in SEEDS:
            r, o, t_last = table[arm, clock, k]
            ts = [c['t'] for c in r['cavity'] if c['t'] <= t_last and 'depth' in c
                  and (cav_at(o, c['t']) or {}).get('depth') is not None]
            dd = [cav_at(r, t)['depth'] - cav_at(o, t)['depth'] for t in ts]
            dl = [(cav_at(r, t).get('inner_cells') or 0) - (cav_at(o, t).get('inner_cells') or 0) for t in ts]
            off = [inner_at(r, t) - (cav_at(r, t).get('inner_cells') or 0) for t in ts]
            print(f'{arm}-{clock}-{k}  steps {len(ts):3}  depth diff mean {np.mean(dd):+.3f} max {max(dd):+.3f}'
                  f'  max depth {max(cav_at(r, t)["depth"] for t in ts):.3f} (comparison {max(cav_at(o, t)["depth"] for t in ts):.3f})'
                  f'  lining diff mean {np.mean(dl):+.1f}  max inner cells off the cavity {max(off)}')
        print()

    print('3. Bounds on the unscored items (the missing runs given every possible outcome)\n')
    fin = lambda arm, clock='early': [row(table[arm, clock, k][0], END) for k in SEEDS if finished(table[arm, clock, k][0])]
    comp = {k: row(table['sc2', 'early', k][1], END) for k in SEEDS}
    missing = lambda arm, clock='early': sum(not finished(table[arm, clock, k][0]) for k in SEEDS)

    def bound(hits, miss, need=4):
        return True if hits >= need else (False if hits + miss < need else None)

    s2 = fin('sc2')
    s2k = [k for k in SEEDS if finished(table['sc2', 'early', k][0])]
    items = dict(
        C2=bound(sum(x['inner'] >= 15 for x in s2), missing('sc2')),
        C3=bound(sum(x['off'] >= 3 for x in s2), missing('sc2')),
        C4=bound(sum(x['depth'] >= .15 for x in s2), missing('sc2')),
        C5=bound(sum(x['sided'] for x in s2), missing('sc2')),
        C6=bound(sum(x['sided'] for x in fin('sc3')), missing('sc3')),
        C7=bound(sum(x['sided'] for x in fin('sc15')), missing('sc15')),
        C10=bound(sum(x['water'] > comp[k]['water'] for x, k in zip(s2, s2k)), missing('sc2')),
        C11=bound(sum(x['share'] < comp[k]['share'] for x, k in zip(s2, s2k)), missing('sc2')),
        C12=bound(sum(abs(x['high'] - comp[k]['high']) <= 3 for x, k in zip(s2, s2k)), missing('sc2')))
    sided_bounds = [bound(sum(x['sided'] for x in fin(a, c)), missing(a, c)) for a, _, c in ARMS]
    items['C13'] = True if any(b is True for b in sided_bounds) else (False if all(b is False for b in sided_bounds) else None)
    depths = {a: [x['depth'] for x in fin(a)] for a in ('sc15', 'sc2', 'sc3')}
    items['C9'] = 'undetermined by bounds (median with missing runs); finished-run medians: comparison %.3f, ' % float(
        np.median([comp[k]['depth'] for k in SEEDS])) + ', '.join(f'{a} {np.median(v):.3f} (n={len(v)})' for a, v in depths.items())
    for k, v in items.items():
        print(k, 'fixed True' if v is True else 'fixed False' if v is False else ('open' if v is None else v))


if __name__ == '__main__':
    main()
