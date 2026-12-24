"""POST HOC look at guided-sign-v1 (written after the outcomes were read; nothing here is scored).

- inner cells at the marks for every run, finished or not;
- where the failed runs stopped (division round, time) and the inner count at their last 16-cell sample;
- what the unscored items (H6, H7, H8) would be in the runs that finished, and whether the failures could change them;
- agreement with Codex's two implementations of halfway guidance with the embryo's sign
  (te-icm-compaction-sign-v1: 8->16 only; te-icm-two-wave-half-guidance-v1: both waves), by history.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
RUNS, OLD = B / 'guided-sign-v1/runs', B / 'guided-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
MARKS = (9.125, 12.125, 18.625, 28.125, 34.5)


def inner_at(r, t):
    c = [x for x in r['cells'] if abs(x['t'] - t) < 1e-9]
    return sum(c[0]['inner']) if c else None


def last16(r):
    rows = [h for h in r['history'] if h['cells'] == 16]
    return rows[-1]['inner'] if rows else None


runs = {(a, k): json.loads((RUNS / f'{a}-early-{k}.json').read_text()) for a in ('gs_half', 'gs_full', 'gs_half8', 'gs_half_strong') for k in SEEDS}
print('POST HOC.\n\narm history | inner at t = 9.125, 12.125, 18.625, 28.125, 34.5 | last 16-cell sample | reached | stopped in')
for (a, k), r in runs.items():
    g = r.get('guided') or []
    where = None
    if 'error' in r:
        where = '16->32 guided round (patch_shares)' if 'patch_shares' in r['error'] else r['error'][:60]
    print(a, k, '|', [inner_at(r, t) for t in MARKS], '|', last16(r), '|', r['reached'], '|', where)

print('\nUnscored items, in the runs that finished')
strong = [inner_at(runs['gs_half_strong', k], 9.125) for k in SEEDS if 'error' not in runs['gs_half_strong', k]]
print('H6 gs_half_strong inner at 32 cells (finished runs):', strong, '-> at most', sum(x >= 8 for x in strong) + 1, 'of 5 could reach 8')
full = {k: inner_at(runs['gs_full', k], 9.125) for k in SEEDS if 'error' not in runs['gs_full', k]}
old_full = {k: inner_at(json.loads((OLD / f'g_full-early-{k}.json').read_text()), 9.125) for k in SEEDS}
print('H7 gs_full inner at 32 cells (finished):', full, 'against g_full', old_full)
print('H8 gs_full inner at the last 16-cell sample, all five (taken before every failure):', [last16(runs['gs_full', k]) for k in SEEDS])

print('\nAgreement with Codex (inner cells at 32 cells; Codex: reference schedule, step 0.03125, sign from t = 4.5, end t = 9.5)')
cx8 = {k: json.loads((B / f'te-icm-compaction-sign-v1/{k}-0.5.json').read_text())['inner32'] for k in SEEDS}
cx2 = {k: json.loads((B / f'te-icm-two-wave-half-guidance-v1/{k}-both.json').read_text())['inner32'] for k in SEEDS}
mine8 = {k: inner_at(runs['gs_half8', k], 9.125) for k in SEEDS}
mine2 = {k: inner_at(runs['gs_half', k], 9.125) for k in SEEDS}
print('halfway, 8->16 only: mine', [mine8[k] for k in SEEDS], 'Codex', [cx8[k] for k in SEEDS], 'largest difference', max(abs(mine8[k] - cx8[k]) for k in SEEDS))
print('halfway, both waves: mine', [mine2[k] for k in SEEDS], 'Codex', [cx2[k] for k in SEEDS], 'largest difference', max(abs(mine2[k] - cx2[k]) for k in SEEDS))
