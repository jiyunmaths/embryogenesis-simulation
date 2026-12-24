"""POST HOC look at outer-thinning-v1 (written after the outcomes were read; nothing here is scored).

Asks whether the seal without its centre nudge keeps anything, by setting the no-nudge arms beside
- the sealed comparison (sealed-outer-layer-v1 seal-early: seal with nudge), and
- the same chassis with no seal at all (oriented-division-v1 radial_polar-early: radial divisions, unequal inheritance,
  k 0.725, early clock).
Also: when the inner cells are lost (time and cavity water), and how the nudge counts compare.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
SEEDS = (1311, 1312, 1313, 1314, 1315)
MARKS = (9.125, 12.125, 18.625, 28.125, 34.5)


def load(p):
    return json.loads(p.read_text()) if p.exists() else None


def inner_at(r, t):
    row = [h for h in r['history'] if abs(h['t'] - t) < 1e-9]
    return row[0]['inner'] if row else None


def water_at(r, t):
    row = [h for h in r['history'] if abs(h['t'] - t) < 1e-9]
    return round(row[0]['water_pl'], 1) if row else None


sets = {
    'no seal (oriented-division radial_polar-early)': {k: load(B / f'oriented-division-v1/runs/radial_polar-early-{k}.json') for k in SEEDS},
    'seal with nudge (sealed-outer-layer seal-early)': {k: load(B / f'sealed-outer-layer-v1/runs/seal-early-{k}.json') for k in SEEDS},
}
for arm in ('spread', 'free', 'spread_free', 'spread_free_c'):
    sets[f'outer-thinning {arm}'] = {k: load(B / f'outer-thinning-v1/runs/{arm}-early-{k}.json') for k in SEEDS}

print('POST HOC.  Inner cells (no surface face) at t = 9.125, 12.125, 18.625, 28.125, 34.5, and cavity water at the end (pL)\n')
for name, runs in sets.items():
    print(name)
    for k, r in runs.items():
        if r is None:
            print('   ', k, 'missing')
            continue
        print('   ', k, [inner_at(r, t) for t in MARKS], '| water end', water_at(r, 34.5), '| reached', r.get('reached'),
              '| nudges', r.get('seal_nudges'), '| exposed-sealed steps', r.get('exposed_sealed_steps'), '| breach max', r.get('breach_max'))

print('\nWhen the no-nudge arms lose their inner cells: first time the count falls to half its peak after t = 9.125, with water then')
for arm in ('free', 'spread_free', 'spread_free_c'):
    for k, r in sets[f'outer-thinning {arm}'].items():
        h = [x for x in r['history'] if x['t'] >= 9.125]
        peak = max(x['inner'] for x in h)
        t_peak = next(x['t'] for x in h if x['inner'] == peak)
        half = next((x for x in h if x['t'] > t_peak and x['inner'] <= peak / 2), None)
        print('   ', arm, k, 'peak', peak, 'at t', t_peak, '| half at t', None if half is None else half['t'],
              'water', None if half is None else round(half['water_pl'], 1))

print('\nSame for the no-seal chassis')
for k, r in sets['no seal (oriented-division radial_polar-early)'].items():
    h = [x for x in r['history'] if x['t'] >= 9.125]
    peak = max(x['inner'] for x in h)
    t_peak = next(x['t'] for x in h if x['inner'] == peak)
    half = next((x for x in h if x['t'] > t_peak and x['inner'] <= peak / 2), None)
    print('   ', k, 'peak', peak, 'at t', t_peak, '| half at t', None if half is None else half['t'], 'water', None if half is None else round(half['water_pl'], 1))
