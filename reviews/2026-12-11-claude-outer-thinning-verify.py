"""Independent check of outer-thinning-v1.  Written before any outcome was read.

Reads the run files and the comparison runs (sealed-outer-layer-v1 seal-early) directly, recomputes every statistic
and forecast with its own code, including the registered rule for failed runs, and compares with summary.json.
Imports nothing from the study.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'outer-thinning-v1', B / 'sealed-outer-layer-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = ('spread', 'free', 'spread_free', 'spread_free_c')
P = dict(T1=.05, T2=.10, T3=.10, T4=.20, T5=.25, T6=.35, T7=.40, T8=.15, T9=.50, T10=.55, T11=.55, T12=.50, T13=.75)
T32, T44, T64, MID, END = 9.125, 12.125, 18.625, 28.125, 34.5


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r):
        return False
    led = r['ledger']
    return (not r['status'] and led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)


def snap(r, t=END):
    return [c for c in r['cells'] if abs(c['t'] - t) < 1e-9][0]


def n_inner(r, t=END):
    return sum(1 for x in snap(r, t)['inner'] if x)


def n_high(r):
    return sum(1 for x in snap(r)['labels'] if x == 1)


def last(r):
    return [c for c in r['cavity'] if abs(c['t'] - END) < 1e-9][-1]


def water(r):
    return [h['water_pl'] for h in r['history'] if abs(h['t'] - END) < 1e-9][0]


def lined(r):
    return last(r).get('inner_cells') or 0


def sided(r):
    c = last(r)
    cos = c.get('inner_side_cos')
    return n_inner(r) >= 8 and cos is not None and cos <= -.5 and c.get('depth', 0.) >= .15


def share(r):
    c = last(r)
    i, o = c.get('inner_cells') or 0, c.get('outer_cells') or 0
    return i / (i + o) if i + o else None


def decide(flags):
    """Registered rule: True with 4 or more hits, False when hits plus failed runs are under 4, otherwise None."""
    hits, missing = sum(1 for f in flags if f is True), sum(1 for f in flags if f is None)
    if hits >= 4:
        return True
    return False if hits + missing < 4 else None


def per(rs, test):
    return [test(r) if done(r) else None for r in rs]


def paired(rs, cmp, test):
    return [test(r, c) if done(r) else None for r, c in zip(rs, cmp)]


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {a: [load(OUT / 'runs' / f'{a}-early-{k}.json') for k in SEEDS] for a in ARMS}
    cmp = [load(OLD / f'seal-early-{k}.json') for k in SEEDS]
    print('run | complete and clean | reached | wall s | rejected | nudges | seal rejects | breach max | exposed-sealed steps | '
          'contractility steps | gradient skips | outer face | cavity touched surface | error')
    for a in ARMS:
        for k, r in zip(SEEDS, runs[a]):
            g = lambda f: r and r.get(f)
            print(f'{a}-{k}', '|', good(r), '|', g('reached'), '|', r and round(r.get('wall', 0)), '|', g('rejected_steps'), '|', g('seal_nudges'),
                  '|', g('seal_rejects'), '|', g('breach_max'), '|', g('exposed_sealed_steps'), '|', g('contract_steps'), '|', g('grad_skips'), '|',
                  g('outer_face'), '|', r and r.get('surface_area_max', 0) > 0, '|', (r or {}).get('error', '')[:120])
    print('\narm | inner at 9.125, 12.125, 18.625, 28.125, end | lining | off the cavity | face share | area share | NANOG-high | water pL | '
          'depth | side cosine | near, far um | one-sided')
    rows = [('comparison', cmp)] + [(a, runs[a]) for a in ARMS]
    for label, rs in rows:
        f = lambda test: [test(r) if done(r) else None for r in rs]
        print(label, '|', [f(lambda r, t=t: n_inner(r, t)) for t in (T32, T44, T64, MID, END)], '|', f(lined), '|', f(lambda r: n_inner(r) - lined(r)),
              '|', f(lambda r: None if share(r) is None else round(share(r), 2)), '|',
              f(lambda r: None if r.get('inner_area_fraction_end') is None else round(r['inner_area_fraction_end'], 2)), '|', f(n_high), '|',
              f(lambda r: round(water(r), 1)), '|', f(lambda r: round(last(r).get('depth', 0.), 3)), '|',
              f(lambda r: None if last(r).get('inner_side_cos') is None else round(last(r)['inner_side_cos'], 2)), '|',
              f(lambda r: (round(last(r)['near_um'], 1), round(last(r)['far_um'], 1))), '|', f(sided))
    o = dict.fromkeys(P)
    o['T1'] = all(good(r) for rs in runs.values() for r in rs)
    side = {a: decide(per(runs[a], sided)) for a in ARMS}
    o['T2'], o['T3'], o['T4'], o['T5'] = side['spread'], side['free'], side['spread_free'], side['spread_free_c']
    o['T6'] = True if True in side.values() else (False if all(v is False for v in side.values()) else None)
    o['T7'] = decide(per(runs['spread_free_c'], lambda r: n_inner(r) - lined(r) >= 3))
    o['T8'] = decide(per(runs['spread'], lambda r: n_inner(r) - lined(r) >= 3))
    o['T9'] = decide(paired(runs['free'], cmp, lambda r, c: n_inner(r) >= n_inner(c) - 2))
    o['T10'] = decide(paired(runs['spread'], cmp, lambda r, c: water(r) > water(c)))
    o['T11'] = decide(paired(runs['spread'], cmp, lambda r, c: share(r) is not None and share(c) is not None and share(r) < share(c)))
    o['T12'] = decide(paired(runs['spread_free_c'], cmp, lambda r, c: last(r).get('depth', 0.) > last(c).get('depth', 0.)))
    fate = [decide(paired(runs[a], cmp, lambda r, c: abs(n_high(r) - n_high(c)) <= 3)) for a in ARMS]
    o['T13'] = True if all(v is True for v in fate) else (False if False in fate else None)
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    print('\nforecast | probability | outcome | summary.json')
    for k in P:
        print(k, '|', P[k], '|', o[k], '|', s['outcomes'][k])
    print('Brier', brier, 'summary', s['brier'], '| scored', len(scored), '| on the forecast side',
          sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    same = o == s['outcomes'] and (brier is None) == (s['brier'] is None) and (brier is None or abs(brier - s['brier']) < 1e-12)
    for a in ARMS:
        st = s['stats'][a]
        same = same and st['inner_end'] == per(runs[a], n_inner) and st['lining_end'] == per(runs[a], lambda r: last(r).get('inner_cells'))
        same = same and st['off_end'] == per(runs[a], lambda r: n_inner(r) - lined(r)) and st['high_end'] == per(runs[a], n_high)
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
