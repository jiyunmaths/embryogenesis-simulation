"""Independent check of placed-inner-mass-v1.  Written before any outcome was read.

Reads the run files directly and imports nothing from the study.  Recomputes, with its own code: completeness; the
placed set (the ICM-class cells at the placement step, from the saved class strings); how many placed cells have no
outside face at the placement, at the release and at the end; the share kept after the release; the energy of the
geometry at the release against the geometry at the placement, at each of the three outside tensions; label changes
against the `held` arm; every forecast and the Brier score.  Checks the mechanism from the saved records: 128 cells,
the lock, k after the placement, the cavity volume fixed after the pump cut, the placement acting only while it
holds, and the arms agreeing up to the step where they first differ.  Compares with summary.json.  Reports,
unscored, the same readings per run with the outer layer's thickness, the side of the mass, the placement's counts,
rejected steps and the surface flag.

Usage: python <this file> [study output directory]   (the argument exists for the dry run on build-check records).
"""
import json, sys
from pathlib import Path

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/placed-inner-mass-v1')
SEEDS = (1311, 1312, 1313, 1314, 1315)
K0 = .7249999999999999
ARMS = dict(held=(K0, False), r_k07=(K0, True), r_k15=(1.5, True), r_k30=(3., True))
P = dict(P1=.40, P2=.50, P3=.40, P4=.75, P5=.35, P6=.55, P7=.45, P8=.65, P9=.70, P10=.45, P11=.70, P12=.80, P13=.45)
END = 34.5


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r) or r['status'] or not r.get('layer_aligned') or not r.get('water_steps') or len(r.get('shell', [])) != r['water_steps']:
        return False
    led = r['ledger']
    return led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9 and r['held_from'] is None and r['hold'] is None


def row(rows, t):
    hit = [x for x in rows if abs(x['t'] - t) < 1e-9]
    return hit[0] if hit else None


def placed_set(r):
    s = row(r['layer_steps'], r['place_at'])
    return sorted(a for a, c in zip(s['addresses'], s['cls']) if c == 'I')


def n_covered(r, t):
    s = row(r['layer_steps'], t)
    flag = dict(zip(s['addresses'], s['inner']))
    return sum(flag[a] == '1' for a in placed_set(r))


def kept(r):
    a, b = n_covered(r, r['release_at']), n_covered(r, END)
    return None if a < 8 else b / a


def energy(r, k):
    log = r['place_log']
    a, b = log[0], row(log, r['release_at'] + r['step'])
    if a is None or b is None or not a['energy_at'] or not b['energy_at']:
        return None
    return b['energy_at'][str(k)] / a['energy_at'][str(k)] - 1.


def tags(r):
    c = row(r['cells'], END)
    return dict(zip(c['addresses'], c['labels']))


def differing(r, c):
    a, b = tags(r), tags(c)
    return None if set(a) != set(b) else sum(1 for x in a if a[x] != b[x])


def mechanism(a, r):
    k, release = ARMS[a]
    tp, tr, dt = r['place_at'], r['release_at'], r['step']
    bad = []
    if row(r['history'], END)['cells'] != 128 or r['rounds'] != 1 or not r['lock'] or r['rate'] != 1.:
        bad.append('chassis')
    if abs(r['k'] - k) > 1e-12 or abs(r['k_after'] - k) > 1e-12 or r['release'] != release:
        bad.append('settings')
    if max(x['gain'] for x in r['lock_log']) > 1e-12:
        bad.append('polarity gained under the lock')
    if r['placed'] != placed_set(r):
        bad.append('placed set')
    log = r['place_log']
    if not log or abs(log[0]['t'] - (tp + dt)) > 1e-9 or abs(log[-1]['t'] - END) > 1e-9 or any(abs(y['t'] - x['t'] - dt) > 1e-9 for x, y in zip(log, log[1:])):
        bad.append('placement records')
    if any(x['holding'] != (not release or x['t'] <= tr + 1e-9) for x in log):
        bad.append('when the placement holds')
    if any(x['nudges'] or x['fails'] or x['blocked'] or x['vetoes'] for x in log if not x['holding']):
        bad.append('placement after release')
    if log and abs(log[0]['energy_at'][str(k)] / log[0]['energy'] - 1.) > 1e-9:
        bad.append('outside tension')
    water = [h['water_pl'] for h in r['history'] if h['t'] >= tp + dt - 1e-9]
    if max(water) - min(water) > .005 * water[0]:
        bad.append(('cavity volume moved', min(water), max(water)))
    return bad


def same_until(a, b, t):
    return all(x['addresses'] == y['addresses'] and x['inner'] == y['inner'] and x['cls'] == y['cls']
               for x, y in zip(a['layer_steps'], b['layer_steps']) if x['t'] <= t + 1e-9)


def fmt(x, n=2):
    return None if x is None else round(float(x), n)


def main():
    runs = {(a, k): load(OUT / 'runs' / f'{a}-early-{k}.json') for a in ARMS for k in SEEDS}
    print('runs present', sum(r is not None for r in runs.values()), 'finished', sum(done(r) for r in runs.values()),
          'good', sum(good(r) for r in runs.values()), 'of', len(runs),
          'body on the surface', sorted(f'{a}-{k}' for (a, k), r in runs.items() if done(r) and r['surface_area_max'] > 0.))
    for (a, k), r in runs.items():
        if done(r) and mechanism(a, r):
            print('MECHANISM MISMATCH', a, k, mechanism(a, r))
    for k in SEEDS:
        h = runs['held', k]
        for a in ('r_k07', 'r_k15', 'r_k30'):
            r = runs[a, k]
            if done(h) and done(r) and not same_until(h, r, r['release_at'] if a == 'r_k07' else r['place_at']):
                print('ARMS DIFFER EARLY', a, k)
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    R = lambda a: [runs[a, k] for k in SEEDS]
    four = lambda xs: sum(bool(x) for x in xs) >= 4
    got = dict.fromkeys(P)
    got['P1'] = all(good(r) for r in runs.values())
    if full['held']:
        n = [len(placed_set(r)) for r in R('held')]
        got['P2'] = four(m >= 8 and n_covered(r, r['release_at']) / m >= .9 for r, m in zip(R('held'), n))
        got['P3'] = four(m >= 8 and n_covered(r, END) / m >= .9 for r, m in zip(R('held'), n))
        e = {k: [energy(r, k) for r in R('held')] for k in (K0, 1.5, 3.)}
        got['P8'] = four(x is not None and x < 0. for x in e[3.])
        got['P9'] = four(x is not None and not x < 0. for x in e[K0])
        got['P10'] = four(x is not None and x < 0. for x in e[1.5])
    if full['r_k07']:
        got['P4'] = four(x is not None and x < .5 for x in map(kept, R('r_k07')))
    if full['r_k15']:
        got['P5'] = four(x is not None and x >= .5 for x in map(kept, R('r_k15')))
    if full['r_k30']:
        got['P6'] = four(x is not None and x >= .5 for x in map(kept, R('r_k30')))
        got['P7'] = four(n_covered(r, END) >= 16 for r in R('r_k30'))
        if full['r_k07']:
            got['P11'] = four(None not in (x, y) and x > y for x, y in zip(map(kept, R('r_k30')), map(kept, R('r_k07'))))
        if full['held']:
            ch = [differing(r, c) for r, c in zip(R('r_k30'), R('held'))]
            print('r_k30: cells with an end label different from held', ch)
            got['P12'] = all(c is not None and c <= 2 for c in ch)
            got['P13'] = all(r['surface_area_max'] == 0. for a in ('held', 'r_k30') for r in R(a))
    describe(runs, full)
    report(got)


def describe(runs, full):
    print('\n--- unscored ---')
    for a in ARMS:
        if not full[a]:
            print(a, 'incomplete:', [(k, None if runs[a, k] is None else runs[a, k]['reached']) for k in SEEDS])
            continue
        rs = [runs[a, k] for k in SEEDS]
        sh = lambda r, t: next((s for s in r['shell'] if abs(s['t'] - t) < 1e-9 and s.get('body')), None)
        print(f'\n{a}: placed', [len(placed_set(r)) for r in rs], 'covered at placement', [n_covered(r, r['place_at']) for r in rs],
              'at release', [n_covered(r, r['release_at']) for r in rs], 'at end', [n_covered(r, END) for r in rs], 'kept share', [fmt(kept(r)) for r in rs])
        print('  all cells with no outside face: placement', [row(r['history'], r['place_at'])['inner'] for r in rs],
              'release', [row(r['history'], r['release_at'])['inner'] for r in rs], 'end', [row(r['history'], END)['inner'] for r in rs])
        for back in (1., 2., 4.):
            print(f'  covered {back:g} units after the release', [n_covered(r, r['release_at'] + back) if row(r['layer_steps'], r['release_at'] + back) else None for r in rs])
        print('  energy change, covered against single layer, per cent: k 0.725', [fmt(100 * energy(r, K0), 3) for r in rs],
              'k 1.5', [fmt(100 * energy(r, 1.5), 3) for r in rs], 'k 3', [fmt(100 * energy(r, 3.), 3) for r in rs])
        print('  outer thickness median um: placement', [fmt(sh(r, r['place_at'])['thickness_median_um'], 1) if sh(r, r['place_at']) else None for r in rs],
              'release', [fmt(sh(r, r['release_at'])['thickness_median_um'], 1) if sh(r, r['release_at']) else None for r in rs],
              'end', [fmt(sh(r, END)['thickness_median_um'], 1) if sh(r, END) else None for r in rs],
              '| lowest tenth at release', [fmt(sh(r, r['release_at'])['thickness_low_um'], 1) if sh(r, r['release_at']) else None for r in rs])
        print('  side cos at end', [fmt(sh(r, END)['icm_side_cos']) if sh(r, END) and sh(r, END)['icm_side_cos'] is not None else None for r in rs],
              'water at placement / end', [(fmt(row(r['history'], r['place_at'])['water_pl'], 1), fmt(row(r['history'], END)['water_pl'], 1)) for r in rs])
        print('  moves', [r['nudges'] for r in rs], 'moves with no fit', [r['nudge_fails'] for r in rs], 'moves blocked by the cavity', [r['nudge_blocked'] for r in rs],
              'vetoes', [r['vetoes'] for r in rs], 'gradient skips', [r['grad_skips'] for r in rs], 'rejected steps', [r.get('rejected_steps') for r in rs],
              'surface', [fmt(r['surface_area_max'], 4) for r in rs])
        print('  labels NANOG / GATA6 at end', [(list(tags(r).values()).count(1), list(tags(r).values()).count(-1)) for r in rs])


def report(got):
    got = {k: (None if v is None else bool(v)) for k, v in got.items()}
    scored = {k: v for k, v in got.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    summary = load(OUT / 'summary.json')
    print('\noutcomes', got)
    print('scored', len(scored), 'on the forecast side', sum((P[k] >= .5) == v for k, v in scored.items()), 'Brier', brier)
    if summary is not None:
        same = summary['outcomes'] == got and (brier is None or abs(summary['brier'] - brier) < 1e-12)
        print('summary.json', 'MATCH' if same else 'MISMATCH', summary['outcomes'])


if __name__ == '__main__':
    main()
