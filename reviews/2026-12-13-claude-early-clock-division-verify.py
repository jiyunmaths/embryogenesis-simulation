"""Independent check of early-clock-division-v1.  Written before any outcome was read.

Reads the run files, oriented-division-v1's radial_polar-early runs and inner-retention-volume-v1's grow128 runs
directly and imports nothing from the study.  Recomputes, with its own code: completeness; the replay of the
chassis; inner cells at the first 128-cell step, at the end and at equal cavity volume; ICM-class cells and their
side of the cavity at the end; the NANOG/GATA6 labels among them (classes recomputed from the saved u and v);
lineage label changes against the 64-cell arm; every forecast and the Brier score.  Checks the mechanism from the
saved records: the cell number at the end, the rounds made radial, the pump factor from the water filled.  Compares
with summary.json.  Reports, unscored: inner and ICM-class cells, lineage share kept, cavity pressure and the thin
end of the outer layer at 64 cells, at 128 cells, at each volume and at the end.

Usage: python <this file> [study output directory] [directory of archived early runs] [directory of archived late runs]
(the arguments exist for the dry run on build-check records).
"""
import json, sys
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else B / 'early-clock-division-v1'
OLD = Path(sys.argv[2]) if len(sys.argv) > 2 else B / 'oriented-division-v1/runs'
LATE = Path(sys.argv[3]) if len(sys.argv) > 3 else B / 'inner-retention-volume-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = dict(early=(64, 1., (3, 4)), early128=(128, 1., (3, 4)), half128=(128, .5, (3, 4)), r5_128=(128, 1., (3, 4, 5)),
            r5_half128=(128, .5, (3, 4, 5)))
P = dict(D1=.65, D2=.88, D3=.40, D4=.12, D5=.55, D6=.85, D7=.50, D8=.70, D9=.35, D10=.55, D11=.45, D12=.40, D13=.65)
MARKS = (9.125, 12.125, 18.625, 28.125, 34.5)
END, V0, CUT = 34.5, 10., .4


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


def when_volume(r, v):
    for h in r['history']:
        if h['water_pl'] >= v:
            return h['t']
    return None


def when_cells(r, n):
    for h in r['history']:
        if h['cells'] == n:
            return h['t']
    return None


def n_inner(r, t):
    return None if t is None else row(r['history'], t)['inner']


def n_icm(r, t):
    if t is None or row(r['layer_steps'], t) is None:
        return None
    return row(r['layer_steps'], t)['cls'].count('I')


def share_kept(r, t0, t1):
    if t0 is None or t1 is None or t1 < t0:
        return None
    a, b = row(r['layer_steps'], t0), row(r['layer_steps'], t1)
    start = [x for x, flag in zip(a['addresses'], a['inner']) if flag == '1']
    later = list(zip(b['addresses'], b['inner']))
    parts = []
    for x in start:
        line = [flag == '1' for y, flag in later if y[:len(x)] == x]
        if line:
            parts.append(sum(line) / len(line))
    return float(np.mean(parts)) if parts else None


def tags(r, t=END):
    c = row(r['cells'], t)
    return dict(zip(c['addresses'], c['labels']))


def end_classes(r):
    """ICM-class cells at the end from the saved u and v, with their NANOG and GATA6 counts."""
    c = row(r['layer_cells'], END)
    u, v, lab = np.array(c['u'], float), np.array(c['v'], float), np.array(c['labels'])
    icm = (v > CUT) & (v > u)
    return int(icm.sum()), int(np.sum(icm & (lab == 1))), int(np.sum(icm & (lab == -1)))


def shell(r, t):
    s = row(r.get('shell', []), t) if t is not None else None
    return s if s and s.get('body') else None


def same_as_old(r, o):
    if not done(r) or not done(o):
        return False
    for t in MARKS:
        a, b = row(r['cells'], t), row(o['cells'], t)
        if a is None or b is None or a['addresses'] != b['addresses'] or a['labels'] != b['labels'] or list(a['inner']) != list(b['inner']):
            return False
    return abs(row(r['history'], END)['water_pl'] - row(o['history'], END)['water_pl']) <= .01


def changed_lineages(small, big):
    a, b = tags(small), tags(big)
    if {len(x) for x in a} != {6} or {len(x) for x in b} != {7} or set(a) != {x[:6] for x in b}:
        return None
    return sum(1 for x in a if b[x + '0'] != a[x] or b[x + '1'] != a[x])


def mechanism(a, r, runs, k):
    """Bookkeeping of the arm's change, from the saved records (returns a list of failures)."""
    cells, rate, radial = ARMS[a]
    bad = []
    if row(r['history'], END)['cells'] != cells:
        bad.append('cells')
    if tuple(r['radial']) != radial or r['rate'] != rate or r['rounds'] != (1 if cells == 128 else 0):
        bad.append('settings')
    lengths = {len(x['mother']) for x in r['axes']}
    if not lengths <= set(radial) or (5 in lengths) != (5 in radial) or any(x['cos'] <= .99 for x in r['axes']):
        bad.append(('axes', sorted(lengths)))
    if rate != 1.:
        full = runs.get(({'half128': 'early128', 'r5_half128': 'r5_128'}[a], k))
        if done(full):
            ratio = row(r['history'], END)['water_pl'] / row(full['history'], END)['water_pl']
            if not .4 < ratio < .6:
                bad.append(('fill ratio', round(ratio, 3)))
    return bad


def fmt(x, n=2):
    return None if x is None else round(float(x), n)


def main():
    runs = {(a, k): load(OUT / 'runs' / f'{a}-early-{k}.json') for a in ARMS for k in SEEDS}
    old = {k: load(OLD / f'radial_polar-early-{k}.json') for k in SEEDS}
    late = {k: load(LATE / f'grow128-supply-{k}.json') for k in SEEDS}
    print('runs present', sum(r is not None for r in runs.values()), 'finished', sum(done(r) for r in runs.values()),
          'good', sum(good(r) for r in runs.values()), 'of', len(runs),
          'body on the surface', sorted(f'{a}-{k}' for (a, k), r in runs.items() if done(r) and r['surface_area_max'] > 0.))
    for (a, k), r in runs.items():
        if done(r) and mechanism(a, r, runs, k):
            print('MECHANISM MISMATCH', a, k, mechanism(a, r, runs, k))
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    R = lambda a: [runs[a, k] for k in SEEDS]
    four = lambda xs: sum(bool(x) for x in xs) >= 4
    end = lambda a: [n_inner(r, END) for r in R(a)]
    first128 = lambda a: [n_inner(r, when_cells(r, 128)) for r in R(a)]
    got = dict.fromkeys(P)
    got['D1'] = all(good(r) for r in runs.values())
    if full['early']:
        rep = [same_as_old(r, old[k]) for r, k in zip(R('early'), SEEDS)]
        print('replay', rep)
        got['D2'] = all(rep)
    if full['early128']:
        got['D3'] = four(n is not None and n >= 8 for n in first128('early128'))
        got['D4'] = four(n >= 8 for n in end('early128'))
    if full['half128']:
        got['D5'] = four(n >= 12 for n in end('half128'))
        if all(done(late[k]) for k in SEEDS):
            pairs = [(n_inner(r, when_volume(r, 270.)), n_inner(late[k], when_volume(late[k], 270.))) for r, k in zip(R('half128'), SEEDS)]
            print('half128 against the late clock at 270 pL (early, late)', pairs,
                  'cells', [(row(r['history'], when_volume(r, 270.))['cells'] if when_volume(r, 270.) is not None else None,
                             row(late[k]['history'], when_volume(late[k], 270.))['cells']) for r, k in zip(R('half128'), SEEDS)])
            got['D6'] = four(None not in p and p[0] < p[1] for p in pairs)
            got['D7'] = four(None not in p and 2 * p[0] >= p[1] for p in pairs)
    if full['early128'] and full['r5_128']:
        got['D8'] = four(None not in (x, y) and y - x >= 5 for x, y in zip(first128('early128'), first128('r5_128')))
    if full['r5_128']:
        got['D9'] = four(n >= 8 for n in end('r5_128'))
    if full['r5_half128']:
        rs = R('r5_half128')
        got['D10'] = four(n >= 16 for n in end('r5_half128'))
        side = [shell(r, END)['icm_side_cos'] if shell(r, END) else None for r in rs]
        got['D11'] = four(end_classes(r)[0] >= 16 and c is not None and c <= -.5 for r, c in zip(rs, side))
        got['D12'] = four(end_classes(r)[1] >= 2 and end_classes(r)[2] >= 2 for r in rs)
    if full['early'] and full['early128']:
        ch = [changed_lineages(x, y) for x, y in zip(R('early'), R('early128'))]
        print('lineages with a changed end label, early128 against early', ch)
        got['D13'] = four(c is not None and c <= 2 for c in ch)
    describe(runs, full)
    report(got)


def describe(runs, full):
    print('\n--- unscored ---')
    for a in ARMS:
        if not full[a]:
            print(a, 'incomplete')
            continue
        rs = [runs[a, k] for k in SEEDS]
        print(f'\n{a}: end water', [fmt(row(r['history'], END)['water_pl'], 1) for r in rs], 'cells', [row(r['history'], END)['cells'] for r in rs],
              'peak inner', [max(h['inner'] for h in r['history']) for r in rs])

        def line(title, ts):
            sh = [shell(r, t) for r, t in zip(rs, ts)]
            print(f'  {title}: t', ts, 'cells', [row(r['history'], t)['cells'] if t is not None else None for r, t in zip(rs, ts)],
                  'water', [fmt(row(r['history'], t)['water_pl'], 0) if t is not None else None for r, t in zip(rs, ts)],
                  'inner', [n_inner(r, t) for r, t in zip(rs, ts)], 'ICM-class', [n_icm(r, t) for r, t in zip(rs, ts)],
                  'kept from 10 pL', [fmt(share_kept(r, when_volume(r, V0), t)) for r, t in zip(rs, ts)])
            print('     pressure Pa', [fmt(s['pressure_pa'], 0) if s else None for s in sh],
                  'thickness low um', [fmt(s['thickness_low_um'], 1) if s else None for s in sh],
                  'ICM exposed / side cos', [(s['icm_exposed'], fmt(s['icm_side_cos'])) if s else None for s in sh])
        line('32 cells (t 9.125)', [9.125 if row(r['history'], 9.125) else None for r in rs])
        line('first 64 cells', [when_cells(r, 64) for r in rs])
        line('first 128 cells', [when_cells(r, 128) for r in rs])
        for v in (150., 270., 400.):
            line(f'at {v:g} pL', [when_volume(r, v) for r in rs])
        line('end', [END] * len(rs))
        print('  end: ICM-class / NANOG / GATA6', [end_classes(r) for r in rs],
              'all cells NANOG / GATA6', [(list(tags(r).values()).count(1), list(tags(r).values()).count(-1)) for r in rs],
              'cavity depth', [fmt(next((c.get('depth') for c in reversed(r['cavity']) if abs(c['t'] - END) < 1e-9), None)) for r in rs])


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
