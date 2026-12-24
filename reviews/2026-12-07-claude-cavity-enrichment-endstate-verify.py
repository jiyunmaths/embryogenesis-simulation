"""Independent re-scoring of blastocyst-cavity-enrichment-endstate-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and
prints descriptive tables.
"""
import glob, json
from collections import Counter
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-enrichment-endstate-v1')
P = dict(N1=.70, N2=.85, N3=.60, N4=.60, N5=.65, N6=.45, N7=.80, N8=.55, N9=.75, N10=.60, N11=.65, N12=.60)
PL = 2.68
seeds = (1311, 1312, 1313, 1314, 1315)
cav = ('plain', 'iso', 'iso_slow', 'directed_slow')
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); runs[(r['job']['arm'], r['job']['seed'])] = r
R = lambda a, s: runs.get((a, s))


def full(r):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    good = (r['end']['t'] == 48. and r['status'] == [] and L['residual_abs'] <= 1e-5 * (L['influx'] - L['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)
    if r['job']['arm'] == 'none':
        return good and r['end']['water'] == 0. and r['first'] is None
    return good and r['end']['share'] >= .8 and len(r['end']['lead']) == 1 and str(r['end']['lead'][0])[:1] == 'B'


def pick(rows, t):
    hit = [x for x in rows if abs(x['t'] - t) < 1e-9]
    return hit[0] if hit else None


def got(r, t=30.):
    if r is None or r.get('reached') is None or r['reached'] < t - 1e-9 or pick(r['cells'], t) is None:
        return False
    return r['job']['arm'] == 'none' or (pick(r['trace'], t) is not None and pick(r['ligand'], t) is not None)


def lab(r, t):
    c = pick(r['cells'], t); return dict(zip(c['addresses'], c['labels']))


def lig(r, t):
    c = pick(r['cells'], t); return {a: v[2] for a, v in zip(c['addresses'], c['state'])}


def body(r, t):
    return sorted(pick(r['trace'], t)['bodies'], key=lambda b: -b['water'])[0]


def rich(r, t):
    b = body(r, t)
    c = [x['concentration'] for x in pick(r['ligand'], t)['bodies'] if x['id'] == b['id']][0]
    near = [v for a, v in lig(r, t).items() if a in b['cells']]
    return c / (sum(near) / len(near))


def diff(a, b, t):
    x, y = lab(a, t), lab(b, t)
    assert sorted(x) == sorted(y)
    return {k for k in x if x[k] != y[k]}


o = dict.fromkeys(P)
o['N6'] = len(runs) == 25 and all(full(r) for r in runs.values())
mid = lambda *arms: all(got(R(a, s)) for a in arms for s in seeds)
end = lambda *arms: all(full(R(a, s)) for a in arms for s in seeds)
if mid('iso'):
    o['N1'] = all(.98 <= rich(R('iso', s), 30.) <= 1.10 for s in seeds)
    if mid('iso_slow'):
        o['N2'] = all(rich(R('iso_slow', s), 30.) > rich(R('iso', s), 30.) for s in seeds)
if mid('directed_slow'):
    o['N3'] = all(rich(R('directed_slow', s), 30.) >= 1.3 for s in seeds)
    if mid('none'):
        o['N4'] = all(len(diff(R('directed_slow', s), R('none', s), 30.)) <= 2 for s in seeds)
        ok = True
        for s in seeds:
            r, n = R('directed_slow', s), R('none', s)
            cells = [c for c, v in lab(n, 30.).items() if v == -1 and c in body(r, 30.)['cells']]
            ok = ok and bool(cells) and sum(lig(r, 30.)[c] for c in cells) > sum(lig(n, 30.)[c] for c in cells)
        o['N5'] = ok
cnt = lambda r, t: [list(lab(r, t).values()).count(k) for k in (1, -1, 0)]
if end('none'):
    o['N7'] = all(cnt(R('none', s), 30.) == cnt(R('none', s), 48.) for s in seeds)
if end('plain'):
    w = {s: [pick(R('plain', s)['cells'], t)['water'] * PL for t in (46., 48.)] for s in seeds}
    o['N8'] = all(200 <= v[1] <= 450 for v in w.values())
    o['N9'] = all(v[1] / v[0] > 1.02 for v in w.values())
    o['N11'] = sum(body(R('plain', s), 48.)['far_um'] >= 3 * body(R('plain', s), 48.)['near_um'] for s in seeds) >= 4
    if end('none'):
        o['N10'] = all(len(diff(R('plain', s), R('none', s), 48.)) <= 2 for s in seeds)
if end('directed_slow', 'none'):
    o['N12'] = all(R('directed_slow', s)['end']['counts'][1] >= R('none', s)['end']['counts'][1] for s in seeds)
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', o, 'brier', brier, 'held', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))

print('\nrun: seed arm | complete | reached | error | wall s')
for k in sorted(runs, key=lambda k: (k[1], k[0])):
    r = runs[k]
    print(k[1], k[0], '|', full(r), '|', r.get('reached'), '|', r.get('error', '')[:160].replace('\n', ' '), '|', round(r['wall']))

for t in (30., 36., 42., 48.):
    print(f'\nat t = {t:g}: seed arm | cavity pL, Pa, near um, far um | counts N,G,undecided | changed vs none | transitions | changed facing/facing, away/away | '
          'enrichment | ligand ratio vs none: all, facing, away, facing GATA6-high')
    for s in seeds:
        n = R('none', s)
        for a in ('none',) + cav:
            r = R(a, s)
            if r is None or not got(r, t):
                print(s, a, '| not reached'); continue
            row = [s, a, '|']
            if a == 'none':
                print(*row, '-', '|', cnt(r, t)); continue
            b = body(r, t)
            row += [round(b['water'] * PL, 1), None if b['pressure_pa'] is None else round(b['pressure_pa']), round(b['near_um'], 1), round(b['far_um'], 1), '|', cnt(r, t), '|']
            if n is not None and got(n, t):
                x, y, ch, f = lab(n, t), lab(r, t), diff(r, n, t), set(b['cells'])
                u, v = lig(n, t), lig(r, t)
                rat = lambda cells: round(sum(v[c] for c in cells) / sum(u[c] for c in cells), 3) if cells else None
                row += [len(ch), '|', dict(Counter(f'{x[c]}>{y[c]}' for c in ch)), '|', f'{len(ch & f)}/{len(f)}', f'{len(ch - f)}/{64 - len(f)}', '|',
                        round(rich(r, t), 3), '|', rat(list(u)), rat(list(f)), rat([c for c in u if c not in f]), rat([c for c in f if x[c] == -1])]
            print(*row)
