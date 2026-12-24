"""Independent re-scoring of blastocyst-cavity-sensing-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and
prints descriptive tables.
"""
import glob, json
from collections import Counter
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-sensing-v1')
P = dict(D1=.75, D2=.90, D3=.75, D4=.65, D5=.65, D6=.55, D7=.50, D8=.85, D9=.50, D10=.45)
PL, T = 2.68, 42.
seeds = (1311, 1312, 1313, 1314, 1315)
cav = ('plain', 'even', 'face_only', 'apical', 'apical_no_uptake')
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); runs[(r['job']['arm'], r['job']['seed'])] = r
R = lambda a, s: runs.get((a, s))


def pick(rows, t):
    hit = [x for x in rows if abs(x['t'] - t) < 1e-9]
    return hit[0] if hit else None


def full(r):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    good = (r['end']['t'] == T and r['status'] == [] and L['residual_abs'] <= 1e-5 * (L['influx'] - L['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)
    if r['job']['arm'] == 'none':
        return good and r['end']['water'] == 0. and r['first'] is None
    return (good and r['end']['share'] >= .8 and len(r['end']['lead']) == 1 and str(r['end']['lead'][0])[:1] == 'B'
            and pick(r['trace'], T) is not None and pick(r['ligand'], T) is not None)


def lab(r, t=T):
    c = pick(r['cells'], t); return dict(zip(c['addresses'], c['labels']))


def own(r, t=T):
    c = pick(r['cells'], t); return {a: v[2] for a, v in zip(c['addresses'], c['state'])}


def body(r, t=T):
    return sorted(pick(r['trace'], t)['bodies'], key=lambda b: -b['water'])[0]


def cavity(r, t=T):
    b = body(r, t)
    return [x['concentration'] for x in pick(r['ligand'], t)['bodies'] if x['id'] == b['id']][0]


def rich(r, t=T):
    near = [v for a, v in own(r, t).items() if a in body(r, t)['cells']]
    return cavity(r, t) / (sum(near) / len(near))


def diff(a, b, t=T):
    x, y = lab(a, t), lab(b, t)
    assert sorted(x) == sorted(y)
    return {k for k in x if x[k] != y[k]}


def line(r, t=T):
    f, x = set(body(r, t)['cells']), lab(r, t)
    a = [v == -1 for c, v in x.items() if c in f]; b = [v == -1 for c, v in x.items() if c not in f]
    return sum(a) / len(a), (sum(b) / len(b) if b else None)


end = lambda *arms: all(full(R(a, s)) for a in arms for s in seeds)
o = dict.fromkeys(P)
o['D1'] = len(runs) == 30 and all(full(r) for r in runs.values())
small = lambda arm: all(len(diff(R(arm, s), R('none', s))) <= 2 for s in seeds)
if end('plain', 'none'):
    o['D2'] = all(len(diff(R('plain', s), R('none', s))) == 0 for s in seeds)
if end('even', 'none'):
    o['D3'] = small('even')
if end('face_only', 'none'):
    o['D4'] = small('face_only')
if end('apical', 'none'):
    o['D9'] = small('apical')
if end('apical_no_uptake'):
    o['D5'] = all(rich(R('apical_no_uptake', s)) >= 1.2 for s in seeds)
    if end('apical'):
        o['D8'] = all(rich(R('apical', s)) < rich(R('apical_no_uptake', s)) for s in seeds)
    o['D10'] = sum(b is not None and a > b for a, b in (line(R('apical_no_uptake', s)) for s in seeds)) >= 4
    if end('none'):
        D = {s: diff(R('apical_no_uptake', s), R('none', s)) for s in seeds}
        o['D6'] = sum(len(v) >= 3 for v in D.values()) >= 4
        o['D7'] = any(D.values()) and all(c in body(R('apical_no_uptake', s))['cells'] and lab(R('none', s))[c] == 1 for s in seeds for c in D[s])
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', o, 'brier', brier, 'right side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))

print('\nrun: seed arm | complete | reached | error | wall s')
for k in sorted(runs, key=lambda k: (k[1], k[0])):
    r = runs[k]
    print(k[1], k[0], '|', full(r), '|', r.get('reached'), '|', r.get('error', '')[:160].replace('\n', ' '), '|', round(r['wall']))

for t in (24., 30., 36., 42.):
    print(f'\nat t = {t:g}: seed arm | cavity pL, Pa, near um, far um | counts N,G,undecided | changed vs none | transitions | changed facing/facing, away/away | '
          'enrichment | cavity level | level read by facing cells: NANOG-high, GATA6-high (as classed without a cavity) | GATA6-high fraction facing, away')
    for s in seeds:
        n = R('none', s)
        for a in ('none',) + cav:
            r = R(a, s)
            if r is None or pick(r['cells'], t) is None or (a != 'none' and (pick(r['trace'], t) is None or pick(r['ligand'], t) is None)):
                print(s, a, '| not available'); continue
            cnt = [list(lab(r, t).values()).count(k) for k in (1, -1, 0)]
            if a == 'none':
                print(s, a, '| - |', cnt, '| mean own-site level', round(sum(own(r, t).values()) / 64, 3)); continue
            b = body(r, t); f = set(b['cells'])
            row = [s, a, '|', round(b['water'] * PL, 1), None if b['pressure_pa'] is None else round(b['pressure_pa']), round(b['near_um'], 1), round(b['far_um'], 1), '|', cnt, '|']
            if n is not None and pick(n['cells'], t) is not None:
                x, y, ch = lab(n, t), lab(r, t), diff(r, n, t)
                read = dict(zip(pick(r['cells'], t)['addresses'], pick(r['ligand'], t)['read']))
                m = lambda cells: round(sum(read[c] for c in cells) / len(cells), 3) if cells else None
                g = line(r, t)
                row += [len(ch), '|', dict(Counter(f'{x[c]}>{y[c]}' for c in ch)), '|', f'{len(ch & f)}/{len(f)}', f'{len(ch - f)}/{64 - len(f)}', '|',
                        round(rich(r, t), 3), '|', round(cavity(r, t), 3), '|', m([c for c in f if x[c] == 1]), m([c for c in f if x[c] == -1]), '|',
                        round(g[0], 3), None if g[1] is None else round(g[1], 3)]
            print(*row)
