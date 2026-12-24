"""Independent re-scoring of blastocyst-cavity-ligand-compartment-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and
prints descriptive tables.
"""
import glob, json
from collections import Counter
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-ligand-compartment-v1')
P = dict(C1=.70, C2=.90, C3=.55, C4=.60, C5=.70, C6=.55, C7=.65, C8=.65, C9=.55, C10=.70)
PL = 2.68
seeds = (1311, 1312, 1313, 1314, 1315)
before = dict(zip(seeds, (16, 24, 10, 10, 9)))
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); j = r['job']; runs[(j['arm'], j['seed'], j['dt'])] = r


def ok(r):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    good = (r['end']['t'] == 30. and r['status'] == [] and L['residual_abs'] <= 1e-5 * (L['influx'] - L['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)
    arm = r['job']['arm']
    if arm == 'none':
        return good and r['end']['water'] == 0. and r['first'] is None
    good = good and r['end']['share'] >= .8 and len(r['end']['lead']) == 1 and str(r['end']['lead'][0])[:1] == 'B'
    c = r['cavity_ligand']
    return good and (c is None if arm == 'capacity' else (c is not None and c['t'] == 30. and len(c['bodies']) == 1))


def lab(r):
    c = r['cells'][-1]
    return dict(zip(c['addresses'], c['labels']))


def lig(r):
    c = r['cells'][-1]
    return {a: v[2] for a, v in zip(c['addresses'], c['state'])}


def diff(a, b):
    x, y = lab(a), lab(b)
    assert sorted(x) == sorted(y)
    return {k for k in x if x[k] != y[k]}


def face(r):
    return set(sorted(r['trace'][-1]['bodies'], key=lambda b: -b['water'])[0]['cells'])


mean = lambda d: sum(d.values()) / len(d)
R = lambda arm, s, d=.125: runs.get((arm, s, d))
good = lambda arm, d=.125: all(ok(R(arm, s, d)) for s in seeds)
o = dict.fromkeys(P)
o['C1'] = len(runs) == 30 and all(ok(r) for r in runs.values())
N = {a: {s: len(diff(R(a, s), R('none', s))) for s in seeds} for a in ('capacity', 'stable', 'partial', 'decaying') if good(a) and good('none')}
if 'capacity' in N:
    o['C2'] = N['capacity'] == before
if 'stable' in N:
    o['C3'] = max(N['stable'].values()) <= 2
    o['C8'] = min(mean(lig(R('stable', s))) / mean(lig(R('none', s))) for s in seeds) >= .9
    o['C9'] = True
    for s in seeds:
        r = R('stable', s)
        near = [v for a, v in lig(r).items() if a in face(r)]
        o['C9'] = o['C9'] and min(near) <= r['cavity_ligand']['bodies'][0]['concentration'] <= max(near)
if 'decaying' in N:
    o['C4'] = sum(v >= 3 for v in N['decaying'].values()) >= 4
    origin = [lab(R('none', s))[c] for s in seeds for c in diff(R('decaying', s), R('none', s))]
    o['C7'] = len(origin) > 0 and set(origin) == {-1}
    if 'capacity' in N:
        o['C5'] = all(N['decaying'][s] < N['capacity'][s] for s in seeds)
    if 'stable' in N and 'partial' in N:
        o['C6'] = all(N['stable'][s] <= N['partial'][s] <= N['decaying'][s] for s in seeds)
if 'stable' in N and good('stable', .0625):
    o['C10'] = all(abs(len(diff(R('stable', s, .0625), R('none', s))) - N['stable'][s]) <= 1 for s in seeds)
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', o, 'brier', brier, 'held', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))

print('\nrun: seed dt arm | valid | end pL | counts N,G,undecided | cells changed vs none | transitions none>arm | changed facing/facing, away/away | '
      'mean ligand ratio all, facing, away | cavity ligand concentration (facing cells min, mean, max) | wall s')
for k in sorted(runs, key=lambda k: (k[1], -k[2], k[0])):
    r = runs[k]
    if 'error' in r:
        print(k[1], k[2], k[0], 'ERROR', r['error'][:300]); continue
    n = R('none', k[1])
    row = [k[1], k[2], k[0], '|', ok(r), '|', round(r['end']['water'] * PL, 2), '|', r['end']['counts'], '|']
    if k[0] != 'none' and n is not None and 'error' not in n:
        x, y, ch, f = lab(n), lab(r), diff(r, n), face(r)
        a, b = lig(n), lig(r)
        rat = lambda cells: round(sum(b[c] for c in cells) / sum(a[c] for c in cells), 3) if cells else None
        near = [b[c] for c in f]
        c = r['cavity_ligand']
        row += [len(ch), '|', dict(Counter(f'{x[c]}>{y[c]}' for c in ch)), '|', f'{len(ch & f)}/{len(f)}', f'{len(ch - f)}/{64 - len(f)}', '|',
                rat(list(a)), rat(list(f)), rat([c for c in a if c not in f]), '|',
                (round(c['bodies'][0]['concentration'], 3) if c else None, (round(min(near), 3), round(sum(near) / len(near), 3), round(max(near), 3))), '|']
    else:
        row += [round(mean(lig(r)), 4), '|']
    print(*row, round(r['wall']))
