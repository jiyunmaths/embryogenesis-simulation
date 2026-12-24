"""Independent re-scoring of coupled-objectives-scorecard-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and prints
the scorecard of every run and the link-removal matrix.
"""
import glob, json, statistics
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/coupled-objectives-scorecard-v1')
P = dict(C1=.60, C2=.85, C3=.75, C4=.80, C5=.70, C6=.70, C7=.85, C8=.70, C9=.70, C10=.70, C11=.70, C12=.70, C13=.60, C14=.70, C15=.70)
PL, T = 2.68, 42.
seeds = (1311, 1312, 1313, 1314, 1315, 1317, 1318, 1319, 1320, 1321)
arms = ('full', 'no_cavity', 'no_fate_feedback', 'isolated', 'mixed')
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
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0. and pick(r['cells'], T) is not None)
    return good and (r['job']['arm'] != 'no_cavity' or (r['end']['water'] == 0. and r['first'] is None))


def lab(r):
    c = pick(r['cells'], T); return dict(zip(c['addresses'], c['labels']))


def lig(r):
    c = pick(r['cells'], T); return {a: v[2] for a, v in zip(c['addresses'], c['state'])}


def body(r):
    row = pick(r['trace'], T)
    if row is None or len(r['end']['lead']) != 1 or str(r['end']['lead'][0])[:1] != 'B' or r['end']['share'] < .8:
        return None
    return sorted(row['bodies'], key=lambda b: -b['water'])[0]


def side(r):
    b = body(r); return b is not None and b['near_um'] <= 8. and b['far_um'] >= 20.


def excess(r):
    b = body(r)
    if b is None:
        return 0.
    x = lab(r); f = set(b['cells'])
    a = [v == -1 for c, v in x.items() if c in f]; o = [v == -1 for c, v in x.items() if c not in f]
    return sum(a) / len(a) - sum(o) / len(o) if a and o else 0.


def settled(r):
    end = lab(r); t = None
    for snap in r['history'][::-1]:
        now = dict(zip(snap['addresses'], snap['labels']))
        ok = 0
        for c, v in end.items():
            anc = [a for a in now if c[:len(a)] == a]
            assert len(anc) == 1
            ok += now[anc[0]] == v
        if ok < .9 * len(end):
            return t
        t = snap['t']
    return t


def clones(r):
    x = lab(r); n = 0
    for pre in {c[:3] for c in x}:
        kinds = {v for c, v in x.items() if c[:3] == pre}
        n += (1 in kinds and -1 in kinds)
    return n


def gap(r):
    x, f = lab(r), lig(r)
    a = [f[c] for c in x if x[c] == 1]; b = [f[c] for c in x if x[c] == -1]
    return statistics.fmean(a) - statistics.fmean(b) if a and b else None


def moved(a, b):
    x, y = lab(a), lab(b); assert sorted(x) == sorted(y)
    return sum(x[c] != y[c] for c in x)


def shift(a, b):
    x, y = lig(a), lig(b)
    return statistics.median(abs(x[c] / y[c] - 1.) for c in x)


def ratio(a, b):
    return a['end']['water'] / b['end']['water'] if b['end']['water'] > 0. else None


def pair(r):
    return None if r['first'] is None else sorted(r['first']['pair'])


ok = lambda *names: all(full(R(a, s)) for a in names for s in seeds)
o = dict.fromkeys(P)
o['C1'] = len(runs) == 50 and all(full(r) for r in runs.values())
if ok('full'):
    F = [R('full', s) for s in seeds]
    o['C2'] = all(r['end']['counts'][0] >= 8 and r['end']['counts'][1] >= 8 for r in F)
    o['C3'] = sum(side(r) for r in F) >= 8
    o['C4'] = sum(settled(r) is not None and r['first'] is not None and settled(r) < r['first']['t'] for r in F) >= 8
    o['C5'] = sum(clones(r) == 0 for r in F) >= 8
    o['C6'] = sum(excess(r) > 0. for r in F) >= 7
    o['C15'] = all(gap(r) is not None and gap(r) > 0. for r in F)
within = lambda arm: all(ratio(R(arm, s), R('full', s)) is not None and abs(ratio(R(arm, s), R('full', s)) - 1.) <= .10 for s in seeds)
if ok('full', 'no_cavity'):
    o['C7'] = all(moved(R('no_cavity', s), R('full', s)) == 0 for s in seeds)
if ok('full', 'no_fate_feedback'):
    o['C8'] = sum(pair(R('no_fate_feedback', s)) != pair(R('full', s)) for s in seeds) >= 7
    o['C9'] = all(moved(R('no_fate_feedback', s), R('full', s)) <= 2 for s in seeds)
    o['C10'] = statistics.fmean(excess(R('no_fate_feedback', s)) for s in seeds) < statistics.fmean(excess(R('full', s)) for s in seeds)
    o['C14'] = within('no_fate_feedback')
if ok('full', 'isolated'):
    o['C11'] = sum(moved(R('isolated', s), R('full', s)) >= 8 for s in seeds) >= 8
if ok('full', 'mixed'):
    o['C12'] = sum(moved(R('mixed', s), R('full', s)) >= 8 for s in seeds) >= 8
if ok('full', 'isolated', 'mixed'):
    o['C13'] = within('isolated') and within('mixed')
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', o, 'brier', brier, 'right side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))

print('\nrun: seed arm | complete | reached | error | wall s')
for k in sorted(runs, key=lambda k: (k[1], k[0])):
    r = runs[k]
    print(k[1], k[0], '|', full(r), '|', r.get('reached'), '|', r.get('error', '')[:160].replace('\n', ' '), '|', round(r['wall']))

print('\nscorecard at t = 42: seed arm | counts N,G,undecided | fates settled at t | mixed clones of 8 | mean ligand, N-high minus G-high | '
      'first opening t, contact | water pL | one cavity, to one side, near um, far um | lining excess')
rnd = lambda v, k=3: None if v is None else round(v, k)
for s in seeds:
    for a in arms:
        r = R(a, s)
        if not full(r):
            print(s, a, '| not complete'); continue
        b = body(r)
        print(s, a, '|', r['end']['counts'], '|', settled(r), '|', clones(r), '|', rnd(statistics.fmean(lig(r).values())), rnd(gap(r)), '|',
              None if r['first'] is None else (round(r['first']['t'], 3), pair(r)), '|', round(r['end']['water'] * PL, 1), '|',
              b is not None, side(r), None if b is None else round(b['near_um'], 1), None if b is None else round(b['far_um'], 1), '|', rnd(excess(r)))

print('\nlink removal against `full`, same history: seed arm | cells changed | median ligand shift | water ratio | same first contact | same facing cells (Jaccard)')
for s in seeds:
    for a in arms[1:]:
        r, f = R(a, s), R('full', s)
        if not (full(r) and full(f)):
            print(s, a, '| not available'); continue
        x, y = body(r), body(f)
        jac = None if x is None or y is None else round(len(set(x['cells']) & set(y['cells'])) / len(set(x['cells']) | set(y['cells'])), 2)
        print(s, a, '|', moved(r, f), '|', round(shift(r, f), 4), '|', rnd(ratio(r, f)), '|', pair(r) == pair(f), '|', jac)

print('\nmatrix (median over histories): arm | cells changed | ligand shift | |water ratio - 1| | histories with a different first contact')
for a in arms[1:]:
    if ok('full', a):
        w = [ratio(R(a, s), R('full', s)) for s in seeds]
        print(a, '|', statistics.median(moved(R(a, s), R('full', s)) for s in seeds), '|',
              round(statistics.median(shift(R(a, s), R('full', s)) for s in seeds), 4), '|',
              round(statistics.median(abs(v - 1.) for v in w if v is not None), 4) if any(v is not None for v in w) else None, '|',
              sum(pair(R(a, s)) != pair(R('full', s)) for s in seeds))
