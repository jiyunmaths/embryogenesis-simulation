"""Independent re-scoring of early-cavity-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and prints
each run's timing, fates, cavity and comparisons between arms.
"""
import glob, json
from collections import Counter
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/early-cavity-v1')
P = dict(E1=.50, E2=.60, E3=.45, E4=.70, E5=.70, E6=.40, E7=.85, E8=.40, E9=.60, E10=.70)
T = 30.
seeds = (1311, 1312, 1313, 1314, 1315)
arms = ('base', 'early_none', 'early', 'early_sink', 'early_sensing')
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); runs[(r['job']['arm'], r['job']['seed'])] = r
R = lambda a, s: runs.get((a, s))


def full(r):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    good = (r['end']['t'] == T and r['status'] == [] and L['residual_abs'] <= 1e-5 * (L['influx'] - L['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0. and any(abs(c['t'] - T) < 1e-9 for c in r['cells']))
    return good and (r['job']['arm'] != 'early_none' or (r['end']['water'] == 0. and r['first'] is None))


def lab(r, t=T):
    c = [c for c in r['cells'] if abs(c['t'] - t) < 1e-9][0]; return dict(zip(c['addresses'], c['labels']))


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


def body(r, t=T):
    row = [x for x in r['trace'] if abs(x['t'] - t) < 1e-9]
    if not row or len(r['end']['lead']) != 1 or str(r['end']['lead'][0])[:1] != 'B' or r['end']['share'] < .8:
        return None
    return sorted(row[0]['bodies'], key=lambda b: -b['water'])[0]


def excess(r):
    b = body(r)
    if b is None:
        return 0.
    x = lab(r); f = set(b['cells'])
    a = [v == -1 for c, v in x.items() if c in f]; o = [v == -1 for c, v in x.items() if c not in f]
    return sum(a) / len(a) - sum(o) / len(o) if a and o else 0.


opened = lambda r: None if r['first'] is None else r['first']['t']
late = lambda r: opened(r) is not None and settled(r) >= opened(r)
two = lambda r: r['end']['counts'][0] >= 8 and r['end']['counts'][1] >= 8
diff = lambda a, b: sum(lab(a)[c] != v for c, v in lab(b).items())
ok = lambda *names: all(full(R(a, s)) for a in names for s in seeds)
o = dict.fromkeys(P)
o['E1'] = len(runs) == 25 and all(full(r) for r in runs.values())
if ok('early'):
    E = [R('early', s) for s in seeds]
    o['E2'] = sum(late(r) for r in E) >= 3
    o['E7'] = all(two(r) for r in E)
    o['E8'] = sum(excess(r) > 0. for r in E) >= 4
    o['E10'] = sum(body(r) is not None for r in E) >= 4
if ok('early', 'early_none'):
    o['E3'] = all(diff(R('early', s), R('early_none', s)) <= 2 for s in seeds)
if ok('early_sink', 'early_none'):
    o['E4'] = sum(diff(R('early_sink', s), R('early_none', s)) >= 8 for s in seeds) >= 4
    o['E5'] = sum(R('early_sink', s)['end']['counts'][1] < R('early_none', s)['end']['counts'][1] for s in seeds) >= 4
if ok('early_sensing', 'early'):
    o['E6'] = all(diff(R('early_sensing', s), R('early', s)) <= 2 for s in seeds)
if ok('base', 'early_none'):
    o['E9'] = all(diff(R('early_none', s), R('base', s)) <= 2 for s in seeds)
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', o, 'brier', brier, 'right side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))

print('\nrun: seed arm | complete | reached | error | wall s')
for k in sorted(runs, key=lambda k: (k[1], k[0])):
    r = runs[k]
    print(k[1], k[0], '|', full(r), '|', r.get('reached'), '|', r.get('error', '')[:200].replace('\n', ' '), '|', round(r['wall']))


def census(r, t):
    snap = [s for s in r['history'] if s['t'] >= t - 1e-9]
    if not snap:
        return None
    v = snap[0]['labels']
    return f"{v.count(1)}/{v.count(-1)}/{v.count(0)}"


def events(r):
    return dict(Counter(e['event'] for e in r.get('body_log', [])))


print('\nat t = 30: seed arm | counts N,G,undecided | fates settled at | first opening | undecided fraction at opening | differs from early_none: cells, transitions | '
      'water pL | one cavity, cells facing, near um, far um | lining excess | cavity ligand / facing cells | body events | N/G/undecided at t = 10, 12, 14, 16, 20')
for s in seeds:
    none = R('early_none', s)
    for a in arms:
        r = R(a, s)
        if r is None or not r.get('history'):
            print(s, a, '| no data'); continue
        times = [census(r, t) for t in (10., 12., 14., 16., 20.)]
        if not full(r):
            print(s, a, '| not complete, reached', r.get('reached'), '| first opening', None if r.get('first') is None else r['first']['t'], '|', events(r), '|', times); continue
        b = body(r)
        und = None
        if opened(r) is not None:
            snap = [x for x in r['history'] if x['t'] >= opened(r) - 1e-9][0]
            und = round(snap['labels'].count(0) / len(snap['labels']), 2)
        d = tr = None
        if full(none):
            x, y = lab(none), lab(r)
            d = sum(x[c] != y[c] for c in x); tr = dict(Counter(f'{x[c]}>{y[c]}' for c in x if x[c] != y[c]))
        rich = None
        lig = [x for x in r.get('ligand', []) if abs(x['t'] - T) < 1e-9]
        if b is not None and lig:
            cells = [c for c in r['cells'] if abs(c['t'] - T) < 1e-9][0]
            own = {a_: v[2] for a_, v in zip(cells['addresses'], cells['state'])}
            near = [own[c] for c in b['cells']]
            cav = [q['concentration'] for q in lig[0]['bodies'] if q['id'] == b['id']]
            rich = round(cav[0] / (sum(near) / len(near)), 3) if cav else None
        print(s, a, '|', r['end']['counts'], '|', settled(r), '|', None if opened(r) is None else round(opened(r), 2), '|', und, '|', d, tr, '|',
              round(r['end']['water'] * 2.68, 1), '|', b is not None, None if b is None else len(b['cells']), None if b is None else round(b['near_um'], 1),
              None if b is None else round(b['far_um'], 1), '|', round(excess(r), 3), '|', rich, '|', events(r), '|', times)
