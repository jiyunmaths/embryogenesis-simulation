"""Independent re-scoring of fate-response-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and prints
class counts over time, changes against control with their direction, and the level cells read.
"""
import glob, json, statistics
from collections import Counter
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fate-response-v1')
P = dict(R1=.80, R2=.85, R3=.75, R4=.50, R5=.25, R6=.85, R7=.60, R8=.35, R9=.55, R10=.70, R11=.40, R12=.80)
T, REL = 42., 30.
seeds = (1311, 1312, 1313, 1314, 1315)
arms = ('control', 'block_late', 'half_late', 'block_pulse1', 'block_pulse6', 'add_late', 'add_pulse6', 'block_early_pulse')
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); runs[(r['job']['arm'], r['job']['seed'])] = r
R = lambda a, s: runs.get((a, s))


def snap(r, t):
    hit = [c for c in r['cells'] if abs(c['t'] - t) < 1e-9]
    return hit[0] if hit else None


def full(r):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    return (r['end']['t'] == T and r['status'] == [] and L['residual_abs'] <= 1e-5 * (L['influx'] - L['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0. and snap(r, T) is not None and snap(r, REL) is not None)


def lab(r, t=T):
    c = snap(r, t); return dict(zip(c['addresses'], c['labels']))


def cnt(r, t=T):
    v = list(lab(r, t).values()); return [v.count(1), v.count(-1), v.count(0)]


diff = lambda a, b, t=T: sum(lab(a, t)[c] != v for c, v in lab(b, t).items())
both = lambda r: cnt(r)[0] >= 8 and cnt(r)[1] >= 8
ok = lambda *names: all(full(R(a, s)) for a in names for s in seeds)
o = dict.fromkeys(P)
o['R1'] = len(runs) == 40 and all(full(r) for r in runs.values())
if ok('block_late'):
    o['R2'] = all(cnt(R('block_late', s))[0] >= 60 for s in seeds)
    if ok('control'):
        o['R12'] = all(abs(R('block_late', s)['end']['water'] / R('control', s)['end']['water'] - 1.) <= .05 for s in seeds)
if ok('add_late'):
    o['R3'] = all(cnt(R('add_late', s))[1] >= 60 for s in seeds)
if ok('half_late', 'control'):
    o['R4'] = sum(diff(R('half_late', s), R('control', s)) >= 8 for s in seeds) >= 4
if ok('block_pulse1', 'control'):
    o['R5'] = all(diff(R('block_pulse1', s), R('control', s)) <= 2 for s in seeds)
if ok('block_pulse6'):
    o['R6'] = all(cnt(R('block_pulse6', s), REL)[0] >= 60 for s in seeds)
    o['R7'] = sum(both(R('block_pulse6', s)) for s in seeds) >= 4
    if ok('control'):
        o['R8'] = sum(diff(R('block_pulse6', s), R('control', s)) <= 16 for s in seeds) >= 4
if ok('add_pulse6'):
    o['R9'] = sum(both(R('add_pulse6', s)) for s in seeds) >= 4
if ok('block_early_pulse'):
    o['R10'] = all(both(R('block_early_pulse', s)) for s in seeds)
    if ok('control'):
        o['R11'] = sum(diff(R('block_early_pulse', s), R('control', s)) <= 16 for s in seeds) >= 4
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
    hit = [s for s in r['history'] if s['t'] >= t - 1e-9]
    if not hit:
        return None
    v = hit[0]['labels']
    return f"{v.count(1)}/{v.count(-1)}/{v.count(0)}"


def own(r, t):
    c = snap(r, t)
    return None if c is None else round(statistics.fmean(v[2] for v in c['state']), 2)


times = (16., 20., 24., 24.5, 25., 26., 28., 30., 31., 32., 34., 36., 42.)
print('\nseed arm | counts at t = 42 | differs from control at 42: cells, transitions | same class as control (of 64) | water pL | mean own-site ligand at 24, 30, 42 | '
      'N/G/undecided at t =', times)
for s in seeds:
    c = R('control', s)
    for a in arms:
        r = R(a, s)
        if r is None or not r.get('history'):
            print(s, a, '| no data'); continue
        cs = [census(r, t) for t in times]
        if not full(r):
            print(s, a, '| not complete, reached', r.get('reached'), '|', cs); continue
        d = tr = None
        if full(c):
            x, y = lab(c), lab(r)
            d = sum(x[k] != y[k] for k in x); tr = dict(Counter(f'{x[k]}>{y[k]}' for k in x if x[k] != y[k]))
        print(s, a, '|', cnt(r), '|', d, tr, '|', None if d is None else 64 - d, '|', round(r['end']['water'] * 2.68, 1), '|',
              [own(r, t) for t in (24., 30., 42.)], '|', cs)
