"""Independent re-scoring of fate-timing-screen-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and prints
each run's timing and the fraction of undecided cells over time.
"""
import glob, json, statistics
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/fate-timing-screen-v1')
P = dict(T1=.80, T2=.90, T3=.65, T4=.70, T5=.70, T6=.55, T7=.70, T8=.80, T9=.25, T10=.30, T12=.60)
T = 30.
seeds = (1311, 1312, 1313, 1314, 1315)
arms = ('base', 'cue_weak', 'cue_none', 'exchange_03', 'exchange_01', 'slow_genes', 'seal_gate', 'leak')
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); runs[(r['job']['arm'], r['job']['seed'])] = r
R = lambda a, s: runs.get((a, s))


def full(r):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    return (r['end']['t'] == T and r['status'] == [] and L['residual_abs'] <= 1e-5 * (L['influx'] - L['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0. and any(abs(c['t'] - T) < 1e-9 for c in r['cells']))


def lab(r):
    c = [c for c in r['cells'] if abs(c['t'] - T) < 1e-9][0]; return dict(zip(c['addresses'], c['labels']))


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


opened = lambda r: None if r['first'] is None else r['first']['t']
two = lambda r: r['end']['counts'][0] >= 8 and r['end']['counts'][1] >= 8
late = lambda r: opened(r) is not None and settled(r) >= opened(r)
win = lambda r: two(r) and late(r)
ok = lambda *names: all(full(R(a, s)) for a in names for s in seeds)
n = lambda arm, f: sum(bool(f(R(arm, s))) for s in seeds)
after = lambda arm, by: sum(settled(R(arm, s)) > settled(R('base', s)) and settled(R(arm, s)) >= settled(R('base', s)) + by for s in seeds)

o = dict.fromkeys(P)
o['T1'] = len(runs) == 40 and all(full(r) for r in runs.values())
if ok('base'):
    o['T2'] = all(two(R('base', s)) and not late(R('base', s)) for s in seeds)
    if ok('cue_weak'):
        o['T3'] = after('cue_weak', .5) >= 4
    if ok('exchange_03'):
        o['T5'] = after('exchange_03', 0.) >= 4
    if ok('seal_gate'):
        o['T8'] = after('seal_gate', 0.) == 5
if ok('cue_none'):
    o['T4'] = n('cue_none', late) == 0
if ok('exchange_01'):
    o['T6'] = n('exchange_01', two) <= 1
if ok('slow_genes'):
    o['T7'] = n('slow_genes', two) == 0
if ok('seal_gate'):
    o['T9'] = n('seal_gate', win) >= 3
if ok('leak'):
    o['T10'] = n('leak', win) >= 3
variants = arms[1:]
if ok(*variants):
    o['T12'] = all(n(a, win) < 4 for a in variants)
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


print('\nat t = 30: seed arm | counts N,G,undecided | fates settled at | first opening | settled at or after opening | two fates | '
      'cells differing from base | water pL | N/G/undecided at t = 8, 12, 16, 20, 24')
for s in seeds:
    for a in arms:
        r = R(a, s)
        if r is None or not r.get('history'):
            print(s, a, '| no data'); continue
        times = [census(r, t) for t in (8., 12., 16., 20., 24.)]
        if not full(r):
            print(s, a, '| not complete, reached', r.get('reached'), '| first opening', None if r.get('first') is None else r['first']['t'], '|', times); continue
        b = R('base', s)
        d = sum(lab(r)[c] != v for c, v in lab(b).items()) if full(b) else None
        print(s, a, '|', r['end']['counts'], '|', settled(r), '|', None if opened(r) is None else round(opened(r), 2), '|', late(r), '|', two(r), '|', d, '|',
              round(r['end']['water'] * 2.68, 1), '|', times)

print('\nper arm (complete runs): arm | runs | median settled | median opening | settled at or after opening | two fates | both')
for a in arms:
    rs = [R(a, s) for s in seeds if full(R(a, s))]
    if rs:
        op = [opened(r) for r in rs if opened(r) is not None]
        print(a, '|', len(rs), '|', statistics.median(settled(r) for r in rs), '|', round(statistics.median(op), 2) if op else None, '|',
              sum(late(r) for r in rs), '|', sum(two(r) for r in rs), '|', sum(win(r) for r in rs))
