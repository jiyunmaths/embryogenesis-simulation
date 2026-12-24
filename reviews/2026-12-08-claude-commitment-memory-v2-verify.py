"""Independent re-scoring of commitment-memory-v2 (written before its outcomes were read; version 1 was known).

Shares no code with the study's scorer or with the earlier Saiz runner.  Observed fractions come from the benchmark's
calibration cell table.  Later stages are model predictions only; no later outcome is read.
"""
import glob, json, math
from collections import Counter, defaultdict
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-memory-v2')
OLD = OUT.parent / 'commitment-memory-v1'
SRC = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/prepared/calibration_cells.json')
P = dict(C1=.85, C2=.92, C3=.93, C4=.95, C5=.03, C6=.97, C7=.01, C8=.93, C9=.03, C10=.60, C11=.95, C12=.97, R1=.90)
seeds, variants = (1311, 1312, 1313, 1314, 1315), ('m4', 'm8', 'm16')
avg = lambda v: sum(v) / len(v)

emb = defaultdict(list)
for c in json.load(open(SRC)):
    emb[c['Embryo_ID']].append(c)
lit = defaultdict(lambda: defaultdict(list))
for e, cells in emb.items():
    c0 = cells[0]
    icm = Counter(c['Identity.km'] for c in cells if c['TE_ICM'] == 'ICM')
    lit[c0['Experiment']][c0['Treatment']].append(dict(p=icm['EPI'] / sum(icm.values()), total=int(c0['Cellcount']),
                                                      hours=float(c0['Tt_length'][:-1]) if c0['Tt_length'] != 'NA' else None, regime=c0['Regime']))
obs = {}
for l, arms in lit.items():
    c, t = arms['Control'], arms['PD03_1']
    obs[l] = dict(regime=c[0]['regime'], hours=c[0]['hours'], control=avg([x['p'] for x in c]), treated=avg([x['p'] for x in t]),
                  cells=avg([x['total'] for x in arms['Littermate']]))
    obs[l]['effect'] = obs[l]['treated'] - obs[l]['control']
litters = sorted(obs)
stages = {l: (obs[l]['hours'], obs[l]['cells']) for l in litters}
stages.update(late_R4=(20., 104.), late_R6=(15., 140.))
clock = [(9.125, 32), (9.625, 36), (10.625, 40), (11.625, 44), (12.625, 48), (13.625, 52), (14.625, 56), (15.625, 60), (16.625, 64)]


def when(n):
    if n >= 64:
        return 16.625 + 7.5 * math.log2(n / 64)
    for (a, x), (b, y) in zip(clock, clock[1:]):
        if x <= n <= y:
            return a + (b - a) * (n - x) / (y - x)


win = {}
for s, (hours, n) in stages.items():
    a = round(when(n) / .125) * .125
    win[s] = (a, round((a + hours / 1.6) / .125) * .125)
last = max(t for w in win.values() for t in w)

runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); runs[(r['job']['variant'], r['job']['stage'], r['job']['seed'])] = r
R = lambda v, s, k: runs.get((v, s, k))


def snap(r, t):
    hit = [c for c in r['cells'] if abs(c['t'] - t) < 1e-9]
    return hit[0] if hit else None


def full(r, end):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    return (r['end']['t'] == end and r['status'] == [] and L['residual_abs'] <= 1e-5 * (L['influx'] - L['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0. and snap(r, end) is not None)


high = lambda r, t: snap(r, t)['labels'].count(1) / len(snap(r, t)['labels'])
ok = {v: all(full(R(v, None, k), last) and all(snap(R(v, None, k), t) for w in win.values() for t in w) for k in seeds)
      and all(full(R(v, s, k), win[s][1]) for s in stages for k in seeds) for v in variants}
pred = {v: {s: dict(c=avg([high(R(v, None, k), win[s][1]) for k in seeds]), t=avg([high(R(v, s, k), win[s][1]) for k in seeds]))
            for s in stages} for v in variants if ok[v]}
for v in pred:
    for s in pred[v]:
        pred[v][s]['e'] = pred[v][s]['t'] - pred[v][s]['c']
err = lambda v: avg([abs(pred[v][l]['e'] - obs[l]['effect']) for l in litters])
b_mean = avg([abs(avg([obs[m]['effect'] for m in litters if m != l]) - obs[l]['effect']) for l in litters])
dur = []
for l in litters:
    rest = [m for m in litters if m != l]
    x, y = [obs[m]['hours'] for m in rest], [obs[m]['effect'] for m in rest]
    mx, my = avg(x), avg(y)
    sxx = sum((u - mx)**2 for u in x)
    b = sum((u - mx) * (w - my) for u, w in zip(x, y)) / sxx if sxx else 0.
    dur.append(abs(max(-1., min(1., my + b * (obs[l]['hours'] - mx))) - obs[l]['effect']))
b_dur = avg(dur)
r3 = [l for l in litters if obs[l]['regime'] == 'R3']
gate = lambda v: all(abs(pred[v][l]['c'] - obs[l]['control']) <= .10 and abs(pred[v][l]['t'] - obs[l]['treated']) <= .10
                     and abs(pred[v][l]['e'] - obs[l]['effect']) <= .10 for l in litters)

o = dict.fromkeys(P)
o['C1'] = len(runs) == 105 and all(ok.values())
chosen = None
if all(ok.values()):
    o['C2'] = all(abs(avg([high(R(v, None, k), last) for k in seeds]) - .475) <= .05 for v in variants)
    o['C7'] = any(gate(v) for v in variants)
    errs, chosen = [], {}
    for l in litters:
        rest = [m for m in litters if m != l]
        best = min(variants, key=lambda v: sum((pred[v][m]['e'] - obs[m]['effect'])**2 for m in rest))
        chosen[l] = best
        errs.append(abs(pred[best][l]['e'] - obs[l]['effect']))
    o['C8'], o['C9'] = avg(errs) < b_mean, avg(errs) < b_dur
    o['C10'] = any(pred[v][l]['c'] + .05 < pred[v][l]['t'] < .95 for v in variants for l in r3)
if 'm4' in pred:
    p = pred['m4']
    o['C3'] = all(abs(p[l]['e']) <= .05 for l in r3)
    o['C4'], o['C5'] = err('m4') < b_mean, err('m4') < b_dur
    o['C11'] = all(abs(p[s]['e']) <= .05 for s in ('late_R4', 'late_R6'))
    o['C12'] = p['072814_R3P']['t'] >= .95
if 'm16' in pred:
    o['C6'] = all(pred['m16'][l]['t'] >= .95 for l in r3)
# R1: every run version 1 completed is reproduced (labels at every snapshot; cells at every mark)
before = {}
for f in glob.glob(str(OLD / 'runs' / '*.json')):
    r = json.load(open(f)); before[(r['job']['variant'], r['job']['stage'], r['job']['seed'])] = r
sig = lambda r: ([(h['t'], h['labels']) for h in r['history']], [(c['t'], c['addresses'], c['labels']) for c in r['cells']])
kept = [k for k, r in before.items() if full(r, r.get('planned_end'))]
differ = sorted(str(k) for k in kept if k not in runs or sig(runs[k]) != sig(before[k]))
o['R1'] = (not differ) if kept else None
print('replication: compared', len(kept), 'differ', differ)
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', o, 'brier', brier, 'right side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))
print('baselines (points): others mean %.2f, hours %.2f' % (100 * b_mean, 100 * b_dur), '| variant chosen without each litter:', chosen)
if chosen:
    print('error of the chosen-without-litter predictor: %.2f points' % (100 * avg(errs)))
for v in pred:
    print(f'\nvariant {v}: effect error {100 * err(v):.2f} points; all within 10 points: {gate(v)}')
    for s in stages:
        p = pred[v][s]
        ob = obs.get(s)
        note = ('| observed %.3f %.3f %.3f | errors %+.3f %+.3f %+.3f' % (ob['control'], ob['treated'], ob['effect'], p['c'] - ob['control'],
                                                                         p['t'] - ob['treated'], p['e'] - ob['effect'])) if ob else '| frozen prediction, not scored'
        tr = [tuple(snap(R(v, s, k), win[s][1])['labels'].count(x) for x in (1, -1, 0)) for k in seeds]
        mem = []
        for k in seeds:
            c = snap(R(v, None, k), win[s][0]); m = [x for x in R(v, None, k)['memory'] if abs(x['t'] - win[s][0]) < 1e-9][0]['memory']
            g = sorted(x for lab, x in zip(c['labels'], m) if lab == -1)
            mem.append((round(g[0], 2), round(g[len(g) // 2], 2), round(g[-1], 2)) if g else None)
        print(' ', s, win[s], '| predicted control, treated, effect: %.3f %.3f %.3f' % (p['c'], p['t'], p['e']), note,
              '| treated N/G/undecided:', tr, '| memory of GATA6-high cells at start (min, median, max):', mem)
print('\nrun | complete | reached | wall s | error')
for k in sorted(runs, key=str):
    r = runs[k]
    print(k, '|', full(r, r.get('planned_end')), '|', r.get('reached'), '|', round(r['wall']), '|', r.get('error', '')[:200].replace('\n', ' '))
