"""Independent re-scoring of commitment-graded-v1 (written before outcomes were read).

Shares no code with the study's scorer or with the earlier Saiz runner.  Observed fractions come from the benchmark's
calibration cell table.  Later stages are model predictions only; no later outcome is read.
"""
import glob, json, math
from collections import Counter, defaultdict
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/commitment-graded-v1')
SRC = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/prepared/calibration_cells.json')
P = dict(G1=.85, G2=.85, G3=.65, G4=.75, G5=.02, G6=.65, G7=.55, G8=.60, G9=.70, G10=.50, G11=.50, G12=.75)
seeds, variants = (1311, 1312, 1313, 1314, 1315), ('s07', 's15', 'w15', 's15n')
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


share = lambda r, t, lab: snap(r, t)['labels'].count(lab) / len(snap(r, t)['labels'])
ok = {v: all(full(R(v, None, k), last) and all(snap(R(v, None, k), t) for w in win.values() for t in w) for k in seeds)
      and all(full(R(v, s, k), win[s][1]) for s in stages for k in seeds) for v in variants}
pred = {v: {s: dict(c=avg([share(R(v, None, k), win[s][1], 1) for k in seeds]), t=avg([share(R(v, s, k), win[s][1], 1) for k in seeds]),
                    u=avg([share(R(v, None, k), win[s][0], 0) for k in seeds]))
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
by_cells = sorted(litters, key=lambda l: obs[l]['cells'])
early, mid = by_cells[0], by_cells[1]
gate = lambda v: all(abs(pred[v][l]['c'] - obs[l]['control']) <= .10 and abs(pred[v][l]['t'] - obs[l]['treated']) <= .10
                     and abs(pred[v][l]['e'] - obs[l]['effect']) <= .10 for l in litters)
BEST = .1443146294506835

o = dict.fromkeys(P)
o['G1'] = len(runs) == 140 and all(ok.values())
chosen = None
if all(ok.values()):
    o['G2'] = all(abs(avg([share(R(v, None, k), last, 1) for k in seeds]) - .475) <= .05 for v in variants)
    o['G5'] = any(gate(v) for v in variants)
    errs, chosen = [], {}
    for l in litters:
        rest = [m for m in litters if m != l]
        best = min(variants, key=lambda v: sum((pred[v][m]['e'] - obs[m]['effect'])**2 for m in rest))
        chosen[l] = best
        errs.append(abs(pred[best][l]['e'] - obs[l]['effect']))
    o['G7'] = avg(errs) < b_dur
    o['G8'] = all(pred[v][l]['c'] + .05 < pred[v][l]['t'] < .95 for v in variants for l in r3)
if 's15' in pred:
    o['G3'], o['G4'] = err('s15') < b_dur, err('s15') < BEST
    o['G9'] = pred['s15'][mid]['t'] < .95
    o['G12'] = pred['s15']['late_R6']['e'] < .15
if 's07' in pred:
    o['G6'] = err('s07') < BEST
if 's15' in pred and 's15n' in pred:
    o['G10'] = pred['s15'][early]['u'] - pred['s15n'][early]['u'] >= .2
    o['G11'] = all(abs(pred['s15n'][l]['t'] - pred['s15'][l]['t']) <= .05 for l in litters)
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', o, 'brier', brier, 'right side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))
print('baselines (points): others mean %.2f, hours %.2f, best without spread %.2f' % (100 * b_mean, 100 * b_dur, 100 * BEST),
      '| variant chosen without each litter:', chosen)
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
        print(' ', s, win[s], '| undecided at start %.3f' % p['u'], '| predicted control, treated, effect: %.3f %.3f %.3f' % (p['c'], p['t'], p['e']),
              note, '| treated N/G/undecided:', tr)
print('\nrun | complete | reached | wall s | error')
for k in sorted(runs, key=str):
    r = runs[k]
    print(k, '|', full(r, r.get('planned_end')), '|', r.get('reached'), '|', round(r['wall']), '|', r.get('error', '')[:200].replace('\n', ' '))
