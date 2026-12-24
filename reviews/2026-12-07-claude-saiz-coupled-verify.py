"""Independent re-scoring of saiz-coupled-calibration-v1 (written before outcomes were read).

Shares no code with the study's scorer.  Observed fractions are rebuilt from the benchmark's cell table
(`calibration_cells.json`: calibration litters only), not from the embryo summary the scorer uses.  Prints its own
outcomes, compares them with summary.json, and prints per-litter predictions, errors and class counts over time.
"""
import glob, json, math
from collections import Counter, defaultdict
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz-coupled-calibration-v1')
SRC = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/saiz2016-stage-response/prepared/calibration_cells.json')
P = dict(S1=.85, S2=.90, S3=.03, S4=.45, S5=.93, S6=.04, S7=.05, S8=.60, S9=.85, S10=.50, S11=.50, S12=.40, S13=.60, S14=.85, S15=.03)
seeds = (1311, 1312, 1313, 1314, 1315)
avg = lambda v: sum(v) / len(v)

# ---- observations, from cells
emb = defaultdict(list)
for c in json.load(open(SRC)):
    emb[c['Embryo_ID']].append(c)
lit = defaultdict(lambda: defaultdict(list))
for e, cells in emb.items():
    c0 = cells[0]
    icm = Counter(c['Identity.km'] for c in cells if c['TE_ICM'] == 'ICM')
    n = sum(icm.values())
    lit[c0['Experiment']][c0['Treatment']].append(dict(p=icm['EPI'] / n, un=(icm['DP'] + icm['DN']) / n, total=int(c0['Cellcount']),
                                                      hours=c0['Tt_length'], regime=c0['Regime']))
obs = {}
for l, arms in lit.items():
    c, t, s = arms['Control'], arms['PD03_1'], arms['Littermate']
    obs[l] = dict(regime=c[0]['regime'], hours=float(c[0]['hours'][:-1]), control=avg([x['p'] for x in c]), treated=avg([x['p'] for x in t]),
                  start_cells=avg([x['total'] for x in s]), start_un=avg([x['un'] for x in s]))
    obs[l]['effect'] = obs[l]['treated'] - obs[l]['control']
litters = sorted(obs)
assert len(litters) == 4

# ---- declared stage and time map, rebuilt here
clock = [(9.125, 32), (9.625, 36), (10.625, 40), (11.625, 44), (12.625, 48), (13.625, 52), (14.625, 56), (15.625, 60), (16.625, 64)]


def when(n):
    if n >= 64:
        return 16.625 + 7.5 * math.log2(n / 64)
    for (a, x), (b, y) in zip(clock, clock[1:]):
        if x <= n <= y:
            return a + (b - a) * (n - x) / (y - x)


win = {}
for l in litters:
    a = round(when(obs[l]['start_cells']) / .125) * .125
    win[l] = (a, round((a + obs[l]['hours'] / 1.6) / .125) * .125)

# ---- runs
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); runs[(r['job']['arm'], r['job']['litter'], r['job']['seed'])] = r
R = lambda a, l, s: runs.get((a, l, s))


def snap(r, t):
    hit = [c for c in r['cells'] if abs(c['t'] - t) < 1e-9]
    return hit[0] if hit else None


def full(r, end):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    return (r['end']['t'] == end and r['status'] == [] and L['residual_abs'] <= 1e-5 * (L['influx'] - L['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)


def frac(r, t, which=1, inner=False):
    c = snap(r, t)
    v = [x for x, i in zip(c['labels'], c['inner']) if i or not inner]
    return v.count(which) / len(v) if v else None


last = max(b for _, b in win.values())
ok_c = {a: all(full(R(a, None, s), last) and all(snap(R(a, None, s), t) for w in win.values() for t in w) for s in seeds)
        for a in ('control', 'control_slow')}
pair = dict(block='control', half='control', block_slow='control_slow')
ok = {a: ok_c[c] and all(full(R(a, l, s), win[l][1]) and snap(R(a, l, s), win[l][1]) for l in litters for s in seeds) for a, c in pair.items()}
pred = {}
for a, c in pair.items():
    if ok[a]:
        pred[a] = {}
        for l in litters:
            pc = avg([frac(R(c, None, s), win[l][1]) for s in seeds]); pt = avg([frac(R(a, l, s), win[l][1]) for s in seeds])
            pred[a][l] = dict(c=pc, t=pt, e=pt - pc)
err = lambda a: avg([abs(pred[a][l]['e'] - obs[l]['effect']) for l in litters])
base = dict(zero=avg([abs(obs[l]['effect']) for l in litters]))
base['mean'] = avg([abs(avg([obs[m]['effect'] for m in litters if m != l]) - obs[l]['effect']) for l in litters])
dur = []
for l in litters:
    rest = [m for m in litters if m != l]
    x, y = [obs[m]['hours'] for m in rest], [obs[m]['effect'] for m in rest]
    mx, my = avg(x), avg(y)
    sxx = sum((u - mx)**2 for u in x)
    b = sum((u - mx) * (v - my) for u, v in zip(x, y)) / sxx if sxx else 0.
    dur.append(abs(max(-1., min(1., my + b * (obs[l]['hours'] - mx))) - obs[l]['effect']))
base['duration'] = avg(dur)

o = dict.fromkeys(P)
o['S1'] = len(runs) == 70 and all(ok_c.values()) and all(ok.values())
if ok_c['control']:
    und = {l: avg([frac(R('control', None, s), win[l][0], 0) for s in seeds]) for l in litters}
    o['S13'] = all(und[l] >= .5 for l in litters if obs[l]['regime'] == 'R5')
    o['S14'] = all(und[l] <= .10 for l in litters if obs[l]['regime'] == 'R3')
gate = lambda a: all(abs(pred[a][l]['c'] - obs[l]['control']) <= .10 and abs(pred[a][l]['t'] - obs[l]['treated']) <= .10
                     and abs(pred[a][l]['e'] - obs[l]['effect']) <= .10 for l in litters)
if 'block' in pred:
    p = pred['block']
    o['S2'] = all(p[l]['t'] >= .95 for l in litters)
    o['S3'] = err('block') <= .10
    o['S4'] = err('block') < base['mean']
    o['S5'] = err('block') < base['zero']
    o['S6'] = err('block') < base['duration']
    ce = [abs(p[l]['c'] - obs[l]['control']) for l in litters]
    o['S7'] = max(ce) <= .10
    o['S8'] = avg(ce) <= .10
    st = lambda g: avg([p[l]['e'] for l in litters if obs[l]['regime'] == g])
    o['S9'] = abs(st('R5') - st('R3')) <= .05
if 'half' in pred:
    o['S10'] = avg([pred['half'][l]['e'] for l in litters]) <= .10
if 'block_slow' in pred:
    o['S11'] = min(pred['block_slow'][l]['t'] for l in litters) < .95
    if 'block' in pred:
        o['S12'] = err('block_slow') < err('block')
if len(pred) == 3:
    o['S15'] = any(gate(a) for a in pred)
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', o, 'brier', brier, 'right side', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))

print('\nbaseline effect errors (points):', {k: round(100 * v, 2) for k, v in base.items()})
print('\nlitter | stage | hours | start cells | window | observed control, treated, effect | start unassigned (observed)')
for l in litters:
    x = obs[l]
    print(l, '|', x['regime'], '|', x['hours'], '|', round(x['start_cells'], 1), '|', win[l], '|', round(x['control'], 3), round(x['treated'], 3),
          round(x['effect'], 3), '|', round(x['start_un'], 3))
for a in pred:
    print(f'\narm {a}: effect error {100 * err(a):.2f} points; every arm and effect within 10 points: {gate(a)}')
    for l in litters:
        p = pred[a][l]; c = pair[a]
        inner = [avg([v for v in (frac(R(n, k, s), win[l][1], 1, True) for s in seeds) if v is not None]) for n, k in ((c, None), (a, l))]
        print(' ', l, '| predicted control, treated, effect:', round(p['c'], 3), round(p['t'], 3), round(p['e'], 3),
              '| errors:', round(p['c'] - obs[l]['control'], 3), round(p['t'] - obs[l]['treated'], 3), round(p['e'] - obs[l]['effect'], 3),
              '| inner cells only:', [round(v, 3) for v in inner],
              '| treated N/G/undecided by history:', [tuple(snap(R(a, l, s), win[l][1])['labels'].count(k) for k in (1, -1, 0)) for s in seeds])
if ok_c['control']:
    print('\nmodel state at each litter start (N/G/undecided by history) and undecided fraction:')
    for l in litters:
        print(' ', l, win[l][0], [tuple(snap(R('control', None, s), win[l][0])['labels'].count(k) for k in (1, -1, 0)) for s in seeds], round(und[l], 3))
print('\nrun | complete | reached | wall s | error')
for k in sorted(runs, key=str):
    r = runs[k]
    print(k, '|', full(r, r.get('planned_end')), '|', r.get('reached'), '|', round(r['wall']), '|', r.get('error', '')[:200].replace('\n', ' '))
