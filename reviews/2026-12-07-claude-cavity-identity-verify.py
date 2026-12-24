"""Independent re-scoring of blastocyst-cavity-identity-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and
prints descriptive tables.
"""
import glob, json
from collections import Counter
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-cavity-identity-v1')
P = dict(I1=.80, I2=.70, I3=.50, I4=.55, I5=.80, I6=.65, I7=.50, I8=.50, I9=.70, I10=.55)
PL = 2.68
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); j = r['job']; runs[(j['arm'], j['seed'], j['dt'])] = r
seeds = (1311, 1312, 1313, 1314, 1315)


def ok(r):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    good = (r['end']['t'] == 30. and r['status'] == [] and L['residual_abs'] <= 1e-5 * (L['influx'] - L['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)
    if r['job']['arm'] == 'none':
        return good and r['end']['water'] == 0. and r['first'] is None
    return good and r['end']['share'] >= .8 and len(r['end']['lead']) == 1 and str(r['end']['lead'][0])[:1] == 'B'


def lab(r, i=-1):
    c = r['cells'][i]
    return {a: v for a, v in zip(c['addresses'], c['labels'])}


def diff(a, b, i=-1):
    x, y = lab(a, i), lab(b, i)
    assert sorted(x) == sorted(y)
    return {k for k in x if x[k] != y[k]}


def nn(r):
    return list(lab(r).values()).count(1)


def lig(r):
    s = r['cells'][-1]['state']
    return sum(x[2] for x in s) / len(s)


def sgn(x):
    return 1 if x > 0 else -1 if x < 0 else 0


R = lambda arm, s, d=.0625: runs.get((arm, s, d))
o = dict.fromkeys(P)
o['I1'] = len(runs) == 30 and all(ok(r) for r in runs.values())
if all(ok(R(a, s)) for a in ('cavity', 'none') for s in seeds):
    D = {s: diff(R('cavity', s), R('none', s)) for s in seeds}
    o['I2'] = min(len(v) for v in D.values()) >= 3
    gain = {s: nn(R('cavity', s)) - nn(R('none', s)) for s in seeds}
    o['I4'] = min(gain.values()) >= 0
    o['I5'] = max(lig(R('cavity', s)) / lig(R('none', s)) for s in seeds) <= .7
    held = moved = 0
    fc = f = ac = a_ = 0
    firsts = {}
    for s in seeds:
        c, n = R('cavity', s), R('none', s)
        i0 = min(i for i, x in enumerate(n['cells']) if x['t'] >= c['first']['t'])
        b0, b1, w = lab(n, i0), lab(n), lab(c)
        for cell in b1:
            if b1[cell] != 0 and b0[cell] == b1[cell]:
                held += 1; moved += w[cell] != b1[cell]
        body = sorted(c['trace'][-1]['bodies'], key=lambda b: -b['water'])[0]
        for cell in b1:
            if cell in body['cells']:
                f += 1; fc += cell in D[s]
            else:
                a_ += 1; ac += cell in D[s]
        firsts[s] = None
        for i in range(len(c['cells'])):
            assert c['cells'][i]['t'] == n['cells'][i]['t']
            if diff(c, n, i):
                firsts[s] = (c['cells'][i]['t'], c['cells'][i]['water'] * PL); break
    o['I8'] = held > 0 and moved / held < .10
    o['I9'] = f > 0 and a_ > 0 and fc / f > ac / a_
    o['I10'] = all(v is None or v[1] > 10. for v in firsts.values())
    if all(ok(R('small', s)) for s in seeds):
        o['I3'] = max(len(diff(R('small', s), R('none', s))) for s in seeds) <= 2
    if all(ok(R('nocapacity', s)) for s in seeds):
        o['I6'] = sum(len(diff(R('nocapacity', s), R('none', s))) < len(D[s]) for s in seeds) >= 4
    if all(ok(R(a, s, .125)) for a in ('cavity', 'none') for s in seeds):
        o['I7'] = all(sgn(nn(R('cavity', s, .125)) - nn(R('none', s, .125))) == sgn(gain[s]) for s in seeds)
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
print('outcomes', o, 'brier', brier, 'held', sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))

print('\nrun: arm seed dt | valid | end pL | counts N,G,undecided | inner counts | mean ligand | opening t | wall s')
for k in sorted(runs, key=lambda k: (k[1], -k[2], k[0])):
    r = runs[k]
    if 'error' in r:
        print(k, 'ERROR', r['error'][:300]); continue
    last = r['cells'][-1]
    print(*k, '|', ok(r), '|', round(r['end']['water'] * PL, 2), '|', r['end']['counts'], '|', sum(last['inner']), '|', round(lig(r), 4), '|',
          round(r['first']['t'], 2) if r['first'] else None, '|', round(r['wall']))

print('\nper history and step, against the no-cavity run: arm | cells changed | transitions none>arm | changed facing / facing, changed away / away | '
      'inner status changed | first difference (t, pL) | mean ligand ratio: all, facing, away')
for d in (.0625, .125):
    for s in seeds:
        n = R('none', s, d)
        for arm in ('cavity', 'nocapacity', 'small'):
            c = R(arm, s, d)
            if c is None or n is None or 'error' in c or 'error' in n:
                continue
            x, y = lab(n), lab(c)
            tr = Counter(f'{x[k]}>{y[k]}' for k in x if x[k] != y[k])
            body = sorted(c['trace'][-1]['bodies'], key=lambda b: -b['water'])[0] if c['trace'] else dict(cells=[])
            face = set(body['cells'])
            ch = diff(c, n)
            inn = lambda r: dict(zip(r['cells'][-1]['addresses'], r['cells'][-1]['inner']))
            ia, ib = inn(n), inn(c)
            first = next(((c['cells'][i]['t'], round(c['cells'][i]['water'] * PL, 2)) for i in range(len(c['cells'])) if diff(c, n, i)), None)
            F = lambda r: {a: v[2] for a, v in zip(r['cells'][-1]['addresses'], r['cells'][-1]['state'])}
            fa, fb = F(n), F(c)
            mean = lambda cells: (sum(fb[k] for k in cells) / sum(fa[k] for k in cells)) if cells else None
            rnd = lambda v: None if v is None else round(v, 3)
            print(s, d, arm, '|', len(ch), '|', dict(tr), '|', f'{len(ch & face)}/{len(face)}', f'{len(ch - face)}/{64 - len(face)}', '|',
                  sum(ia[k] != ib[k] for k in ia), '|', first, '|', rnd(mean(list(fa))), rnd(mean(list(face))), rnd(mean([k for k in fa if k not in face])))

print('\ncells changed against the no-cavity run over time (cavity arm, step 0.0625): t: changed (cavity pL)')
for s in seeds:
    c, n = R('cavity', s), R('none', s)
    if c is None or n is None or 'error' in c or 'error' in n:
        continue
    row = [(c['cells'][i]['t'], len(diff(c, n, i)), round(c['cells'][i]['water'] * PL, 1)) for i in range(len(c['cells'])) if abs(c['cells'][i]['t'] % 1.) < 1e-9]
    print(s, ' '.join(f'{t:g}:{k}({w})' for t, k, w in row))
