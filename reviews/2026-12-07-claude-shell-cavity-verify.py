"""Independent re-scoring of blastocyst-shell-cavity-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and
prints descriptive tables.
"""
import glob, json
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-shell-cavity-v1')
P = dict(S1=.80, S2=.65, S3=.60, S4=.75, S5=.55, S6=.60, S7=.80, S8=.75, S9=.55, S10=.65, S11=.70, S12=.50)
PL = 2.68
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); j = r['job']; runs[(j['arm'], j['seed'], j['dt'])] = r
seen, fresh, steps = (1311, 1312, 1313, 1314, 1315), (1317, 1318, 1319, 1320, 1321), (.25, .125, .0625)


def ok(r):
    if r is None or 'error' in r:
        return False
    L = r['ledger']
    good = r['end']['t'] == 30. and r['status'] == [] and L['residual_abs'] < 1e-5 * (L['influx'] - L['efflux']) and r['envelope_vol_error'] < 1e-9
    return good and (r['job']['arm'] == 'open' or r['surface_area_max'] == 0.)


def single(r):
    return r['end']['share'] >= .8 and len(r['end']['lead']) == 1 and str(r['end']['lead'][0])[:1] == 'B'


def lead(r):
    if not r['trace'] or r['trace'][-1]['t'] != 30.:
        return None
    return sorted(r['trace'][-1]['bodies'], key=lambda b: -b['water'])[0]


def side(r):
    b = lead(r)
    return b is not None and b['near_um'] <= 8. and b['far_um'] >= 20.


def same(a, b):
    return bool(a['first'] and b['first'] and set(a['first']['pair']) == set(b['first']['pair']))


o = dict.fromkeys(P)
o['S2'] = len(runs) == 30 and all(ok(r) for r in runs.values())
M = {(s, d): runs.get(('main', s, d)) for s in seen for d in steps}
if all(ok(r) for r in M.values()):
    o['S1'] = all(single(r) for r in M.values())
    o['S3'] = all(abs(M[(s, .125)]['end']['water'] / M[(s, .0625)]['end']['water'] - 1) < .05 for s in seen)
    o['S4'] = all(80 <= r['end']['water'] * PL <= 130 for r in M.values())
    o['S5'] = sum(same(M[(s, .125)], M[(s, .0625)]) for s in seen) >= 4
    o['S6'] = sum(side(M[(s, .0625)]) for s in seen) >= 4
    o['S7'] = all(lead(r) is not None and lead(r)['inner_side_cos'] is not None and lead(r)['inner_side_cos'] <= -.8 for r in M.values())
    o['S12'] = all(lead(M[(1311, d)]) is not None and lead(M[(1311, d)])['near_um'] > 8. for d in steps)
F = [runs.get(('fresh', s, .125)) for s in fresh]
if all(ok(r) for r in F):
    o['S8'] = all(single(r) for r in F)
    o['S9'] = sum(side(r) for r in F) >= 4
A = [(runs.get(('open', s, .125)), M[(s, .125)]) for s in seen]
if all(ok(a) and ok(b) for a, b in A):
    o['S10'] = all(single(a) and abs(b['end']['water'] / a['end']['water'] - 1) < .05 for a, b in A)
T = [(runs.get(('tension05', s, .125)), M[(s, .125)]) for s in seen]
if all(ok(a) and ok(b) for a, b in T):
    o['S11'] = all(same(a, b) and 1. <= b['end']['water'] / a['end']['water'] <= 1.08 for a, b in T)
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
held = sum((P[k] >= .5) == v for k, v in scored.items())
print('outcomes', o, 'brier', brier, 'held', held, 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))
print('\nrun: arm seed dt | valid | end pL, wet, share | first contact pair, kind, radius, t | opens/closes | body events | '
      'lead body: pL, Pa, radius um, near um, far um, cos, cells in/out of inner total, roundness | pL at t=25 | counts | surface max, nudges, rejects | ledger rel | wall s')
for k in sorted(runs, key=lambda k: (k[0], k[1], -k[2])):
    r = runs[k]
    if 'error' in r:
        print(k, 'ERROR', r['error'][:300]); continue
    b = lead(r)
    ev = ['%s%s@%.2f(%.2fpL)' % (e['event'], ':' + e['cause'] if 'cause' in e else '', e['t'], e.get('water_pl', 0)) for e in r['body_log']]
    f = r['first']
    mid = [sum(x['water'] for x in t['bodies']) * PL for t in r['trace'] if abs(t['t'] - 25.) < 1e-9]
    L = r['ledger']
    print(*k, '|', ok(r), '|', round(r['end']['water'] * PL, 2), r['end']['wet'], round(r['end']['share'], 3), '|',
          (f['pair'], f['kind'], round(f['radius'], 3), round(f['t'], 2)) if f else None, '|', r['opens'], r['closes'], '|', ev, '|',
          (round(b['water'] * PL, 2), round(b['pressure_pa']), round(b['radius_um'], 1), round(b['near_um'], 1), round(b['far_um'], 1),
           None if b['inner_side_cos'] is None else round(b['inner_side_cos'], 3), b['inner_cells'], b['outer_cells'], b['inner_total'],
           round(b['roundness'], 2)) if b else None,
          '|', [round(x, 2) for x in mid], '|', r['end']['counts'], '|', round(r['surface_area_max'], 4), r['surface_nudges'], r['rejected_steps'],
          '|', '%.1e' % (L['residual_abs'] / (L['influx'] - L['efflux'])), '|', round(r['wall']))
