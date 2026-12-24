"""Independent re-scoring of blastocyst-pocket-body-v1 from its run files (written before outcomes were read).

Shares no code with the study's scorer.  Prints its own outcomes, compares them with summary.json, and
prints descriptive tables.
"""
import glob, json
from pathlib import Path

OUT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/blastocyst-pocket-body-v1')
P = dict(B1=.65, B2=.85, B3=.90, B4=.70, B5=.70, B6=.70, B7=.50, B8=.80, B9=.70, B10=.60, B11=.80)
runs = {}
for f in glob.glob(str(OUT / 'runs' / '*.json')):
    r = json.load(open(f)); j = r['job']; runs[(j['arm'], j['seed'], j['config'], j['dt'])] = r
seeds, configs = (1311, 1312, 1313, 1314, 1315), ('base', 'sealed')


def ok(r):
    if r is None or 'error' in r:
        return False
    return (r['end']['t'] == 22. and r['status'] == [] and r['ledger']['residual_abs'] < 1e-4
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)


def single(r):
    return r['end']['share'] >= .8 and len(r['end']['lead']) == 1 and str(r['end']['lead'][0])[:1] == 'B'


body = [(s, c, d) for s in seeds for c in configs for d in (.125, .0625)]
B = {k: runs.get(('body',) + k) for k in body}
o = dict.fromkeys(P)
o['B11'] = len(runs) == 35 and all(ok(r) for r in runs.values())
if all(ok(r) for r in B.values()):
    o['B1'] = all(single(r) for r in B.values())
    prom = {k: [e for e in r['body_log'] if e['event'] == 'promoted'] for k, r in B.items()}
    o['B3'] = all(len(v) > 0 for v in prom.values())
    o['B4'] = o['B3'] and all(e['cause'] == 'size' for v in prom.values() for e in v)
    o['B5'] = all(len(prom[k]) <= 1 and r['failed_promotions'] == 0
                  and not any(e['event'] in ('merged', 'closed') for e in r['body_log']) for k, r in B.items())
    o['B6'] = all(abs(B[(s, c, .125)]['end']['water'] / B[(s, c, .0625)]['end']['water'] - 1) < .03 for s in seeds for c in configs)
    same = [bool(B[(s, c, .125)]['first'] and B[(s, c, .0625)]['first']
                 and set(B[(s, c, .125)]['first']['pair']) == set(B[(s, c, .0625)]['first']['pair'])) for s in seeds for c in configs]
    o['B7'] = sum(same) >= 8
    lead = {}
    for k, r in B.items():
        last = r['trace'][-1]['bodies'] if r['trace'] else []
        lead[k] = sorted(last, key=lambda b: -b['water'])[0] if last else None
    o['B9'] = all(b is not None and b['inner_cells'] > 0 and b['outer_cells'] > 0 for b in lead.values())
    o['B10'] = all(b is not None and .4 <= b['depth'] <= .7 for b in lead.values())
if all(ok(B[(1312, 'sealed', d)]) for d in (.125, .0625)):
    o['B2'] = all(single(B[(1312, 'sealed', d)]) for d in (.125, .0625))
law = [(runs.get(('lenslaw', s, 'sealed', .125)), B[(s, 'sealed', .125)]) for s in seeds]
if all(ok(a) and ok(b) for a, b in law):
    o['B8'] = all(abs(b['end']['water'] / a['end']['water'] - 1) < .05 for a, b in law)
scored = {k: v for k, v in o.items() if v is not None}
brier = sum((P[k] - v)**2 for k, v in scored.items()) / len(scored) if scored else None
held = sum((P[k] >= .5) == v for k, v in scored.items())
print('outcomes', o, 'brier', brier, 'held', held, 'of', len(scored))
summary = json.load(open(OUT / 'summary.json'))
print('matches summary.json:', summary['outcomes'] == o and (brier is None or abs(summary['brier'] - brier) < 1e-12))
print('\nrun table: arm seed config dt | valid | end water pL, wet, share, lead | first contact, kind, radius, t | opens/closes | body events | lead body: pL, Pa, cells in/out, depth, roundness | nudges, rejects | ledger abs residual | wall s')
for k in sorted(runs, key=lambda k: (k[0], k[1], k[2], -k[3])):
    r = runs[k]
    if 'error' in r:
        print(k, 'ERROR', r['error'][:200]); continue
    last = r['trace'][-1]['bodies'] if r['trace'] else []
    b = sorted(last, key=lambda b: -b['water'])[0] if last else None
    ev = ['%s%s@%.2f(%.2fpL)' % (e['event'], ':' + e['cause'] if 'cause' in e else '', e['t'], e.get('water_pl', 0)) for e in r['body_log']]
    f = r['first']
    print(*k, '|', ok(r), '|', round(r['end']['water'] * 2.68, 3), r['end']['wet'], round(r['end']['share'], 3), r['end']['lead'], '|',
          (f['pair'], f['kind'], round(f['radius'], 3), round(f['t'], 2)) if f else None, '|', r['opens'], r['closes'], '|', ev, '|',
          (round(b['water'] * 2.68, 3), round(b['pressure_pa']), b['inner_cells'], b['outer_cells'], round(b['depth'], 3), round(b['roundness'], 2)) if b else None,
          '|', r['surface_nudges'], r['rejected_steps'], '|', '%.1e' % r['ledger']['residual_abs'], '|', round(r['wall']))
