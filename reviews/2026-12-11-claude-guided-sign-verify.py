"""Independent check of guided-sign-v1.  Written before any outcome was read.

Reads the run files and the comparison runs (guided-division-v1 g_half, g_full, g_half8) directly.  Checks each run's
intervention (k, the switch at the first guided birth, steps with the sign on, guided rounds, no seal), recomputes the
inner-cell counts, the 16-cell sample, the lineage of inner cells at 32 cells, NANOG-high at the end, every forecast and
the Brier score with its own code, and compares with summary.json.  Imports nothing from the study.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'guided-sign-v1', B / 'guided-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = dict(gs_half=((3, 4), .725), gs_full=((3, 4), .725), gs_half8=((3,), .725), gs_half_strong=((3, 4), 1.5))
P = dict(H1=.35, H2=.75, H3=.30, H4=.55, H5=.75, H6=.45, H7=.55, H8=.15, H9=.50, H10=.80, H11=.75)
T32, T44, T64, MID, END = 9.125, 12.125, 18.625, 28.125, 34.5


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r):
        return False
    led = r['ledger']
    return (not r['status'] and led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)


def snap(r, t=END):
    return [c for c in r['cells'] if abs(c['t'] - t) < 1e-9][0]


def n_inner(r, t=END):
    return sum(1 for x in snap(r, t)['inner'] if x)


def n_high(r):
    return sum(1 for x in snap(r)['labels'] if x == 1)


def at16(r):
    rows = [h for h in r['history'] if h['cells'] == 16]
    return rows[-1]['inner'] if rows else None


def origin(r):
    lows, highs = set(), set()
    for e in r['guided']:
        if len(e['mother']) != 3:
            continue
        a, b = e['daughters']
        (lows if e['born'][0] <= e['born'][1] else highs).add(a)
        (highs if e['born'][0] <= e['born'][1] else lows).add(b)
    s = snap(r, T32)
    got = dict(low=0, high=0, other=0)
    for a, x in zip(s['addresses'], s['inner']):
        if x:
            got['low' if a[:4] in lows else 'high' if a[:4] in highs else 'other'] += 1
    return got


def intervention(arm, r):
    rounds, k = ARMS[arm]
    births = [e['birth'] for e in r['guided']]
    return (abs(r['k'] - k) < 1e-12 and births and r['switch_time'] == min(births) and r['felt_steps'] > 0
            and all(len(e['mother']) in rounds for e in r['guided']) and r['seal_steps'] == 0)


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {(a, k): load(OUT / 'runs' / f'{a}-early-{k}.json') for a in ARMS for k in SEEDS}
    old = {a: [load(OLD / f'{a}-early-{k}.json') for k in SEEDS] for a in ('g_half', 'g_full', 'g_half8')}
    print('run | complete and clean | reached | wall s | intervention as registered | switch | steps with the sign | error')
    bad = []
    for (a, k), r in runs.items():
        if r is None:
            print(f'{a}-{k} missing')
            continue
        fine = intervention(a, r) if r.get('guided') else False
        if not fine and done(r):
            bad.append((a, k))
        print(f'{a}-{k}', '|', good(r), '|', r['reached'], '|', round(r.get('wall', 0)), '|', fine, '|', r.get('switch_time'), '|',
              r.get('felt_steps'), '|', r.get('error', '')[:120])
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    R = lambda a: [runs[a, k] for k in SEEDS]
    print('\narm | inner at 16-cell sample | 32 | 44 | 64 | 28.125 | end | NANOG-high at end | inner origin at 32 cells (low/high/other)')
    for a, rs in [(x, old[x]) for x in old] + [(x, R(x)) for x in ARMS if full[x]]:
        print(a, '|', [at16(r) for r in rs], '|', *[[n_inner(r, t) for r in rs] for t in (T32, T44, T64, MID, END)], '|',
              [n_high(r) for r in rs], '|', [tuple(origin(r).values()) for r in rs], sep=' ')
    o = dict.fromkeys(P)
    o['H1'] = all(good(r) for r in runs.values())
    four = lambda flags: sum(1 for f in flags if f) >= 4
    more = lambda arm, ref, t: four(n_inner(x, t) > n_inner(y, t) for x, y in zip(R(arm), old[ref]))
    if full['gs_half']:
        o['H2'] = more('gs_half', 'g_half', T32)
        o['H3'] = four(n_inner(r, T32) >= 8 for r in R('gs_half'))
        o['H4'] = four(n_inner(r, T44) >= 8 for r in R('gs_half'))
        o['H9'] = more('gs_half', 'g_half', T64)
        o['H10'] = four(n_inner(r) <= 2 for r in R('gs_half'))
        o['H11'] = four(abs(n_high(x) - n_high(y)) <= 3 for x, y in zip(R('gs_half'), old['g_half']))
    if full['gs_half8']:
        o['H5'] = more('gs_half8', 'g_half8', T32)
    if full['gs_half_strong']:
        o['H6'] = four(n_inner(r, T32) >= 8 for r in R('gs_half_strong'))
    if full['gs_full']:
        o['H7'] = four(n_inner(x, T32) >= n_inner(y, T32) for x, y in zip(R('gs_full'), old['g_full']))
        o['H8'] = four(at16(r) is not None and at16(r) >= 2 for r in R('gs_full'))
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    print('\nruns with a wrong intervention:', bad)
    print('\nforecast | probability | outcome | summary.json')
    for k in P:
        print(k, '|', P[k], '|', o[k], '|', s['outcomes'][k])
    print('Brier', brier, 'summary', s['brier'], '| scored', len(scored), '| on the forecast side',
          sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    same = (o == s['outcomes'] and not bad and (brier is None) == (s['brier'] is None)
            and (brier is None or abs(brier - s['brier']) < 1e-12))
    for a in ARMS:
        if full[a]:
            st = s['stats'][f'{a}-early']
            same = (same and st['inner_32'] == [n_inner(r, T32) for r in R(a)] and st['inner_44'] == [n_inner(r, T44) for r in R(a)]
                    and st['inner_64'] == [n_inner(r, T64) for r in R(a)] and st['inner_end'] == [n_inner(r) for r in R(a)]
                    and st['inner_16'] == [at16(r) for r in R(a)] and st['high_end'] == [n_high(r) for r in R(a)]
                    and st['lineage_32'] == [origin(r) for r in R(a)])
    for a in old:
        c = s['stats']['comparison'][a]
        same = same and c['inner_32'] == [n_inner(r, T32) for r in old[a]] and c['inner_16'] == [at16(r) for r in old[a]]
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
