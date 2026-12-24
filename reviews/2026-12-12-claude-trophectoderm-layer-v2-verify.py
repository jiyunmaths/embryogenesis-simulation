"""Independent check of trophectoderm-layer-v2.  Written before any outcome was read.

Reads the run files and the archived chassis runs (oriented-division-v1 none-early and radial_polar-supply) directly.
Recomputes the identity classes at the marks from the saved u and v, the census by position, the ICM labels, the
position changes and conversions from the saved per-step strings (lineage rule: 1 unit before and after, all
descendants, run long enough; conversion within 6 units), every forecast and the Brier score with its own code, and
compares with summary.json.  Reports, unscored, whether the layer-only arms reproduce the archived chassis runs and the
range of the matched factor.  Imports nothing from the study.
"""
import json
from pathlib import Path

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, OLD = B / 'trophectoderm-layer-v2', B / 'oriented-division-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = dict(ref_layer='early', ref_icm='early', ref_matched='early', rad_layer='supply', rad_icm='supply', rad_matched='supply')
ARCHIVE = dict(ref_layer='none-early', rad_layer='radial_polar-supply')
P = dict(M1=.40, M2=.70, M3=.85, M4=.55, M5=.80, M6=.65, M7=.70, M8=.50, M9=.70, M10=.75, M11=.80)
T32, T44, T64, MID, END = 9.125, 12.125, 18.625, 28.125, 34.5
T_C, HOLD, WINDOW, CUT = 4.5, 1., 6., .4


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r) or not r.get('layer_aligned'):
        return False
    led = r['ledger']
    return (not r['status'] and led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)


def kind(u, v):
    return 1 if (u > CUT and u > v) else (-1 if (v > CUT and v > u) else 0)


def count(r, t):
    c = [x for x in r['layer_cells'] if abs(x['t'] - t) < 1e-9][0]
    out = dict(inner=0, outer=0, te_out=0, icm_in=0, icm_nanog=0, icm_gata6=0, gata6=0)
    for u, v, inside, lab in zip(c['u'], c['v'], c['inner'], c['labels']):
        k = kind(u, v)
        out['inner' if inside else 'outer'] += 1
        out['te_out'] += (k == 1 and not inside)
        out['icm_in'] += (k == -1 and inside)
        out['icm_nanog'] += (k == -1 and lab == 1)
        out['icm_gata6'] += (k == -1 and lab == -1)
        out['gata6'] += lab == -1
    return out


def water_end(r):
    return [h['water_pl'] for h in r['history'] if abs(h['t'] - END) < 1e-9][0]


def changes(r):
    """Own recomputation of the lineage rule."""
    rows = [(s['t'], dict(zip(s['addresses'], s['inner'])), dict(zip(s['addresses'], s['cls']))) for s in r['layer_steps']]
    found = []
    last = rows[-1][0]
    for k in range(1, len(rows)):
        t = rows[k][0]
        if t <= T_C or last + 1e-9 < t + HOLD:
            continue
        for a, now in rows[k][1].items():
            was = rows[k - 1][1].get(a)
            if was is None or was == now:
                continue
            fine = True
            for tj, inn, _ in rows[:k]:
                if tj < t - HOLD - 1e-9:
                    continue
                anc = [x for x in inn if a.startswith(x)]
                if len(anc) != 1 or inn[anc[0]] != was:
                    fine = False
            for tj, inn, _ in rows[k:]:
                if tj <= t + HOLD + 1e-9 and any(v != now for x, v in inn.items() if x.startswith(a)):
                    fine = False
            if not fine:
                continue
            want = 'I' if now == '1' else 'T'
            start = rows[k][2][a]
            conv = None
            if start != want:
                for tj, inn, cl in rows[k:]:
                    if tj > t + WINDOW + 1e-9:
                        break
                    kin = [x for x in inn if x.startswith(a)]
                    if any(inn[x] != now for x in kin):
                        break
                    if kin and all(cl[x] == want for x in kin):
                        conv = round(tj - t, 6)
                        break
            found.append(dict(address=a, t=t, inward=now == '1', start=start, already=start == want, converted=conv))
    return found


def share(c):
    d = c['icm_nanog'] + c['icm_gata6']
    return c['icm_nanog'] / d if d else None


def main():
    s = json.loads((OUT / 'summary.json').read_text())
    runs = {(a, k): load(OUT / 'runs' / f'{a}-{c}-{k}.json') for a, c in ARMS.items() for k in SEEDS}
    print('run | complete and clean | reached | wall s | FGF4 steps | matched factor (min, mean, max) | changes (runner, mine, equal) | error')
    mismatch = []
    for (a, k), r in runs.items():
        if r is None:
            print(f'{a}-{k} missing')
            continue
        mine = changes(r) if r.get('layer_steps') else None
        same = mine is not None and mine == r.get('events')
        if done(r) and not same:
            mismatch.append((a, k))
        mf = r.get('matched_factor')
        print(f'{a}-{k}', '|', good(r), '|', r['reached'], '|', round(r.get('wall', 0)), '|', r.get('fgf_steps'), '|',
              None if not mf else (round(mf['min'], 3), round(mf['mean'], 3), round(mf['max'], 3)), '|',
              (None if r.get('events') is None else len(r['events']), None if mine is None else len(mine), same), '|', r.get('error', '')[:120])
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    R = lambda a: [runs[a, k] for k in SEEDS]
    print('\narm | mark | inner | outer | TE outside | ICM inside | ICM NANOG-high | ICM GATA6-high | GATA6-high (all)')
    for a in ARMS:
        if not full[a]:
            continue
        for nm, t in (('32', T32), ('44', T44), ('64', T64), ('mid', MID), ('end', END)):
            cs = [count(r, t) for r in R(a)]
            print(a, '|', nm, '|', *[[c[f] for c in cs] for f in ('inner', 'outer', 'te_out', 'icm_in', 'icm_nanog', 'icm_gata6', 'gata6')], sep=' ')
    print('\npassivity (unscored): layer-only arms against the archived chassis runs, inner flags and labels at the marks')
    for a, old in ARCHIVE.items():
        if not full[a]:
            continue
        for k, r in zip(SEEDS, R(a)):
            o = load(OLD / f'{old}-{k}.json')
            eq = []
            for t in (T32, T44, T64, MID, END):
                x = [c for c in r['cells'] if abs(c['t'] - t) < 1e-9][0]
                y = [c for c in o['cells'] if abs(c['t'] - t) < 1e-9][0]
                eq.append(x['inner'] == y['inner'] and x['labels'] == y['labels'])
            print(a, k, 'equal at every mark' if all(eq) else f'differs at marks {[t for t, e in zip((T32, T44, T64, MID, END), eq) if not e]}')
    o = dict.fromkeys(P)
    o['M1'] = all(good(r) for r in runs.values())
    four = lambda flags: sum(1 for f in flags if f) >= 4
    if full['rad_layer']:
        o['M2'] = four(c['icm_in'] >= .9 * c['inner'] and c['te_out'] >= .9 * c['outer'] for c in (count(r, T64) for r in R('rad_layer')))
        o['M3'] = four(c['inner'] > 0 and c['icm_in'] < .5 * c['inner'] for c in (count(r, T32) for r in R('rad_layer')))
        o['M9'] = four(c['icm_nanog'] >= 2 and c['icm_gata6'] >= 2 for c in (count(r, T64) for r in R('rad_layer')))
    if full['ref_layer']:
        allc = [e for r in R('ref_layer') for e in changes(r) if not e['inward'] and e['t'] >= T32]
        need = [e for e in allc if not e['already']]
        o['M4'] = bool(need) and sum(e['converted'] is not None for e in need) >= .5 * len(need)
        print('\nref_layer outward changes after t = 9.125: already TE', len(allc) - len(need), '| needing conversion', len(need),
              '| converted within 6 units', sum(e['converted'] is not None for e in need),
              '| conversion times', sorted(e['converted'] for e in need if e['converted'] is not None))
    if full['ref_layer'] and full['ref_icm']:
        o['M5'] = four(count(y, END)['gata6'] < count(x, END)['gata6'] for x, y in zip(R('ref_layer'), R('ref_icm')))
        o['M10'] = four(abs(water_end(y) - water_end(x)) <= .1 * water_end(x) for x, y in zip(R('ref_layer'), R('ref_icm')))
    if full['ref_layer'] and full['ref_matched']:
        o['M11'] = four(count(y, END)['gata6'] < count(x, END)['gata6'] for x, y in zip(R('ref_layer'), R('ref_matched')))
    if full['rad_icm']:
        o['M8'] = four(c['icm_nanog'] >= 2 and c['icm_gata6'] >= 2 for c in (count(r, T64) for r in R('rad_icm')))
    if full['rad_icm'] and full['rad_matched']:
        o['M6'] = four(share(count(x, T64)) is not None and share(count(y, T64)) is not None and share(count(x, T64)) < share(count(y, T64))
                       for x, y in zip(R('rad_icm'), R('rad_matched')))
    if full['rad_icm'] and full['rad_layer']:
        o['M7'] = four(share(count(x, T64)) is not None and share(count(y, T64)) is not None and share(count(y, T64)) > share(count(x, T64))
                       for x, y in zip(R('rad_layer'), R('rad_icm')))
    scored = {k: v for k, v in o.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    print('\nruns whose saved position changes differ from mine:', mismatch)
    print('\nforecast | probability | outcome | summary.json')
    for k in P:
        print(k, '|', P[k], '|', o[k], '|', s['outcomes'][k])
    print('Brier', brier, 'summary', s['brier'], '| scored', len(scored), '| on the forecast side',
          sum((P[k] >= .5) == v for k, v in scored.items()), 'of', len(scored))
    same = (o == s['outcomes'] and not mismatch and (brier is None) == (s['brier'] is None)
            and (brier is None or abs(brier - s['brier']) < 1e-12))
    for a in ARMS:
        if full[a]:
            st = s['stats'][a]
            for nm, t in (('32', T32), ('64', T64), ('end', END)):
                mine = [count(r, t) for r in R(a)]
                same = same and all(st[f'census_{nm}'][i][f] == mine[i][f] for i in range(5) for f in mine[i])
    print('MATCH' if same else 'MISMATCH')


if __name__ == '__main__':
    main()
