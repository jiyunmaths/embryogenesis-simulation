"""Independent check of fgf4-source-location-v1.  Written before any outcome was read.

Reads the run files and trophectoderm-layer-v2's layer-arm runs directly.  Recomputes, with its own code:
completeness; the replay of v2's layer arms; the identity classes at the marks from the saved u and v; the ICM and
whole-embryo NANOG/GATA6 counts at 64 cells; the ICM/TE enrichment of the sensed FGF4 level and its spread at 44
cells from the per-cell levels (not from the per-step means); the matching gate; every forecast and the Brier score.
Compares with summary.json.  Reports, unscored: the label distance from the control for the ICM-source and
1/1000-strength arms, the scale over the label-forming window, and the exchange/loss ratio at 44 cells.
Imports nothing from the study.
"""
import json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, V2 = B / 'fgf4-source-location-v1', B / 'trophectoderm-layer-v2/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = dict(ref_all='early', ref_icmsrc='early', rad_all='supply', rad_icmsrc='supply', rad_milli='supply')
OLD = dict(ref_all='ref_layer', rad_all='rad_layer')
P = dict(S1=.85, S2=.90, S3=.80, S4=.70, S5=.25, S6=.65, S7=.65, S8=.20, S9=.65, S10=.60)
T32, T44, T64, MID, END = 9.125, 12.125, 18.625, 28.125, 34.5
MARKS = (T32, T44, T64, MID, END)
CUT, T_C, GATE = .4, 4.5, .05


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r) or not r.get('layer_aligned') or not r.get('levels_aligned'):
        return False
    led = r['ledger']
    return (not r['status'] and led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)


def kind(u, v):
    return 1 if (u > CUT and u > v) else (-1 if (v > CUT and v > u) else 0)


def snap(rows, t):
    hit = [x for x in rows if abs(x['t'] - t) < 1e-9]
    return hit[0] if hit else None


def count(r, t):
    c = snap(r['layer_cells'], t)
    out = dict(icm_nanog=0, icm_gata6=0, nanog=0, gata6=0)
    for u, v, lab in zip(c['u'], c['v'], c['labels']):
        icm = kind(u, v) == -1
        out['icm_nanog'] += icm and lab == 1
        out['icm_gata6'] += icm and lab == -1
        out['nanog'] += lab == 1
        out['gata6'] += lab == -1
    return out


def field(r, t):
    """(ICM mean, TE mean, CV) of the sensed level from the per-cell levels and the saved u, v."""
    lv, c = snap(r['levels'], t), snap(r['layer_cells'], t)
    assert lv['addresses'] == c['addresses'], 'levels and layer cells out of step'
    x = np.array(lv['sensed'], float)
    k = np.array([kind(u, v) for u, v in zip(c['u'], c['v'])])
    icm = float(x[k == -1].mean()) if np.any(k == -1) else None
    te = float(x[k == 1].mean()) if np.any(k == 1) else None
    return icm, te, float(x.std() / x.mean())


def same_as_old(r, old):
    for t in MARKS:
        a, b = snap(r['layer_cells'], t), snap(old['layer_cells'], t)
        if a is None or b is None or a['addresses'] != b['addresses'] or a['inner'] != b['inner'] or a['labels'] != b['labels']:
            return False
        if max(abs(x - y) for f in ('u', 'v') for x, y in zip(a[f], b[f])) > 1e-9:
            return False
    return True


def share(c):
    d = c['icm_nanog'] + c['icm_gata6']
    return c['icm_nanog'] / d if d else None


def main():
    runs = {(a, k): load(OUT / 'runs' / f'{a}-{c}-{k}.json') for a, c in ARMS.items() for k in SEEDS}
    print('finished', sum(done(r) for r in runs.values()), 'of', len(runs), '; clean and aligned', sum(good(r) for r in runs.values()))
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    four = lambda xs: sum(bool(x) for x in xs) >= 4
    got = dict.fromkeys(P)
    got['S1'] = all(good(r) for r in runs.values())
    C = {a: [count(runs[a, k], T64) for k in SEEDS] for a in ARMS if full[a]}
    if full['ref_all'] and full['rad_all']:
        rep = {f'{a}-{k}': same_as_old(runs[a, k], load(V2 / f'{OLD[a]}-{ARMS[a]}-{k}.json')) for a in OLD for k in SEEDS}
        print('replay of v2 layer arms:', rep)
        got['S2'] = all(rep.values())
    if full['rad_icmsrc']:
        got['S3'] = four(c['icm_gata6'] >= 2 for c in C['rad_icmsrc'])
        got['S6'] = four(c['nanog'] == 32 and c['gata6'] == 32 for c in C['rad_icmsrc'])
    if full['rad_all'] and full['rad_icmsrc']:
        pairs = list(zip(C['rad_all'], C['rad_icmsrc']))
        got['S4'] = four(abs(y['icm_nanog'] - x['icm_nanog']) <= 2 and abs(y['icm_gata6'] - x['icm_gata6']) <= 2 for x, y in pairs)
        got['S5'] = four(share(x) is not None and share(y) is not None and share(y) < share(x) for x, y in pairs)
        enr = []
        for k in SEEDS:
            (ia, ta, _), (ib, tb, _) = field(runs['rad_all', k], T44), field(runs['rad_icmsrc', k], T44)
            enr.append((ib / tb) / (ia / ta) if None not in (ia, ta, ib, tb) and ta and tb and ia else None)
        print('ICM/TE enrichment at 44 cells (icmsrc over all):', [None if e is None else round(e, 4) for e in enr])
        got['S8'] = four(e is not None and e >= 1.10 for e in enr)
    if full['rad_all']:
        cv = [field(runs['rad_all', k], T44)[2] for k in SEEDS]
        print('rad_all CV of the sensed level at 44 cells:', [round(x, 4) for x in cv])
        got['S9'] = four(x < .10 for x in cv)
    if full['ref_all'] and full['ref_icmsrc']:
        got['S7'] = four(abs(y['nanog'] - x['nanog']) <= 2 and abs(y['gata6'] - x['gata6']) <= 2 for x, y in zip(C['ref_all'], C['ref_icmsrc']))
    if full['rad_all'] and full['rad_milli']:
        got['S10'] = four(all(x[f] == y[f] for f in ('icm_nanog', 'icm_gata6', 'nanog', 'gata6')) for x, y in zip(C['rad_all'], C['rad_milli']))
        if full['rad_icmsrc']:
            dist = lambda x, y: abs(y['icm_nanog'] - x['icm_nanog']) + abs(y['icm_gata6'] - x['icm_gata6'])
            print('label distance from rad_all at 64 cells: icmsrc', [dist(x, y) for x, y in zip(C['rad_all'], C['rad_icmsrc'])],
                  'milli', [dist(x, y) for x, y in zip(C['rad_all'], C['rad_milli'])])
    for a in ('ref_icmsrc', 'rad_icmsrc', 'rad_milli'):
        if full[a]:
            p99 = [float(np.percentile([abs(h['mismatch']) for h in runs[a, k]['fgf_history'] if h['t'] > T_C], 99)) for k in SEEDS]
            print(a, 'matching gate', all(x <= GATE for x in p99), 'p99 |mismatch|', [f'{x:.2e}' for x in p99])
            sc = [[h['scale'] for h in runs[a, k]['fgf_history'] if T32 < h['t'] <= T44 + 1e-9] for k in SEEDS]
            print(a, 'scale over the label-forming window (mean per history)', [round(float(np.mean(x)), 3) for x in sc])
    for a in ARMS:
        if full[a]:
            ratio = []
            for k in SEEDS:
                lv = snap(runs[a, k]['levels'], T44)
                ratio.append(float(np.median(np.array(lv['link']) / np.array(lv['loss']))))
            print(a, 'median exchange/loss ratio at 44 cells', [round(x, 1) for x in ratio])
    scored = {k: v for k, v in got.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    summary = load(OUT / 'summary.json')
    print('outcomes', got)
    print('scored', len(scored), 'on the forecast side', sum((P[k] >= .5) == v for k, v in scored.items()), 'Brier', brier)
    if summary is not None:
        same = summary['outcomes'] == got and (brier is None or abs(summary['brier'] - brier) < 1e-12)
        print('summary.json', 'MATCH' if same else 'MISMATCH', summary['outcomes'])


if __name__ == '__main__':
    main()
