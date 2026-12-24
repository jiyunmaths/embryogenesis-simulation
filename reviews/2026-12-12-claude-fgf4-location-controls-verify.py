"""Independent check of fgf4-location-controls-v1.  Written before any outcome was read.

Reads the run files and fgf4-source-location-v1's rad_all and rad_icmsrc runs directly.  Recomputes, with its own code:
completeness; the categorical replay of v1's two arms; the identity classes at 64 cells from the saved u and v; the
labels changed from the control (matched by address); the ICM NANOG share; the 90% labelling time; the lineage exposure
of changed cells from the per-step records; every forecast and the Brier score.  Checks, at every recorded step, that
each arm's factors follow its placement rule (the random order from its own BLAKE2b keys).  Compares with summary.json.
Reports, unscored: the matching gate, changed cells at every mark, the label distance, the ICM/TE ratio of the sensed
level from the per-cell levels, the per-cell deviation of the sensed level at t = 8 and at 32 cells, the placement rank
correlation, the exposure of changed cells in every arm and the end water.  Imports nothing from the study.
"""
import hashlib, json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, V1 = B / 'fgf4-location-controls-v1', B / 'fgf4-source-location-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = ('rad_all', 'rad_icmsrc', 'rad_mirror', 'rad_tesrc', 'rad_rand1', 'rad_rand2')
RULE = dict(rad_all=None, rad_icmsrc='icm', rad_mirror='mirror', rad_tesrc='te', rad_rand1='rand1', rad_rand2='rand2')
SALT = {'rand1': 'fgf4-location-controls-v1/rand1', 'rand2': 'fgf4-location-controls-v1/rand2'}
P = dict(C1=.90, C2=.92, C3=.80, C4=.60, C5=.70, C6=.60, C7=.45, C8=.70, C9=.55, C10=.60)
T32, T44, T64, MID, END = 9.125, 12.125, 18.625, 28.125, 34.5
MARKS = (T32, T44, T64, MID, END)
CUT, T_C, T_W, GATE = .4, 4.5, 10., .05
RANDOM = ('rad_rand1', 'rad_rand2')


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r) or not (r.get('layer_aligned') and r.get('levels_aligned') and r.get('steps_aligned')):
        return False
    led = r['ledger']
    return (not r['status'] and led['residual_abs'] <= 1e-5 * (led['influx'] - led['efflux']) + 1e-9
            and r['envelope_vol_error'] < 1e-9 and r['surface_area_max'] == 0.)


def kind(u, v):
    return 1 if (u > CUT and u > v) else (-1 if (v > CUT and v > u) else 0)


def snap(rows, t):
    hit = [x for x in rows if abs(x['t'] - t) < 1e-9]
    return hit[0] if hit else None


def count(r, t=T64):
    c = snap(r['layer_cells'], t)
    out = dict(icm_nanog=0, icm_gata6=0, nanog=0, gata6=0)
    for u, v, lab in zip(c['u'], c['v'], c['labels']):
        icm = kind(u, v) == -1
        out['icm_nanog'] += icm and lab == 1
        out['icm_gata6'] += icm and lab == -1
        out['nanog'] += lab == 1
        out['gata6'] += lab == -1
    return out


def share(c):
    d = c['icm_nanog'] + c['icm_gata6']
    return c['icm_nanog'] / d if d else None


def diff_cells(a, b, t=T64):
    x, y = snap(a['layer_cells'], t), snap(b['layer_cells'], t)
    if x['addresses'] != y['addresses']:
        return None
    return [(p, q, addr) for addr, p, q in zip(x['addresses'], x['labels'], y['labels']) if p != q]


def t90(r):
    for h in r['history']:
        n, g, u = h['counts']
        if n + g >= .9 * (n + g + u):
            return h['t']
    return float('inf')


def lineage_factor(r, address):
    vals = []
    for s in r['step_cells']:
        if T_C < s['t'] <= T_W + 1e-9:
            hits = [i for i, b in enumerate(s['addresses']) if address.startswith(b)]
            assert len(hits) == 1, 'lineage not unique'
            vals.append(s['factor'][hits[0]])
    return float(np.mean(vals)) if vals else None


def same_as_v1(r, old):
    if old is None:
        return None
    a, b = r['layer_steps'], old['layer_steps']
    if len(a) != len(b) or len(r['history']) != len(old['history']):
        return False
    for x, y in zip(a, b):
        if abs(x['t'] - y['t']) > 1e-9 or x['addresses'] != y['addresses'] or x['inner'] != y['inner'] or x['cls'] != y['cls']:
            return False
    if any(x['counts'] != y['counts'] for x, y in zip(r['history'], old['history'])):
        return False
    for t in MARKS:
        x, y = snap(r['layer_cells'], t), snap(old['layer_cells'], t)
        if x is None or y is None or x['addresses'] != y['addresses'] or x['labels'] != y['labels']:
            return False
    return True


def rep(x):
    x = np.clip(np.asarray(x, float), 0., None)
    return 1. / (1. + (x / .2)**2)


def blake(address, salt):
    return int.from_bytes(hashlib.blake2b((salt + '|' + address).encode(), digest_size=8).digest(), 'big')


def rule_holds(arm, r):
    """Largest relative deviation from the arm's rule over the recorded steps, and whether the order is right."""
    scale = {round(h['t'], 8): h['scale'] for h in r['fgf_history']}
    worst, order_ok = 0., True
    for s in r['step_cells']:
        f, u, v = (np.array(s[x], float) for x in ('factor', 'u', 'v'))
        if s['t'] <= T_C + 1e-9 or RULE[arm] is None:
            worst = max(worst, float(np.max(np.abs(f - 1.))))
            continue
        k = scale[round(s['t'], 8)]
        if RULE[arm] in ('icm', 'te'):
            want = rep(u if RULE[arm] == 'icm' else v) * k
            worst = max(worst, float(np.max(np.abs(f / want - 1.))))
            continue
        worst = max(worst, float(np.max(np.abs(np.sort(f) / (np.sort(rep(u)) * k) - 1.))))
        if RULE[arm] == 'mirror':
            seq = f[np.argsort(-u, kind='stable')]
        else:
            keys = [blake(a, SALT[RULE[arm]]) for a in s['addresses']]
            seq = f[sorted(range(len(keys)), key=keys.__getitem__)]
        order_ok &= bool(np.all(np.diff(seq) <= 0.))
    return worst, order_ok


def class_ratio(r, t):
    """ICM mean / TE mean of the sensed level from the per-cell levels and the saved u, v."""
    lv, c = snap(r['levels'], t), snap(r['layer_cells'], t)
    assert lv['addresses'] == c['addresses']
    x = np.array(lv['sensed'], float)
    k = np.array([kind(u, v) for u, v in zip(c['u'], c['v'])])
    return float(x[k == -1].mean() / x[k == 1].mean()) if np.any(k == -1) and np.any(k == 1) else None


def rms(a, b, t):
    x, y = snap(a['step_cells'], t), snap(b['step_cells'], t)
    if x is None or y is None or x['addresses'] != y['addresses']:
        return None
    return float(np.sqrt(np.mean((np.array(y['sensed']) / np.array(x['sensed']) - 1.)**2)))


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x, kind='stable'), kind='stable'), np.argsort(np.argsort(y, kind='stable'), kind='stable')
    return float(np.corrcoef(rx, ry)[0, 1]) if np.ptp(x) > 0 and np.ptp(y) > 0 else None


def main():
    runs = {(a, k): load(OUT / 'runs' / f'{a}-supply-{k}.json') for a in ARMS for k in SEEDS}
    print('finished', sum(done(r) for r in runs.values()), 'of', len(runs), '; clean and aligned', sum(good(r) for r in runs.values()))
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    got = dict.fromkeys(P)
    got['C1'] = all(good(r) for r in runs.values())
    for a, item in (('rad_all', 'C2'), ('rad_icmsrc', 'C3')):
        if full[a]:
            rep_ = [same_as_v1(runs[a, k], load(V1 / f'{a}-supply-{k}.json')) for k in SEEDS]
            print(a, 'replay of v1 (categorical):', rep_)
            got[item] = all(x is True for x in rep_)
    for a in ARMS:
        if full[a]:
            checks = [rule_holds(a, runs[a, k]) for k in SEEDS]
            print(f'{a:10s} rule: max relative deviation {max(c[0] for c in checks):.1e}, order respected {all(c[1] for c in checks)}')
            if RULE[a]:
                p99 = [float(np.percentile([abs(h['mismatch']) for h in runs[a, k]['fgf_history'] if h['t'] > T_C], 99)) for k in SEEDS]
                print(f'{a:10s} matching gate {all(x <= GATE for x in p99)}; p99 |mismatch|', [f'{x:.1e}' for x in p99])
    if not full['rad_all']:
        return report(got)
    ctrl = {k: runs['rad_all', k] for k in SEEDS}
    C = {a: {k: count(runs[a, k]) for k in SEEDS} for a in ARMS if full[a]}
    D = {}
    for a in ARMS[1:]:
        if not full[a]:
            continue
        rows = []
        for k in SEEDS:
            r, c = runs[a, k], ctrl[k]
            ch = diff_cells(c, r)
            s0, s1 = share(C['rad_all'][k]), share(C[a][k])
            steps = bool(r.get('steps_aligned') and c.get('steps_aligned'))
            levels = bool(r.get('levels_aligned') and c.get('levels_aligned'))
            dose = None if ch is None or not steps else [(lineage_factor(r, addr), 1 if q < p else -1) for p, q, addr in ch]
            t0, t1 = t90(c), t90(r)
            rows.append(dict(seed=k, n=None if ch is None else len(ch), dshare=None if s0 is None or s1 is None else s1 - s0,
                             later=t1 > t0, delay=t1 - t0 if (np.isfinite(t0) or np.isfinite(t1)) else 0., dose=dose,
                             marks=[None if diff_cells(c, r, t) is None else len(diff_cells(c, r, t)) for t in MARKS],
                             dist=abs(C[a][k]['icm_nanog'] - C['rad_all'][k]['icm_nanog']) + abs(C[a][k]['icm_gata6'] - C['rad_all'][k]['icm_gata6']),
                             whole=(C[a][k]['nanog'], C[a][k]['gata6']),
                             ratio=[None if not levels or class_ratio(c, t) is None or class_ratio(r, t) is None else class_ratio(r, t) / class_ratio(c, t) for t in (T32, T44)],
                             rms=[rms(c, r, t) if steps else None for t in (8., T32)],
                             rho=spearman(np.array(snap(r['step_cells'], T32)['factor']), np.array(snap(r['step_cells'], T32)['u'])) if steps else None,
                             water=next(h['water_pl'] for h in r['history'] if abs(h['t'] - END) < 1e-9)))
        D[a] = rows
        g = [e for row in rows for e, d in (row['dose'] or []) if d == 1]
        n = [e for row in rows for e, d in (row['dose'] or []) if d == -1]
        print(f'\n{a}: changed cells at 32/44/64/mid/end', [row['marks'] for row in rows])
        print('   ICM distance at 64', [row['dist'] for row in rows], ' dshare', [None if row['dshare'] is None else round(row['dshare'], 3) for row in rows])
        print('   whole N:G at 64', [row['whole'] for row in rows], ' (control', [(C['rad_all'][k]['nanog'], C['rad_all'][k]['gata6']) for k in SEEDS], ')')
        print('   90% labelling delay', [row['delay'] for row in rows])
        print('   ICM/TE sensed ratio relative to control at 32, 44', [[None if x is None else round(x, 4) for x in row['ratio']] for row in rows])
        print('   rms per-cell sensed deviation at t 8 and 32 cells', [[None if x is None else round(x, 4) for x in row['rms']] for row in rows])
        print('   rank correlation factor vs u at 32 cells', [None if row['rho'] is None else round(row['rho'], 2) for row in rows])
        print(f'   exposure of changed cells: towards GATA6 n {len(g)} mean {np.mean(g) if g else None}; towards NANOG n {len(n)} mean {np.mean(n) if n else None}')
        print('   end water', [round(row['water'], 1) for row in rows])
    if all(full[a] for a in RANDOM):
        rows = D['rad_rand1'] + D['rad_rand2']
        got['C4'] = sum(row['n'] is not None and row['n'] > 0 for row in rows) >= 4
        got['C10'] = sum(bool(row['later']) for row in rows) >= 6
        g = [e for row in rows for e, d in (row['dose'] or []) if d == 1 and e is not None]
        n = [e for row in rows for e, d in (row['dose'] or []) if d == -1 and e is not None]
        got['C9'] = bool(g) and bool(n) and np.mean(g) > np.mean(n) and all(row['dose'] is not None for row in rows)
        if full['rad_icmsrc']:
            ds, di = [row['dshare'] for row in rows], [row['dshare'] for row in D['rad_icmsrc']]
            got['C8'] = False if any(x is None for x in ds + di) else abs(np.mean(ds)) < abs(np.mean(di))
            if got['C8'] is not None and not any(x is None for x in ds + di):
                print('\nmean dshare: random', round(float(np.mean(ds)), 4), ' icmsrc', round(float(np.mean(di)), 4))
    if full['rad_mirror']:
        got['C5'] = sum(row['n'] is not None and row['n'] > 0 for row in D['rad_mirror']) >= 2
    for a, item in (('rad_mirror', 'C6'), ('rad_tesrc', 'C7')):
        if full[a]:
            ds = [row['dshare'] for row in D[a]]
            got[item] = sum(x is not None and x > 0 for x in ds) > sum(x is None or x < 0 for x in ds)
    return report(got)


def report(got):
    got = {k: (None if v is None else bool(v)) for k, v in got.items()}
    scored = {k: v for k, v in got.items() if v is not None}
    brier = sum((P[k] - float(v))**2 for k, v in scored.items()) / len(scored) if scored else None
    summary = load(OUT / 'summary.json')
    print('\noutcomes', got)
    print('scored', len(scored), 'on the forecast side', sum((P[k] >= .5) == v for k, v in scored.items()), 'Brier', brier)
    if summary is not None:
        same = summary['outcomes'] == got and (brier is None or abs(summary['brier'] - brier) < 1e-12)
        print('summary.json', 'MATCH' if same else 'MISMATCH', summary['outcomes'])


if __name__ == '__main__':
    main()
