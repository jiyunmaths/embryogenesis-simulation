"""Independent check of fgf4-own-signal-v1.  Written before any outcome was read.

Reads the run files and fgf4-location-controls-v1's runs directly.  Recomputes, with its own code: completeness; the
categorical replay of the controls study's five arms; the labels changed from the control at 64 cells (matched by
address); for each placement the changes the own-read-only and field-only arms share with the full arm; the lineage
exposure of changed cells and the sign rule; the ICM NANOG share from the saved u and v; the blind arm's moves; every
forecast and the Brier score.  Checks at every recorded step that the factors follow the placement rule (the random
order from its own BLAKE2b keys) and that the added term follows the arm's mode.  Compares with summary.json.
Reports, unscored: changed cells at every mark, whole-embryo N:G, the ICM shift of every arm, the 90% labelling delay,
the per-cell sensed deviation at t = 8, the size of the added term, the quasi-static own-read share and the self share
of the placement's deviation at t = 8, and the end water.  Imports nothing from the study.
"""
import hashlib, json
from pathlib import Path

import numpy as np

B = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT, CTL = B / 'fgf4-own-signal-v1', B / 'fgf4-location-controls-v1/runs'
SEEDS = (1311, 1312, 1313, 1314, 1315)
ARMS = dict(rad_all=(None, 'full'), rad_blind=(None, 'blind'),
            rad_icmsrc=('icm', 'full'), rad_icm_self=('icm', 'self'), rad_icm_field=('icm', 'field'),
            rad_mirror=('mirror', 'full'), rad_mirror_self=('mirror', 'self'), rad_mirror_field=('mirror', 'field'),
            rad_rand1=('rand1', 'full'), rad_rand1_self=('rand1', 'self'), rad_rand1_field=('rand1', 'field'),
            rad_rand2=('rand2', 'full'), rad_rand2_self=('rand2', 'self'), rad_rand2_field=('rand2', 'field'))
FULL = dict(icm='rad_icmsrc', mirror='rad_mirror', rand1='rad_rand1', rand2='rad_rand2')
REPLAYS = ('rad_all', 'rad_icmsrc', 'rad_mirror', 'rad_rand1', 'rad_rand2')
SALT = {'rand1': 'fgf4-location-controls-v1/rand1', 'rand2': 'fgf4-location-controls-v1/rand2'}
P = dict(O1=.90, O2=.80, O3=.80, O4=.55, O5=.65, O6=.80, O7=.75, O8=.70, O9=.35, O10=.45, O11=.25)
T32, T44, T64, MID, END = 9.125, 12.125, 18.625, 28.125, 34.5
MARKS = (T32, T44, T64, MID, END)
CUT, T_C, T_W = .4, 4.5, 10.


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def done(r):
    return r is not None and 'error' not in r and r['reached'] == r['planned_end']


def good(r):
    if not done(r) or not all(r.get(x) for x in ('layer_aligned', 'levels_aligned', 'steps_aligned', 'own_aligned')):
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


def new_labels(ctrl, r, t=T64):
    """{address: new label} where the arm's label differs from the control's; None if the addresses differ."""
    x, y = snap(ctrl['layer_cells'], t), snap(r['layer_cells'], t)
    if x['addresses'] != y['addresses']:
        return None
    return {addr: q for addr, p, q in zip(x['addresses'], x['labels'], y['labels']) if p != q}


def directions(ctrl, r, t=T64):
    x, y = snap(ctrl['layer_cells'], t), snap(r['layer_cells'], t)
    return {addr: (1 if q < p else -1) for addr, p, q in zip(x['addresses'], x['labels'], y['labels']) if p != q}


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


def same_as(r, old):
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


def rules(arm, r):
    """Largest relative deviation of the factors from the placement rule, whether the order is right, largest
    deviation of the added coefficient from the mode's rule, and whether every local own read is positive."""
    source, mode = ARMS[arm]
    scale = {round(h['t'], 8): h['scale'] for h in r['fgf_history']}
    worst, order_ok, kworst, positive = 0., True, 0., True
    for s in r['step_cells']:
        f, u, base, loc, kap = (np.array(s[x], float) for x in ('factor', 'u', 'base', 'local', 'kappa'))
        if mode == 'full':
            want = np.zeros_like(f)
        elif mode == 'blind':
            want = -loc * base
        else:
            want = (1. if mode == 'self' else -1.) * loc * (f - 1.) * base
        kworst = max(kworst, float(np.max(np.abs(kap - want))) / max(float(np.max(np.abs(loc * base))), 1e-300))
        positive &= len(loc) < 2 or bool(np.all(loc > 0.))
        if s['t'] <= T_C + 1e-9 or source is None:
            worst = max(worst, float(np.max(np.abs(f - 1.))))
            continue
        k = scale[round(s['t'], 8)]
        if source == 'icm':
            worst = max(worst, float(np.max(np.abs(f / (rep(u) * k) - 1.))))
            continue
        worst = max(worst, float(np.max(np.abs(np.sort(f) / (np.sort(rep(u)) * k) - 1.))))
        if source == 'mirror':
            seq = f[np.argsort(-u, kind='stable')]
        else:
            keys = [blake(a, SALT[source]) for a in s['addresses']]
            seq = f[sorted(range(len(keys)), key=keys.__getitem__)]
        order_ok &= bool(np.all(np.diff(seq) <= 0.))
    return worst, order_ok, kworst, positive


def rms(a, b, t):
    x, y = snap(a['step_cells'], t), snap(b['step_cells'], t)
    if x is None or y is None or x['addresses'] != y['addresses']:
        return None
    return float(np.sqrt(np.mean((np.array(y['sensed']) / np.array(x['sensed']) - 1.)**2)))


def quasi(r, t=8.):
    s = snap(r['step_cells'], t)
    own, lev = np.array(s['own_local'], float), np.array(s['level'], float)
    ds, dt = np.array(s['dev_self'], float), np.array(s['dev_total'], float)
    added = np.abs(np.array(s['added'], float)) / np.array(s['sensed'], float)
    return (float(np.median(own / lev)), float(np.var(ds) / np.var(dt)) if np.var(dt) > 0 else None,
            float(np.corrcoef(ds, dt)[0, 1]) if np.var(ds) > 0 and np.var(dt) > 0 else None, float(np.median(added)))


def follows(e, d):
    return (d == 1 and e > 1.) or (d == -1 and e < 1.)


def main():
    runs = {(a, k): load(OUT / 'runs' / f'{a}-supply-{k}.json') for a in ARMS for k in SEEDS}
    print('finished', sum(done(r) for r in runs.values()), 'of', len(runs), '; clean and aligned', sum(good(r) for r in runs.values()))
    built = [r['own_built'] - len(r['history']) for r in runs.values() if done(r)]
    print('routed networks per step: built minus history rows', sorted(set(built)))
    full = {a: all(done(runs[a, k]) for k in SEEDS) for a in ARMS}
    got = dict.fromkeys(P)
    for a in REPLAYS:
        if full[a]:
            rep_ = [same_as(runs[a, k], load(CTL / f'{a}-supply-{k}.json')) for k in SEEDS]
            print(f'{a:16s} replay of the controls study (categorical): {rep_}')
            if a == 'rad_all':
                got['O1'] = all(x is True for x in rep_)
    if full['rad_rand1'] and full['rad_rand2']:
        got['O2'] = all(same_as(runs[a, k], load(CTL / f'{a}-supply-{k}.json')) is True for a in ('rad_rand1', 'rad_rand2') for k in SEEDS)
    for a in ARMS:
        if full[a]:
            checks = [rules(a, runs[a, k]) for k in SEEDS if good(runs[a, k])]
            if checks:
                print(f'{a:16s} placement: max rel. deviation {max(c[0] for c in checks):.1e}, order {all(c[1] for c in checks)}; '
                      f'added term: max rel. deviation {max(c[2] for c in checks):.1e}; local own read positive {all(c[3] for c in checks)}')
    if not full['rad_all']:
        return report(got)
    ctrl = {k: runs['rad_all', k] for k in SEEDS}
    C = {a: {k: count(runs[a, k]) for k in SEEDS} for a in ARMS if full[a]}
    D = {}
    for a in ARMS:
        if a == 'rad_all' or not full[a]:
            continue
        rows = []
        for k in SEEDS:
            r, c = runs[a, k], ctrl[k]
            moves = new_labels(c, r)
            dirs = directions(c, r)
            steps = bool(r.get('steps_aligned') and c.get('steps_aligned'))
            s0, s1 = share(C['rad_all'][k]), share(C[a][k])
            t0, t1 = t90(c), t90(r)
            rows.append(dict(seed=k, moves=moves, n=None if moves is None else len(moves),
                             dose=None if moves is None or not steps else [(lineage_factor(r, addr), dirs[addr]) for addr in moves],
                             dshare=None if s0 is None or s1 is None else s1 - s0,
                             marks=[None if new_labels(c, r, t) is None else len(new_labels(c, r, t)) for t in MARKS],
                             whole=(C[a][k]['nanog'], C[a][k]['gata6']), delay=t1 - t0 if (np.isfinite(t0) or np.isfinite(t1)) else 0.,
                             rms8=rms(c, r, 8.) if steps else None, quasi=quasi(r) if r.get('own_aligned') else None,
                             to=None if moves is None else [sum(v == 1 for v in moves.values()), sum(v == -1 for v in moves.values()), sum(v == 0 for v in moves.values())],
                             water=next(h['water_pl'] for h in r['history'] if abs(h['t'] - END) < 1e-9)))
        D[a] = rows
        pairs = [p for row in rows for p in (row['dose'] or []) if p[0] is not None]
        print(f'\n{a}: changed cells at 32/44/64/mid/end', [row['marks'] for row in rows])
        print('   whole N:G at 64', [row['whole'] for row in rows], ' (control', [(C['rad_all'][k]['nanog'], C['rad_all'][k]['gata6']) for k in SEEDS], ')')
        print('   dshare', [None if row['dshare'] is None else round(row['dshare'], 3) for row in rows], ' moves to N/G/unlabelled', [row['to'] for row in rows])
        print('   90% labelling delay', [row['delay'] for row in rows], ' rms sensed deviation at t 8', [None if row['rms8'] is None else round(row['rms8'], 4) for row in rows])
        print('   quasi-static at t 8 (own share, self var share, corr, |added|/sensed)', [None if row['quasi'] is None else tuple(None if x is None else round(x, 4) for x in row['quasi']) for row in rows])
        print(f'   sign rule: {sum(follows(e, d) for e, d in pairs)} of {len(pairs)} changed cells', '  end water', [round(row['water'], 1) for row in rows])
    split = {}
    for p, fa in FULL.items():
        arms = dict(full=fa, self=f'rad_{p}_self', field=f'rad_{p}_field')
        if not all(full[a] for a in arms.values()):
            continue
        split[p] = {}
        for m in ('self', 'field'):
            rows = []
            for rf, rp in zip(D[arms['full']], D[arms[m]]):
                if rf['moves'] is None or rp['moves'] is None:
                    rows.append(None)
                else:
                    rows.append((len(rf['moves']), sum(rp['moves'].get(a) == y for a, y in rf['moves'].items())))
            split[p][m] = rows
        split[p]['n'] = {m: [row['n'] for row in D[arms[m]]] for m in ('full', 'self', 'field')}
        print(f'\n{p}: changed cells full/self/field', split[p]['n'], '; full changes made the same way by self', split[p]['self'], 'by field', split[p]['field'])
    rand = ('rand1', 'rand2')
    if all(p in split for p in rand):
        ns = [x for p in rand for x in split[p]['n']['self']]
        got['O3'] = all(x is not None for x in ns) and sum(x > 0 for x in ns) >= 4
        pr = [x for p in rand for x in split[p]['self']]
        if any(x is None for x in pr):
            got['O4'] = False
        else:
            nf, nsame = sum(x[0] for x in pr), sum(x[1] for x in pr)
            print('random: full changes', nf, 'made the same way by the own-read-only arms', nsame)
            got['O4'] = bool(nf) and nsame / nf >= .6
        tf = [x for p in rand for x in split[p]['n']['full']]
        tfi = [x for p in rand for x in split[p]['n']['field']]
        got['O5'] = False if any(x is None for x in tf + tfi) else sum(tfi) < sum(tf)
        print('random totals full / field:', None if got['O5'] is False and any(x is None for x in tf + tfi) else (sum(tf), sum(tfi)))
    for m, item, group in (('self', 'O6', tuple(FULL)), ('field', 'O7', rand)):
        if not all(p in split for p in group):
            continue
        rows = [row for p in group for row in D[f'rad_{p}_{m}']]
        pairs = [pp for row in rows for pp in (row['dose'] or []) if pp[0] is not None]
        n, fol = len(pairs), sum(follows(e, d) for e, d in pairs)
        print(f'{m} arms ({", ".join(group)}): sign rule {fol} of {n}')
        if any(row['dose'] is None for row in rows):
            got[item] = False
        elif m == 'self':
            got[item] = n >= 5 and fol / n >= .7
        else:
            got[item] = n < 5 or fol / n < .7
    for a, item in (('rad_icm_self', 'O8'), ('rad_icm_field', 'O11')):
        if full[a]:
            ds = [row['dshare'] for row in D[a]]
            got[item] = all(x is not None for x in ds) and float(np.mean(ds)) < 0. and sum(x < 0. for x in ds) >= 2
    if full['rad_blind']:
        rows = D['rad_blind']
        got['O9'] = sum(row['n'] is not None and row['n'] > 0 for row in rows) >= 3
        got['O10'] = False if any(row['to'] is None for row in rows) else sum(row['to'][0] for row in rows) > sum(row['to'][1] for row in rows)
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
