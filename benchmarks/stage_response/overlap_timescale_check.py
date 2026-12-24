"""overlap-timescale-check-v1: like-for-like overlap and time-scale check (saved files, no integration).

Part A classifies starting-littermate cells and synthetic cells drawn from saved model states with
the same fixed cuts, then asks which measurement noise each latent state needs to match the overlap
AUCs and whether that noise also gives the within-DP SDs. It scores no circuit and adopts no noise.
Part B reads how long coexpressing fractions take to fall from 0.77 to 0.10 in saved shams.

Protocol: docs/overlap_timescale_check_protocol.json (draft: docs/overlap_timescale_check_protocol_DRAFT.md).
Modes: smoke (prints checks only, writes nothing) and run (refuses without the protocol).
"""
from __future__ import annotations

import argparse
import json
import math
import platform
import sys
import time
from pathlib import Path

import numpy as np

from benchmarks.stage_response import high_both_progenitor as H
from embryo.reporting import write_json

PROTOCOL = H.REPO/'docs/overlap_timescale_check_protocol.json'
REQ = H.OUTROOT/'high-both-requalify-v1'
REPAIR_ROWS = H.REPAIR_ROWS
CELLS = H.CALIBRATION_CELLS
SEED = 20261126
GRID = np.round(np.arange(25)*0.05, 2)          # noise SD in data-log units
DATASETS = 200
BOOTSTRAPS = 2000
MIN_CELLS = 10
MAX_UNAVAILABLE = 0.2                           # of bootstrap replicates
ARMS = [('abrupt', 0.)]+[(a, t) for a in ('sync', 'async', 'wide', 'gain') for t in H.TAUS]
START_FRACTION, END_FRACTION = 0.77, 0.10
HALF_LIVES, PRIMARY_HALF_LIFE = (0.5, 2.3, 6.0), 2.3
WINDOWS = (8., 24.)
CHOSEN, HELD_BACK = ('auc_N', 'auc_G'), ('sd_dp_N', 'sd_dp_G')
EPI, PRE, DP, DN = 0, 1, 2, 3


# ---------------------------------------------------------------- observation rule
def quadrant(x, cuts):
    """Classes from (log NANOG, log GATA6); equality is low."""
    n, g = x[..., 0] > cuts[0], x[..., 1] > cuts[1]
    return np.where(n & g, DP, np.where(n, EPI, np.where(g, PRE, DN)))


def fast_auc(a, b):
    """P(a > b) + P(a = b)/2."""
    b = np.sort(b)
    return float(np.mean((np.searchsorted(b, a, 'left')+np.searchsorted(b, a, 'right'))/2.)/b.size)


def statistics(x, c):
    """Overlap AUCs and within-DP SDs (NaN where a class is too small)."""
    e, p, d = x[c == EPI], x[c == PRE], x[c == DP]
    ok = lambda *v: all(len(u) >= MIN_CELLS for u in v)
    return dict(auc_N=fast_auc(e[:, 0], d[:, 0]) if ok(e, d) else math.nan,
                auc_G=fast_auc(p[:, 1], d[:, 1]) if ok(p, d) else math.nan,
                sd_dp_N=float(d[:, 0].std(ddof=1)) if ok(d) else math.nan,
                sd_dp_G=float(d[:, 1].std(ddof=1)) if ok(d) else math.nan)


def load_data():
    rows = [r for r in json.loads(CELLS.read_text())
            if r['Xpoint'] == 'sp' and r['Treatment'] == 'Littermate' and r['TE_ICM'] == 'ICM']
    x = np.array([[float(r['CH5.ebLogCor']), float(r['CH4.ebLogCor'])] for r in rows])
    label = np.array([r['Identity.km'] for r in rows])
    return dict(x=x, label=label, embryo=np.array([r['Embryo_ID'] for r in rows]),
                litter=np.array([r['Experiment'] for r in rows]))


def medians(data):
    return {k: np.median(data['x'][data['label'] == k], axis=0) for k in ('EPI', 'PRE')}


def cuts_from(med):
    return (med['EPI']+med['PRE'])/2.


def data_intervals(data, cuts, boots=BOOTSTRAPS):
    c = quadrant(data['x'], cuts)
    point = statistics(data['x'], c)
    by = {}
    for e, l in sorted(set(zip(data['embryo'], data['litter']))):
        by.setdefault(l, []).append(np.flatnonzero(data['embryo'] == e))
    rng = np.random.default_rng([SEED, 9])
    reps = {k: [] for k in point}
    for _ in range(boots):
        idx = np.concatenate([g[j] for g in by.values() for j in rng.integers(0, len(g), len(g))])
        for k, v in statistics(data['x'][idx], c[idx]).items():
            reps[k].append(v)
    loo = [statistics(data['x'][m], c[m]) for m in (data['litter'] != l for l in by)]
    out = {}
    for k, v in reps.items():
        v = np.array(v); ok = v[np.isfinite(v)]
        extra = [s[k] for s in loo if math.isfinite(s[k])]
        lo, hi = np.percentile(ok, [2.5, 97.5]) if ok.size else (math.nan, math.nan)
        out[k] = dict(point=point[k], lo=float(min([lo]+extra)), hi=float(max([hi]+extra)),
                      unavailable=float(1-ok.size/v.size), loo=[s[k] for s in loo])
    return out, c


# ---------------------------------------------------------------- latent states and map
def part_a_pools(p):
    """Latent (G, N) cells per model: dicts of N-band, G-band and DP-like cells."""
    rows = json.loads(REPAIR_ROWS.read_text())
    sh = [r for r in rows if r['task'][1] == 'hetero' and r['task'][4] == 'sham' and r['task'][6] == 'BDF'
          and not r.get('skipped')]
    g = np.concatenate([r['end_G'] for r in sh]); n = np.concatenate([r['end_N'] for r in sh])
    b = np.concatenate([r['end_bands'] for r in sh])
    cell = lambda m: np.column_stack([g[m], n[m]])
    pools = {'M0': dict(N=cell(b == 'N'), G=cell(b == 'G'), D=cell(b == 'C'))}
    ends_N, ends_G, hb, every = [], [], [], []
    for tau in H.TAUS:
        with np.load(REQ/f'cases/sync-{int(tau)}-sham.npz') as a:
            cls, GN = a['cls'][0], a['GN'][0].astype(float)
        u = math.ceil(tau*math.log(1/0.6))-1
        ends_N.append(GN[-1][cls[-1] == 0]); ends_G.append(GN[-1][cls[-1] == 1])
        hb.append(GN[u][cls[u] == 4]); every.append(GN[u].reshape(-1, 2))
    lineage = dict(N=np.concatenate(ends_N), G=np.concatenate(ends_G))
    pools['M1'] = dict(**lineage, D=np.concatenate(hb))
    pools['M1_all'] = dict(**lineage, D=np.concatenate(every))
    return pools


def reference_levels(p):
    """Model (high, low) levels per marker at F_REF: N band and G band."""
    st = H.single_stable_states(p, H.F_REF, 0.)
    codes = [int(H.activity_bands(np.array([y[0]]), np.array([y[1]]), H.published_bounds(p))[0]) for y in st]
    nb = [y for y, c in zip(st, codes) if c == 0][0]; gb = [y for y, c in zip(st, codes) if c == 1][0]
    return dict(N=(float(nb[1]), float(gb[1])), G=(float(gb[0]), float(nb[0])))


def affine_map(levels, med):
    """signal = b + a*concentration, matching both medians where b >= 0, otherwise b = 0 and the high median."""
    out = {}
    for j, (m, hi_lab, lo_lab) in enumerate((('N', 'EPI', 'PRE'), ('G', 'PRE', 'EPI'))):
        hi, lo = levels[m]
        sh, sl = math.exp(med[hi_lab][j]), math.exp(med[lo_lab][j])
        a = (sh-sl)/(hi-lo); b = sh-a*hi
        out[m] = (a, b, True) if b >= 0 else (sh/hi, 0., False)
    return out


def to_signal(gn, mp):
    """Latent (G, N) to log (NANOG, GATA6) signal."""
    a, b, _ = mp['N']; ag, bg, _ = mp['G']
    return np.column_stack([np.log(b+a*np.maximum(gn[:, 1], 1e-9)), np.log(bg+ag*np.maximum(gn[:, 0], 1e-9))])


def anchor_signal(gn, levels, med, slopes):
    """Log-linear sensitivity map (Part S slopes: model-log per data-log unit)."""
    N = med['EPI'][0]+np.log(np.maximum(gn[:, 1], 1e-9)/levels['N'][0])/slopes['N']
    G = med['PRE'][1]+np.log(np.maximum(gn[:, 0], 1e-9)/levels['G'][0])/slopes['G']
    return np.column_stack([N, G])


def mixture_counts(label):
    """Cells per latent type over the whole cohort (embryo author-label counts; DN dropped)."""
    return {k: int((label == a).sum()) for k, a in (('N', 'EPI'), ('G', 'PRE'), ('D', 'DP'))}


def synthetic_means(pool, signal, counts, cuts, seed_stream, model_code, grid=GRID, datasets=DATASETS):
    """Mean statistics over synthetic datasets for every (s_N, s_G); common random numbers across pairs."""
    sums = np.zeros((len(grid), len(grid), 4)); available = np.zeros((len(grid), len(grid)))
    for k in range(datasets):
        rng = np.random.default_rng([SEED, seed_stream, model_code, k])
        gn = np.concatenate([pool[t][rng.integers(0, len(pool[t]), counts[t])] for t in 'NGD'])
        base, eps = signal(gn), rng.standard_normal((len(gn), 2))
        for i, sn in enumerate(grid):
            for j, sg in enumerate(grid):
                x = base+eps*np.array([sn, sg])
                s = statistics(x, quadrant(x, cuts))
                v = [s[q] for q in CHOSEN+HELD_BACK]
                if np.all(np.isfinite(v)):
                    sums[i, j] += v; available[i, j] += 1
    with np.errstate(invalid='ignore', divide='ignore'):
        means = sums/available[..., None]
    means[available < datasets] = np.nan         # unavailable in any dataset means unavailable, not zero
    return means, available


def attainability(means, intervals, grid=GRID):
    inside = lambda q, v: (v >= intervals[q]['lo']) & (v <= intervals[q]['hi'])
    ch = [inside(q, means[..., i]) for i, q in enumerate(CHOSEN)]
    hb = [inside(q, means[..., i+2]) for i, q in enumerate(HELD_BACK)]
    match = ch[0] & ch[1]
    full = match & hb[0] & hb[1]
    pairs = lambda m: [[float(grid[i]), float(grid[j])] for i, j in np.argwhere(m)]
    return dict(attains=bool(full.any()), matching_pairs=pairs(match), attaining_pairs=pairs(full),
                matching_statistics=[dict(s_N=float(grid[i]), s_G=float(grid[j]),
                                          **{q: float(means[i, j, k]) for k, q in enumerate(CHOSEN+HELD_BACK)})
                                     for i, j in np.argwhere(match)])


def part_a(datasets=DATASETS, boots=BOOTSTRAPS, grid=GRID):
    p = H.params()
    data = load_data()
    med = medians(data); cuts = cuts_from(med)
    intervals, cls = data_intervals(data, cuts, boots)
    levels = reference_levels(p); mp = affine_map(levels, med); slopes = H.anchor_slopes(p)
    pools, counts = part_a_pools(p), mixture_counts(data['label'])
    maps = dict(affine=lambda gn: to_signal(gn, mp), anchor=lambda gn: anchor_signal(gn, levels, med, slopes))
    out = dict(cuts=cuts.tolist(), medians={k: v.tolist() for k, v in med.items()}, map={k: list(v) for k, v in mp.items()},
               anchor_slopes=slopes, levels=levels, counts=counts, data_intervals=intervals,
               data_class_counts={n: int((cls == c).sum()) for n, c in (('EPI', EPI), ('PRE', PRE), ('DP', DP), ('DN', DN))},
               pool_sizes={m: {k: len(v) for k, v in q.items()} for m, q in pools.items()}, models={})
    codes = {'M0': 0, 'M1': 1, 'M1_all': 2}
    author = statistics(data['x'], np.array([dict(EPI=EPI, PRE=PRE, DP=DP, DN=DN)[l] for l in data['label']]))
    out['author_label_statistics'] = author
    for name in codes:
        for mname, sig in maps.items():
            if (name == 'M1_all') and mname == 'anchor':
                continue
            key = f'{name}/{mname}'
            means, av = synthetic_means(pools[name], sig, counts, cuts, 1, codes[name], grid, datasets)
            out['models'][key] = attainability(means, intervals, grid)
            out['models'][key]['unavailable_fraction'] = float(np.mean(av < datasets))
            if mname == 'affine' and name in ('M0', 'M1'):       # second seed for the Monte Carlo check
                m2, _ = synthetic_means(pools[name], sig, counts, cuts, 2, codes[name], grid, datasets)
                out['models'][key]['attains_second_seed'] = attainability(m2, intervals, grid)['attains']
    a1, a2 = out['models']['M0/affine']['attains'], out['models']['M1/affine']['attains']
    out['items'] = dict(A1_M0_attains=a1, A2_M1_attains=a2, A3_exactly_one=a1 != a2)
    zero = {}                                  # zero noise keeps latent types in their quadrants
    for name in ('M0', 'M1'):
        q = [quadrant(maps['affine'](pools[name][t]), cuts) for t in 'NGD']
        zero[name] = bool(np.all(q[0] == EPI) and np.all(q[1] == PRE) and np.all(q[2] == DP))
    out['checks'] = dict(
        counts=len(data['x']) == 190 and len(set(data['embryo'])) == 9 and len(set(data['litter'])) == 4,
        zero_noise_labels=all(zero.values()),
        bootstrap_available=max(v['unavailable'] for v in intervals.values()) <= MAX_UNAVAILABLE,
        monte_carlo=all(out['models'][f'{m}/affine']['attains'] == out['models'][f'{m}/affine']['attains_second_seed']
                        for m in ('M0', 'M1')))
    return out


# ---------------------------------------------------------------- Part B
def fraction_series(cls, coexpressing=(2, 4)):
    """Mean over histories of the fraction of cells in the given classes; cls is (units, histories, cells)."""
    return np.isin(cls, coexpressing).mean(axis=2).mean(axis=1)


def duration(series, start=START_FRACTION, end=END_FRACTION):
    """Model time from the first sample <= start to the first <= end; None if either never happens."""
    i = np.flatnonzero(series <= start+1e-12); j = np.flatnonzero(series <= end+1e-12)   # rounding at exact fractions
    return float(j[0]-i[0]) if i.size and j.size else None


def duration_loop(cls, coexpressing=(2, 4), start=START_FRACTION, end=END_FRACTION):
    """Independent recomputation from raw classes, cell by cell."""
    t0 = t1 = None
    for u in range(cls.shape[0]):
        per = [sum(int(c) in coexpressing for c in cls[u, h])/cls.shape[2] for h in range(cls.shape[1])]
        f = math.fsum(per)/len(per)
        if t0 is None and f <= start+1e-12:
            t0 = u
        if t1 is None and f <= end+1e-12:
            t1 = u
            break
    return float(t1-t0) if t0 is not None and t1 is not None else None


def to_hours(units, half_life):
    return units*half_life/math.log(2.)


def feasible(units, hours, half_life):
    return units is not None and to_hours(units, half_life) <= hours


def part_b():
    out, durations, ok = {}, {}, True
    for arm, tau in ARMS:
        with np.load(REQ/f'cases/{arm}-{int(tau)}-sham.npz') as a:
            cls = a['cls'][0]
        d = duration(fraction_series(cls)); d2 = duration_loop(cls)
        ok = ok and ((d is None and d2 is None) or (d is not None and d2 is not None and abs(d-d2) < 1e-9))
        do = duration(fraction_series(cls, (2, 4, 3)))
        series = fraction_series(cls)
        out[f'{arm}-{int(tau)}'] = dict(
            D_units=d, D_units_counting_other=do, end_fraction=float(series[-1]),
            D_hours={str(t): (to_hours(d, t) if d is not None else None) for t in HALF_LIVES},
            longest_feasible_half_life={str(w): (math.log(2.)*w/d if d else None) for w in WINDOWS})
        durations[(arm, tau)] = d
    b1 = any(feasible(d, WINDOWS[0], PRIMARY_HALF_LIFE) for d in durations.values())
    b2 = any(feasible(d, WINDOWS[1], HALF_LIVES[0]) for d in durations.values())
    p, l, guess = H.params(), H.lig(), None
    for A in (1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1, 0.05, 0.02, 0.0):
        hp = H.homogeneous_point(p, l, A, guess); guess = np.r_[hp['state'], hp['F']]
    return dict(arms=out, items=dict(B1_8h_at_primary_half_life=b1, B2_24h_at_0p5h=b2),
                eigenvalues_A0=dict(homogeneous=hp['homogeneous_max_real'], antisymmetric=hp['antisymmetric_max_real'],
                                    residual=hp['residual']),
                checks=dict(duration_recomputed=bool(ok), start_residual=hp['residual'] <= 1e-10))


# ---------------------------------------------------------------- main
def finite(v):
    """Replace non-finite numbers by None so unavailable statistics are saved, not a crash."""
    if isinstance(v, dict):
        return {k: finite(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [finite(x) for x in v]
    return None if isinstance(v, (float, np.floating)) and not math.isfinite(v) else v


def input_paths():
    return [CELLS, REPAIR_ROWS, REQ/'rows.json']+[REQ/f'cases/{a}-{int(t)}-sham.npz' for a, t in ARMS]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode', choices=('smoke', 'run'), required=True)
    ap.add_argument('--output')
    a = ap.parse_args(argv)
    started = time.time()
    if a.mode == 'smoke':                      # real inputs, reduced size; only checks and timing are printed
        A = part_a(datasets=2, boots=50, grid=GRID[::6]); B = part_b()
        A['checks'].pop('monte_carlo')         # meaningless at this size
        print(json.dumps(dict(checks_A=A['checks'], checks_B=B['checks'], seconds=round(time.time()-started, 1))))
        return None
    if not PROTOCOL.exists():
        raise SystemExit('not registered')
    proto = json.loads(PROTOCOL.read_text())
    wrong = [k for k, v in proto['input_sha256'].items() if H.X.B.digest(Path(k)) != v]
    if wrong or set(proto['input_sha256']) != {str(q) for q in input_paths()}:
        raise SystemExit(f'inputs differ from registration: {wrong}')
    out = Path(a.output); out.mkdir(parents=True, exist_ok=False)
    A, B = part_a(), part_b()
    rows = json.loads((REQ/'rows.json').read_text())
    checks = dict(**{f'A_{k}': v for k, v in A['checks'].items()}, **{f'B_{k}': v for k, v in B['checks'].items()},
                  B_rows=len(rows) == 504, inputs=True)
    result = dict(version='overlap-timescale-check-v1', checks=checks, qualified=all(checks.values()),
                  items={**A['items'], **B['items']}, part_A=A, part_B=B, seconds=time.time()-started,
                  python=sys.version.split()[0], numpy=np.__version__, platform=platform.platform(),
                  protocol_sha256=H.X.B.digest(PROTOCOL))
    write_json(out/'result.json', finite(result))
    return result


if __name__ == '__main__':
    main()
