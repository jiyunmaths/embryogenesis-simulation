"""Test whether a within-embryo difference in stack Z tracks ERK reversal persistence."""
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

import numpy as np

from benchmarks.stage_response.progenitor_erk_rank_endpoint import FLAGS
from benchmarks.stage_response.progenitor_erk_reporter_precision import DATA, HASHES
from benchmarks.stage_response.progenitor_erk_reversal_persistence import (
    REVIEW as PARENT, ROOT, TIMES, checksum,
)

REVIEW = ROOT / 'archive/study-reviews/2026-11-23-progenitor-erk-reversal-depth'
PAIR_HASH = 'fa05fb3d2b03db2e956caa6466c7bbabd70117647c3db465ae2f5e4328292359'
DRAWS = 9999


def number(value):
    return float(value) if np.isfinite(value) else None


def read_pairs():
    table = DATA / 'Lineage_2hr.csv'
    frozen = PARENT / 'pairs.json'
    if checksum(table) != HASHES[table.name] or checksum(frozen) != PAIR_HASH:
        raise ValueError('Input has changed since the parent assessment')
    pairs = json.loads(frozen.read_text())
    tracks = {(r['embryo'],r[k]): np.full((len(TIMES),4),np.nan)
              for r in pairs for k in ('gata6','nanog')}
    seen = set()
    with table.open(newline='') as handle:
        for r in csv.DictReader(handle):
            key = (r['Embryo.Id'], r['MtUniqueID'])
            t = int(r['TimeM'])
            if key not in tracks or t not in TIMES:
                continue
            if (key, t) in seen:
                raise ValueError(f'Duplicate observation {key} at {t}')
            seen.add((key, t))
            value = float(r['Value'])
            if r['TE.ICM'] == 'ICM' and not FLAGS.intersection(r['Label'].split(';')) and value > 0 and np.isfinite(value):
                tracks[key][TIMES.index(t)] = [float(r[k]) if r[k] else np.nan for k in 'XYZ'] + [value]
    groups = defaultdict(list)
    for row in pairs:
        e, g, n = row['embryo'], row['gata6'], row['nanog']
        a, b = tracks[e,g], tracks[e,n]
        diff = a-b
        if not np.array_equal(diff[:,3], np.asarray(row['g_minus_n'],float), equal_nan=True):
            raise ValueError(f'Reporter path differs from the frozen pair {e}/{g}/{n}')
        if not np.isfinite(diff[:,3]).all():
            raise ValueError('The frozen parent roster contained only complete reporter paths')
        initial = diff[0,3] < 0
        persistent = bool(np.all(diff[:,3] < 0))
        z = diff[:,2]
        groups[e].append(dict(embryo=e, gata6=g, nanog=n, initially_reversed=bool(initial),
            persistent=persistent, dx=number(diff[0,0]), dy=number(diff[0,1]), dz=number(z[0]),
            abs_dz=number(abs(z[0])), mean_dz=number(np.mean(z)), dz_path=[number(v) for v in z],
            max_abs_dz=number(np.max(abs(z))), start_gap=float(abs(np.log(a[0,3]) - np.log(b[0,3])))))
    return groups, tracks


def comparison(persistent, broken, key):
    yes = [r[key] for r in persistent if r[key] is not None]
    no = [r[key] for r in broken if r[key] is not None]
    a, b = (float(np.mean(v)) if v else None for v in (yes, no))
    return dict(persistent=len(yes), comparator=len(no), persistent_mean=a, comparator_mean=b,
                contrast=a-b if yes and no else None)


def matched_comparison(persistent, broken):
    controls = [r for r in broken if r['dz'] is not None]
    differences = []
    matches = []
    for row in persistent:
        if row['dz'] is None or not controls:
            continue
        distances = np.array([abs(c['start_gap'] - row['start_gap']) for c in controls])
        best = distances.min()
        if best > .05:
            continue
        chosen = [c for c, d in zip(controls, distances, strict=True) if abs(d-best) <= 1e-12]
        differences.append(row['dz'] - np.mean([c['dz'] for c in chosen]))
        matches.append(dict(gata6=row['gata6'], nanog=row['nanog'], log_gap_distance=float(best),
                            controls=[[r['gata6'],r['nanog']] for r in chosen]))
    return dict(matched=len(matches), contrast=float(np.mean(differences)) if matches else None, matches=matches)


def randomize_embryo(rows, tracks, rng):
    """Express the signed pair contrast as a weighted sum over distinct cells."""
    e = rows[0]['embryo']
    eligible = [r for r in rows if r['initially_reversed'] and r['dz'] is not None]
    sizes = Counter(r['persistent'] for r in eligible)
    if not sizes[True] or not sizes[False]:
        return None
    total = np.zeros(DRAWS)
    observed = 0.
    variance = 0.
    for label, sign in [('gata6',1),('nanog',-1)]:
        ids = sorted({r[label] for r in rows if np.isfinite(tracks[e,r[label]][0,2])})
        offsets = {name:i for i,name in enumerate(ids)}
        z = np.array([tracks[e,name][0,2] for name in ids])
        weight = np.zeros(len(ids))
        for row in eligible:
            p = row['persistent']
            weight[offsets[row[label]]] += sign * (1 if p else -1) / sizes[p]
        if not np.isclose(weight.sum(), 0):
            raise ValueError('A class-specific stack origin would change the contrast')
        observed += np.dot(z,weight)
        # Under a permutation without replacement the variance of the linear
        # statistic is the sample variance of z times the centered sum of squared weights.
        if len(z) > 1:
            variance += z.var(ddof=1) * np.square(weight-weight.mean()).sum()
        shuffled = rng.permuted(np.broadcast_to(z,(DRAWS,len(z))),axis=1)
        total += (shuffled*weight).sum(axis=1)
    return float(observed), total, float(variance)


def describe(values):
    x = np.array([v for v in values if v is not None],float)
    if not len(x):
        return dict(embryos=0, mean=None, interval=None, leave_one_out=None)
    bootstrap = np.random.default_rng(2026112306).choice(x, size=(10000,len(x))).mean(axis=1)
    leave = (x.sum()-x)/(len(x)-1) if len(x)>1 else None
    return dict(embryos=len(x), mean=float(x.mean()), interval=np.quantile(bootstrap,[.025,.975]).tolist(),
                leave_one_out=[float(leave.min()),float(leave.max())] if leave is not None else None)


def main():
    groups, tracks = read_pairs()
    units, nulls, variances = [], [], []
    rng = np.random.default_rng(2026112307)
    fields = ('dz','abs_dz','mean_dz','dx','dy')
    for e, rows in sorted(groups.items()):
        yes = [r for r in rows if r['persistent']]
        no = [r for r in rows if r['initially_reversed'] and not r['persistent']]
        comparisons = {key:comparison(yes,no,key) for key in fields}
        null = randomize_embryo(rows, tracks, rng)
        if null is not None:
            observed, shuffled, variance = null
            if not np.isclose(observed,comparisons['dz']['contrast']):
                raise ValueError('Cell-weight and pair averages disagree')
            nulls.append(shuffled)
            variances.append(variance)
        rates = {}
        for group, near in [('near',True),('far',False)]:
            selected = [r for r in yes+no if r['abs_dz'] is not None and (r['abs_dz']<=5)==near]
            n = len(selected)
            rates[group] = dict(persistent=sum(r['persistent'] for r in selected), total=n,
                                rate=sum(r['persistent'] for r in selected)/n if n else None)
        units.append(dict(embryo=e, comparisons=comparisons, match=matched_comparison(yes,no), rates=rates))
    stats = {k:describe([u['comparisons'][k]['contrast'] for u in units]) for k in fields}
    informative = [u for u in units if u['comparisons']['dz']['contrast'] is not None]
    if not informative:
        raise ValueError('No same-embryo comparison available')
    null = np.mean(nulls,axis=0)
    extreme = int((abs(null) >= abs(stats['dz']['mean'])-1e-12).sum())
    pairs = [p for rows in groups.values() for p in rows]
    reversed_pairs = [p for p in pairs if p['initially_reversed']]
    persistent = [p for p in pairs if p['persistent']]
    matched = describe([u['match']['contrast'] for u in units])
    matched['pairs'] = sum(u['match']['matched'] for u in units)
    rates = {}
    for key in ('near','far'):
        rates[key] = describe([u['rates'][key]['rate'] for u in units])
        for v in ('persistent','total'):
            rates[key][v] = sum(u['rates'][key][v] for u in units)
    report = dict(total_pairs=len(pairs), initially_reversed=len(reversed_pairs), persistent=len(persistent),
        primary=stats['dz'], sensitivity=stats, matched=matched, pairs_in_primary={
            k:sum(u['comparisons']['dz'][k] for u in informative) for k in ('persistent','comparator')},
        primary_means={k:float(np.mean([u['comparisons']['dz'][k] for u in informative]))
                       for k in ('persistent_mean','comparator_mean')},
        p=(extreme+1)/(DRAWS+1), extreme=extreme, shuffles=DRAWS,
        null_interval=np.quantile(null,[.025,.975]).tolist(), null_mean=float(null.mean()),
        null_sd=float(null.std(ddof=1)), exact_null_sd=float(np.sqrt(sum(variances))/len(variances)),
        near_throughout=sum(p['max_abs_dz'] is not None and p['max_abs_dz']<=5 for p in persistent),
        persistent_complete_z=sum(p['max_abs_dz'] is not None for p in persistent), rates=rates,
        missing_baseline_z=sum(p['dz'] is None for p in reversed_pairs),
        incomplete_z=sum(p['max_abs_dz'] is None for p in reversed_pairs),
        hashes={p.name:checksum(p) for p in (DATA/'Lineage_2hr.csv',PARENT/'pairs.json',Path(__file__),
                    ROOT/'docs/progenitor_erk_reversal_depth_protocol.md')})
    REVIEW.mkdir(parents=True,exist_ok=True)
    for name,obj in [('summary',report),('embryos',units),('pairs',pairs)]:
        (REVIEW/(name+'.json')).write_text(json.dumps(obj,indent=1,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
