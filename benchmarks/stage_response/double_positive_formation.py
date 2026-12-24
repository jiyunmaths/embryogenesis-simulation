"""Apply one frozen, within-preparation observation rule to reporter and circuit paths."""
import itertools
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from benchmarks.stage_response.double_positive_formation_replay import AGES, DATA, HALF
from benchmarks.stage_response.progenitor_circuit_erk_order import BASE, ROOT, sha
from benchmarks.stage_response.raw_division import topology, verify_split

MOVIES = BASE / 'saiz2016-stage-response'
REVIEW = ROOT / 'archive/study-reviews/2026-11-23-double-positive-formation'


def classify(markers, baseline, low):
    """Raw arrays have NANOG then GATA6 along their last axis."""
    reference = baseline[np.isfinite(baseline).all(axis=1)]
    if len(reference) < 8:
        raise ValueError('Too few baseline joint readings')
    lower, upper = np.quantile(reference, (low, .5), axis=0, method='linear')
    if np.any(lower >= upper):
        raise ValueError('Overlapping low/high thresholds')
    n, g = np.moveaxis(markers, -1, 0)
    states = np.select(
        [(n >= upper[0]) & (g >= upper[1]), (n >= upper[0]) & (g <= lower[1]),
         (n <= lower[0]) & (g >= upper[1])], ['D', 'N', 'G'], default='O')
    states[~np.isfinite(markers).all(axis=-1)] = '?'
    return states, dict(low=lower.tolist(), high=upper.tolist(), paired=len(reference))


def record(unit, identifier, codes, stop, **other):
    codes = ''.join(codes)
    if not codes.startswith('D') or not set(codes) <= set('DNGO'):
        raise ValueError('Invalid founder record')
    events = [(m.group()[0], m.start(), m.end()) for m in re.finditer(r'N{3,}|G{3,}', codes)]
    event = events[-1] if events and events[-1][2] == len(codes) else None
    onset = event[1] if event else None
    return dict(unit=unit, cell=identifier, hourly=codes, stop=stop, hours=len(codes)-1,
                settled=event[0] if event else 'U', onset_h=onset,
                onset_bracket_h=[onset-1, onset] if event else None,
                confirmed_h=onset+2 if event else None,
                earlier_sustained_lost=any(end < len(codes) for _, _, end in events), **other)


def time_stats(values):
    if not values:
        return None
    return dict(n=len(values), median=float(np.median(values)), range=[min(values), max(values)])


def summarize(rows):
    counts = Counter(r['settled'] for r in rows)
    return dict(cells=len(rows), settled={s:counts[s] for s in 'NGU'},
                fractions={s:counts[s]/len(rows) if rows else None for s in 'NGU'},
                onset_h={s:time_stats([r['onset_h'] for r in rows if r['settled']==s]) for s in 'NG'},
                stops=dict(Counter(r['stop'] for r in rows)),
                unresolved_stops=dict(Counter(r['stop'] for r in rows if r['settled']=='U')),
                available_h=time_stats([r['hours'] for r in rows]),
                earlier_sustained_lost=sum(r['earlier_sustained_lost'] for r in rows))


def aggregate(rows, units):
    groups = {u:summarize([r for r in rows if r['unit']==u]) for u in units}
    valid = [g['fractions'] for g in groups.values() if g['cells']]
    return dict(**summarize(rows), units=groups, eligible_units=len(valid),
                mean_unit_fraction={s:float(np.mean([g[s] for g in valid])) if valid else None for s in 'NGU'})


def final_icm(names, frames, children, filename, source):
    start = "Tree = load('" + Path(filename).with_suffix('.mat').name + "');"
    if source.count(start) != 1:
        raise ValueError('Ambiguous authors annotation')
    chunk = source.split(start)[1].split('Tree = load(')[0]
    field = re.search(r'Tree\.final_ICM_names\s*=\s*\{(.*?)\};', chunk, re.S)
    leaves = re.findall(r"'(\d+_\d+)'", field.group(1))
    final = int(frames.max())
    if (not leaves or len(set(leaves)) != len(leaves)
            or not set(leaves) <= set(names[frames==final])):
        raise ValueError('Invalid terminal ICM annotation')
    icm = np.isin(names, leaves)
    for i in np.argsort(frames)[::-1]:
        if children[i]:
            icm[i] = all(icm[c] for c in children[i])
    return icm


def movie_inputs():
    raw = MOVIES / 'raw-division-v1'
    manifest = raw / 'result.json'
    if sha(manifest) != '7c1881441265ab373f25f9de067900f69310b946188207110b1a0ae63d180e0c':
        raise ValueError('Movie digest manifest changed')
    hashes = json.loads(manifest.read_text())['artifacts']
    source = MOVIES / 'live-reporter-qualification-v1/source/data/load_dataset.m'
    if sha(source) != '642c67f06ddec971f1372197c6d647405af158fb3b1902f942d233408c022508':
        raise ValueError('ICM annotation file changed')
    cfg = json.loads((ROOT / 'benchmarks/stage_response/raw_division_config.json').read_text())
    verify_split(cfg)
    for unit, spec in cfg['recordings'].items():
        if spec['role'] != 'development':
            continue
        path = raw / f'{unit}-observations.npz'
        if sha(path) != hashes[str(path)]:
            raise ValueError('Movie array changed')
        with np.load(path) as d:
            names, flagged = d['Name'], d['quality']
            frames, _, children = topology(names, d['edge_index'])
            markers = np.stack((d['Nanog'], d['Gata6']), axis=-1)
            if not np.array_equal(frames, d['frame']):
                raise ValueError('Broken movie clock')
        icm = final_icm(names, frames, children, spec['file'], source.read_text())
        yield unit, (spec, names, frames, children, markers, flagged, icm)


def trace(i, children, flags, states, horizon):
    path = [states[i]]
    for step in range(1, 4*horizon + 1):
        kids = children[i]
        if len(kids) != 1:
            return path, 'division' if kids else 'track_end'
        i = kids[0]
        if flags[i]:
            return path, 'flag'
        if step % 4 == 0:
            if states[i] == '?':
                return path, 'missing'
            path.append(states[i])
    return path, 'horizon'


def descendants(i, children, flags, states, horizon):
    live = [(i, 1., states[i])]
    result = Counter()
    for step in range(1, 4*horizon + 1):
        next_live = []
        for node, weight, seen in live:
            kids = children[node]
            if not kids:
                result['track_end'] += weight
            for child in kids:
                part = weight / len(kids)
                history = seen if len(kids)==1 else ''
                if flags[child]:
                    result['flag'] += part
                    continue
                if step % 4 == 0:
                    if states[child]=='?':
                        result['missing'] += part
                        continue
                    history = (history + states[child])[-3:]
                next_live.append((child, part, history))
        live = next_live
    for node, weight, seen in live:
        outcome = {'NNN':'N','GGG':'G'}.get(seen, 'short' if len(seen)<3 else 'U')
        result[outcome] += weight
    if sum(result.values()) != 1.:
        raise ValueError('Lost founder weight')
    return dict(result)


def movies(inputs, landmark, low, horizon, detailed=False):
    rows, metadata = [], {}
    for unit, (spec, names, frames, children, markers, flags, icm) in inputs.items():
        counts = np.bincount(frames)
        first = int(np.flatnonzero(counts >= landmark)[0])
        stride = spec['stride']
        frame = ((first + stride - 1)//stride)*stride
        baseline = (frames==frame) & ~flags & np.isfinite(markers).all(axis=1)
        info = dict(landmark_frame=first, entry_frame=frame, tracked=int(counts[frame]),
                    eligible_pairs=int(baseline.sum()))
        metadata[unit] = info
        if baseline.sum()<8:
            info['excluded'] = 'flag' if flags[frames==frame].all() else 'insufficient_pairs'
            continue
        states, info['thresholds'] = classify(markers, markers[baseline], low)
        for i in np.flatnonzero(baseline & (states=='D')):
            path, why = trace(i, children, flags, states, horizon)
            row = record(unit, str(names[i]), path, why, final_icm_subtree=bool(icm[i]))
            if detailed:
                row['descendant_weights'] = descendants(i, children, flags, states, horizon)
            rows.append(row)
    return rows, metadata


def circuit(arr, age, half, level, low, horizon):
    window = arr[level, AGES.index(age), HALF.index(half), :horizon+1]
    rows, thresholds = [], {}
    for idx in range(window.shape[1]):
        unit = str(idx)
        samples = window[:, idx]
        states, thresholds[unit] = classify(samples, samples[0], low)
        for cell in np.flatnonzero(states[0]=='D'):
            rows.append(record(unit, int(cell), states[:, cell], 'horizon'))
    return rows, thresholds


def match_durations(empirical, simulated):
    empirical_units = sorted({r['unit'] for r in empirical})
    sim_units = sorted({r['unit'] for r in simulated}, key=int)
    if not empirical_units or not sim_units:
        raise ValueError('Missing sampling schedules')
    pairs = []
    for e, s in itertools.product(empirical_units, sim_units):
        durations = Counter(r['hours'] for r in empirical if r['unit']==e)
        cells = [r for r in simulated if r['unit']==s]
        counts = Counter()
        onsets = {k:Counter() for k in 'NG'}
        for h, freq in durations.items():
            for cell in cells:
                r = record(s, cell['cell'], cell['hourly'][:h+1], 'schedule')
                counts[r['settled']] += freq
                if r['settled'] in onsets:
                    onsets[r['settled']][r['onset_h']] += freq
        total = sum(counts.values())
        pairs.append(dict(embryo=e, preparation=s, fractions={k:counts[k]/total for k in 'NGU'},
                          onset_mass={k:{t:n/total for t,n in ts.items()} for k,ts in onsets.items()}))
    times = {}
    for k in 'NG':
        mass = Counter()
        for pair in pairs:
            mass.update(pair['onset_mass'][k])
        if mass:
            times[k] = dict(range=[min(mass),max(mass)],
                            weighted_median=next(t for t in sorted(mass) if sum(mass[j] for j in mass if j<=t)>=sum(mass.values())/2))
        else:
            times[k] = None
    return dict(embryos=len(empirical_units), preparations=len(sim_units),
                fractions={k:float(np.mean([p['fractions'][k] for p in pairs])) for k in 'NGU'},
                onset_h=times, pairs=pairs)


def save(name, obj):
    (REVIEW/name).write_text(json.dumps(obj, indent=2, allow_nan=False)+'\n')


def main():
    REVIEW.mkdir(parents=True, exist_ok=True)
    inputs = dict(movie_inputs())
    scores, records = {}, {}
    for land, low, horizon in [(32,.25,12),(32,.15,12),(32,.35,12),(24,.25,12),(32,.25,16)]:
        key = f'movie_{land}_{low}_{horizon}'
        primary = (land,low,horizon)==(32,.25,12)
        rows, info = movies(inputs, land, low, horizon, primary)
        scores[key] = dict(**aggregate(rows, info), entry=info)
        records[key] = rows
        if primary:
            movie_primary = rows
            scores['icm_subgroup'] = aggregate([r for r in rows if r['final_icm_subtree']], info)
            weight = {}
            for u in info:
                subset = [r['descendant_weights'] for r in rows if r['unit']==u]
                if subset:
                    weight[u]={k:sum(d.get(k,0) for d in subset)/len(subset) for k in sorted(set().union(*subset))}
            scores['descendants'] = dict(by_embryo=weight, mean_embryo={k:float(np.mean([v.get(k,0) for v in weight.values()]))
                                                        for k in sorted(set().union(*weight.values()))})
    with np.load(DATA/'hourly.npz') as data:
        arr = data['markers']
        replay = dict(max_error=data['errors'].tolist(), intervals_per_level=int(data['units_checked']),
                      parent_manifest_sha256=sha(DATA.parent/'progenitor-formation-v1/manifest.json'),
                      snapshot_sha256=sha(DATA/'hourly.npz'))
    primary_key = 'circuit_10_2.3_0_0.25_12'
    choices = [(10,2.3,0,.25,12),(10,2.3,1,.25,12),(10,2.3,0,.15,12),(10,2.3,0,.35,12),
               (50,2.3,0,.25,12),(10,.5,0,.25,12),(10,6.,0,.25,12),(10,2.3,0,.25,16)]
    for age, half, level, low, horizon in choices:
        key = f'circuit_{age}_{half}_{level}_{low}_{horizon}'
        rows, info = circuit(arr, age, half, level, low, horizon)
        scores[key] = dict(**aggregate(rows, info), thresholds=info)
        records[key] = rows
    match = match_durations(movie_primary, records[primary_key])
    save('opportunity_pairs.json', match.pop('pairs'))
    scores['opportunity_matched'] = match
    scores['timestep_fraction_changes'] = {k:abs(scores[primary_key]['mean_unit_fraction'][k] -
        scores['circuit_10_2.3_1_0.25_12']['mean_unit_fraction'][k]) for k in 'NG'}
    scores['replay'] = replay
    scores['protocol_sha256'] = sha(ROOT/'docs/double_positive_formation_protocol.md')
    save('result.json', scores)
    save('founders.json', records)


if __name__ == '__main__':
    main()
