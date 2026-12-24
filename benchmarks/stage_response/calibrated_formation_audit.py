"""Rebuild each founder's scored descendants backward from native movie nodes."""
import json
import re
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import numpy as np

from benchmarks.stage_response import calibrated_formation as study
from benchmarks.stage_response.sister_distance_match import PLAIN


def get_json(path):
    return json.loads(path.read_text())


def native_movie(unit, spec, saved, primary, bounds, source_hashes):
    path = PLAIN / 'plain' / spec['file']
    assert spec['role'] == 'development' and not spec['quality_intervals']
    assert study.sha(path) == source_hashes[str(path)]
    with np.load(path) as raw:
        names = raw['Name'].tolist()
        frame = [int(k.split('_')[0]) for k in names]
        xy = np.column_stack([raw['Nanog_raw'], raw['Gata6_raw']])
        edges = raw['edge_index']
    counts = Counter(frame)
    first = min(t for t, n in counts.items() if n >= 32)
    entry = first + (-first) % spec['stride']
    end = entry + 64
    last = max(frame)
    parent, children = {}, Counter()
    for a, b in edges:
        if frame[a] > frame[b]:
            a, b = b, a
        assert frame[b] == frame[a] + 1 and b not in parent
        parent[b] = a
        children[a] += 1
    section = study.AUTHOR.read_text().split("Tree = load('" + path.stem + ".mat');")[1].split('Tree = load(')[0]
    labels = set(re.findall(r"'(\d+_\d+)'", re.search(r'final_ICM_names\s*=\s*\{([^}]+)\}', section).group(1)))
    assert labels and labels <= {k for k,t in zip(names,frame) if t == last}
    founders = {i for i,t in enumerate(frame) if t == entry and np.isfinite(xy[i]).all()}

    def reverse(i):
        chain = [i]
        weight = 1.
        while frame[i] > entry and i in parent:
            i = parent[i]
            weight /= children[i]
            chain.append(i)
        return i, weight, chain

    all_icm = {i:True for i in founders}
    for leaf,t in enumerate(frame):
        if t >= entry and not children[leaf]:
            root, _, _ = reverse(leaf)
            if root in founders and names[leaf] not in labels:
                all_icm[root] = False
    assert {names[i]:s for i,s in all_icm.items()} == saved['founders'][unit]
    full_mass, lost_mass = Counter(), Counter()
    archived = {r['end']:r for r in saved['branches'][unit]}
    by_root = defaultdict(list)
    checked = set()
    for i,t in enumerate(frame):
        if t < entry or t > end or (t < end and children[i]):
            continue
        root, w, chain = reverse(i)
        if root not in founders:
            continue
        if t < end:
            lost_mass[root] += w
            continue
        full_mass[root] += w
        nodes = chain[::-1][::4]
        assert len(nodes) == 17
        row = archived[names[i]]
        assert row['founder'] == names[root] and row['weight'] == w and row['icm'] == all_icm[root]
        assert row['nodes'] == [names[j] for j in nodes]
        obs = xy[nodes].copy()
        obs[~np.isfinite(obs).all(axis=1)] = np.nan
        expected = [[np.nan,np.nan] if v is None else v for v in row['raw']]
        np.testing.assert_allclose(obs, expected, rtol=0, atol=0, equal_nan=True)
        checked.add(names[i])
        a,b = [p[np.isfinite(p).all(axis=1)] for p in (obs[:3],obs[-3:])]
        if len(a)>=2 and len(b)>=2:
            by_root[root].append((w,a.mean(axis=0),b.mean(axis=0)))
    assert checked == set(archived)
    assert all(full_mass[i]+lost_mass[i] == 1. for i in founders)
    end_icm = xy[[i for i,t in enumerate(frame) if t == last and names[i] in labels and np.isfinite(xy[i]).all()]]
    end_other = xy[[i for i,t in enumerate(frame) if t == last and names[i] not in labels and np.isfinite(xy[i]).all()]]
    A = np.quantile(end_icm,[.1,.9],axis=0)
    B = np.stack([np.median(end_other,axis=0), A[1]])
    np.testing.assert_allclose(primary['anchors_A_B'],[A,B])
    rules = [(f'L_{n:g}_{g:g}',bounds,(n,g)) for n,g in product(study.GAINS,repeat=2)]
    rules += [('L_all',bounds,(1.,1.)),('A',A,(1.,1.)),('B',B,(1.,1.))]
    scores, recounted = {}, 0
    for rule, span, gain in rules:
        rows = []
        totals = Counter()
        for root in sorted(founders):
            if not all_icm[root] and rule != 'L_all':
                continue
            contributions = Counter()
            for w,a,b in by_root[root]:
                start,stop = (120.5 + (np.stack([a,b])-120.5)*gain - span[0])/(span[1]-span[0])
                d0,d1 = start @ [1,-1],stop @ [1,-1]
                initial = abs(d0)<.5
                vec = dict(coverage=w, unresolved=w*initial, exit_N_weight=w*(initial and d1>=.5),
                           exit_G_weight=w*(initial and d1<=-.5), entry_sum=w*start.sum(),
                           entry_contrast=w*d0,movement=w*abs(d1-d0))
                contributions.update(vec)
                rows.append((w,d1-d0))
            if rule == 'L_1_1':
                scores[names[root]] = dict(contributions)
            if rule == rules[0][0]:
                assert sum(i[0] for i in by_root[root]) == 1
            totals.update(contributions)
        for key in ['entry_sum','entry_contrast','movement']:
            totals[key] /= totals['coverage']
        mean_delta = sum(w*v for w,v in rows)/totals['coverage']
        totals['centered_movement'] = sum(w*abs(v-mean_delta) for w,v in rows)/totals['coverage']
        for key,value in totals.items():
            np.testing.assert_allclose(primary[rule][key],value,rtol=0,atol=2e-14)
            recounted += 1
    return dict(native_sha256=source_hashes[str(path)], entry=entry, all_founders=len(founders),
                primary_founders=sum(all_icm.values()), complete_branches=len(checked),
                mass_lost_before_16h=sum(lost_mass.values()),statistics_verified=recounted), scores


def run():
    manifest = PLAIN/'result.json'
    assert study.sha(manifest) == '8841759d271168dc5c8718f59aba630d3eaa50c61fc6b3abec12b9b14f82c0ee'
    source_hashes = get_json(manifest)['artifacts']
    registration = get_json(study.LAUNCH/'registration.json')
    assert all(study.sha(Path(p))==h for p,h in registration['inputs'].items())
    primary = get_json(study.OUT/'summary.json')
    archived = get_json(study.OUT/'lineages.json')
    config = get_json(Path(__file__).with_name('raw_division_config.json'))['recordings']
    checks, founders = {}, {}
    for unit in ('NG-2',*study.TEST):
        checks[unit], founders[unit] = native_movie(unit, config[unit], archived, primary['embryos'][unit],
                                                     np.array(registration['movie_anchors']),source_hashes)
    fixture = np.full((3,17,2),.5)
    fixture[:2,-3:] = np.array([[1.,0.],[0.,1.]])[:,None,:]
    scored = study.summarize(fixture,np.array([.5,.5,1.]))
    for key,expected in dict(coverage=2.,unresolved=2.,exit=.5,exit_N=.25,exit_G=.25,
                             movement=.5,centered_movement=.5,entry_sum=1.).items():
        assert scored[key] == expected
    rates = {}
    with np.load(study.CIRCUIT) as z:
        pos = (z['markers'] - study.ANCHORS[0])/(study.ANCHORS[1]-study.ANCHORS[0])
    for age in study.AGES:
        values,_ = study.simulate(pos,age,2.3,mode='stationary')
        assert study.describe(values) == registration['circuit_references'][f'{age}_2.3_0_5_stationary']['intervals']
        exceed = {}
        for k,lim in registration['limits'].items():
            v = values[:,study.METRICS.index(k)]
            hits = v < lim if k=='entry_sum' else v > lim
            exceed[k] = dict(draws=len(v),hits=int(sum(hits)),rate=float(hits.mean()))
        rates[str(age)] = exceed
    study.write(study.OUT/'founder_contributions.json',founders)
    study.write(study.OUT/'audit.json',dict(native=checks,planted_split_recovered=True,stationary=rates,
                   pinned_sources_verified=True,registration_sha256=study.sha(study.LAUNCH/'registration.json')))
    print(checks,rates)


if __name__ == '__main__':
    run()
