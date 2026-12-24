"""Reconstruct the sustained-neighborhood assay from native movie nodes."""
import json
import math
from collections import Counter, defaultdict

import numpy as np

from benchmarks.stage_response.double_positive_formation import ROOT, sha
from benchmarks.stage_response.sister_distance_match import PARENT, PLAIN
from benchmarks.stage_response.sister_marker_order_audit import native_tracks
from benchmarks.stage_response.sister_sustained_neighbor import DRAWS, REVIEW, SEED


def audit():
    rows = json.loads((REVIEW/'families.json').read_text())
    report = json.loads((REVIEW/'summary.json').read_text())
    flow = json.loads((PARENT/'summary.json').read_text())['movie_flow']
    config = json.loads((ROOT/'benchmarks/stage_response/raw_division_config.json').read_text())['recordings']
    saved = {(r['embryo'],r['mother']):r for r in rows}
    marker_panels, eligible_windows, samples = {}, [], []
    for unit,spec in config.items():
        if spec['role'] != 'development':
            continue
        tracks, iqr = native_tracks(unit,spec,flow[unit])
        if not tracks:
            continue
        by_mother = defaultdict(list)
        for d in tracks:
            by_mother[d['mother']].append(d)
        with np.load(PLAIN/'plain'/spec['file']) as data:
            names, nanog = data['Name'],data['Nanog_raw']
            edges = data['edge_index']
            xyz = np.column_stack([data['Centroid_'+axis] for axis in 'XYZ'])
        frames = [int(s.split('_')[0]) for s in names]
        index = {s:i for i,s in enumerate(names)}
        parents,children = {}, Counter()
        for i,j in edges:
            early,late = sorted((int(i),int(j)),key=frames.__getitem__)
            parents[late] = early
            children[early] += 1

        def track(i):
            while i in parents and children[parents[i]] == 1:
                i = parents[i]
            return unit,str(names[i])

        for mother,family in by_mother.items():
            r = saved[unit,mother]
            a,b = sorted(family,key=lambda d:r['daughters'].index(d['name']))
            np.testing.assert_array_equal([a['trace'][4],b['trace'][4]],r['markers_h4'])
            np.testing.assert_array_equal([a['trace'][8,1],b['trace'][8,1]],r['gata6_h8'])
            start = (a['trace'][4]-b['trace'][4])/iqr
            later = (a['trace'][8,1]-b['trace'][8,1])/iqr[1]
            steps, scenes = [], []
            for h,logged in enumerate(r['scenes']):
                frame = a['start']+4*h
                focal = [index[d['nodes'][h]] for d in (a,b)]
                assert frames[focal[0]] == frames[focal[1]] == logged['frame'] == frame
                valid = [i for i,t in enumerate(frames) if t==frame and np.isfinite(xyz[i]).all() and math.isfinite(nanog[i])]
                panel = marker_panels.setdefault((unit,frame),{track(i):nanog[i] for i in valid})
                pool = [i for i in valid if i not in focal]
                assert len(pool)==logged['eligible']==logged['tracked']
                threshold = sorted(nanog[i] for i in pool)[math.ceil(.75*(len(pool)-1))]
                high = {i for i in pool if nanog[i]>=threshold}
                assert len(high)==logged['high_count']
                local, flags = [], []
                for side,f in enumerate(focal):
                    dist = [math.dist(xyz[i],xyz[f]) for i in pool]
                    cutoff = sorted(dist)[2]*(1+1e-12)
                    close = [i for i,d in zip(pool,dist) if d<=cutoff]
                    assert set(names[close])==set(logged['local_ids'][side])
                    assert {names[i] for i in close if i in high}==set(logged['local_high_ids'][side])
                    local.append([pool.index(i) for i in close])
                    flags.append(bool(high.intersection(close)))
                assert flags==logged['exposed']
                steps.append(flags)
                keys = [track(i) for i in pool]
                assert all(panel[key]==nanog[i] for key,i in zip(keys,pool))
                scenes.append(((unit,frame),keys,local,len(high)))
            # Average endpoints independently for each of the four hour intervals.
            flags = np.array(steps,dtype=float)
            hours = ((flags[1:]+flags[:-1])/2).sum(axis=0)
            np.testing.assert_array_equal(hours,r['exposure_h'])
            samples.append((unit,hours[0]-hours[1],*start,later-start[1]))
            eligible_windows.append(scenes)
    units = np.array([a[0] for a in samples])
    x,n,g,y = np.array([a[1:] for a in samples]).T
    assert len(samples)==len(rows)==len(saved) and np.count_nonzero(x)==report['primary']['unequal']
    assert sum(x*y>0)==report['primary']['wins']

    def solve(durations,select):
        counts = Counter(units[select])
        w = np.array([1./counts[u] for u in units[select]])
        matrix = np.column_stack((durations,n,g))[select]
        return np.linalg.solve((matrix.T*w)@matrix, (matrix.T*w)@y[select])[0]

    all_pairs = np.ones(len(rows),dtype=bool)
    effect = solve(x,all_pairs)
    np.testing.assert_allclose(effect,report['primary']['coefficient'],rtol=0,atol=1e-12)
    for unit in sorted(set(units)):
        np.testing.assert_allclose(solve(x,units==unit),report['by_movie'][unit]['coefficient'],atol=1e-12)

    # Check a fixed, spread-out subset of permuted labels directly from native neighborhoods.
    draws = np.linspace(0,DRAWS-1,25,dtype=int)
    keys = sorted({k for panel in marker_panels.values() for k in panel})
    key_id = {key:j for j,key in enumerate(keys)}
    groups = defaultdict(list)
    for key in keys:
        groups[key[0],tuple(f for f in sorted(marker_panels) if key in marker_panels[f])].append(key_id[key])
    draws_priority = np.random.default_rng(SEED).random((DRAWS,len(keys)))[draws]
    draw_donors = np.tile(np.arange(len(keys)),(len(draws),1))
    rng = np.random.default_rng(SEED+1)
    for group in groups.values():
        if len(group)>1:
            orders = np.argsort(rng.random((DRAWS,len(group)))[draws],axis=1)
            draw_donors[:,group] = np.asarray(group)[orders]
    diffs = np.zeros((2,len(draws),len(rows)))
    for i, scenes in enumerate(eligible_windows):
        for h,(frame,pool,local,high_count) in enumerate(scenes):
            ids = [key_id[k] for k in pool]
            for j in range(len(draws)):
                high = set(np.argsort(draws_priority[j,ids])[:high_count])
                values = [marker_panels[frame][keys[k]] for k in draw_donors[j,ids]]
                cutoff = sorted(values)[math.ceil(.75*(len(pool)-1))]
                transferred = {k for k,val in enumerate(values) if val>=cutoff}
                for which,labels in enumerate((high,transferred)):
                    near = [bool(labels.intersection(neighbors)) for neighbors in local]
                    diffs[which,j,i] += (.5 if h in (0,4) else 1)*(near[0]-near[1])
    errors = {}
    with np.load(REVIEW/'shuffled_slopes.npz') as nulls:
        for label,exposure in zip(('track_priorities','observed_trajectories'),diffs):
            recalculated = np.array([solve(d,all_pairs) for d in exposure])
            errors[label] = float(np.max(np.abs(nulls[label][draws]-recalculated)))
            assert errors[label]<1e-12
            assert int(np.count_nonzero(nulls[label]>=effect))==report['shuffles'][label]['above_or_equal']
    outcome = dict(status='passed', families=len(rows), scenes=sum(map(len,eligible_windows)),
                   observed_coefficient=float(effect), reconstructed_draws_per_control=len(draws),
                   max_coefficient_difference=errors, summary_sha256=sha(REVIEW/'summary.json'),
                   families_sha256=sha(REVIEW/'families.json'), shuffles_sha256=sha(REVIEW/'shuffled_slopes.npz'))
    (REVIEW/'audit.json').write_text(json.dumps(outcome,indent=2)+'\n')
    print(json.dumps(outcome,indent=2))


if __name__=='__main__':
    audit()
