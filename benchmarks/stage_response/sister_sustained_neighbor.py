"""Estimate how time near NANOG-high neighbors precedes sisters' subsequent GATA6 change."""
import json
from collections import defaultdict
from dataclasses import dataclass

import numpy as np

from benchmarks.stage_response.double_positive_formation import ROOT, sha
from benchmarks.stage_response.sister_distance_match import PARENT, PLAIN
from benchmarks.stage_response.sister_nanog_neighbor import (
    linear_fit, load_pairs, segments_for_movie, weights,
)

REVIEW = ROOT / 'archive/study-reviews/2026-11-23-sister-sustained-neighbor'
PROTOCOL = ROOT / 'docs/sister_sustained_neighbor_protocol.md'
TIME_WEIGHTS = np.array([.5, 1., 1., 1., .5])
DRAWS = 4999
SEED = 2026112313


@dataclass
class Scene:
    unit: str
    frame: int
    keys: list
    nanog: np.ndarray
    nodes: np.ndarray
    distance: np.ndarray
    tracked_others: int

    def local(self, k):
        boundary = np.partition(self.distance, k-1, axis=1)[:, k-1, None]
        return self.distance <= boundary * (1 + 1e-12)


def load_windows():
    # The parent loader verifies all native file digests, the roster, and marker scales.
    base, rejected = load_pairs()
    families = json.loads((PARENT / 'families.json').read_text())
    config = json.loads((ROOT / 'benchmarks/stage_response/raw_division_config.json').read_text())
    available, windows, excluded = {}, [], list(rejected)
    for unit, roster in families.items():
        spec = config['recordings'][unit]
        with np.load(PLAIN / 'plain' / spec['file']) as z:
            names, nanog = z['Name'], z['Nanog_raw']
            xyz = np.column_stack([z['Centroid_'+axis] for axis in 'XYZ'])
            frames, segments = segments_for_movie(names, z['edge_index'])
        lookup = {name: i for i, name in enumerate(names)}
        parent = {f['mother']: f for f in roster}
        for p in (p for p in base if p.embryo == unit):
            scenes = []
            hourly_nodes = parent[p.mother]['sampled_nodes']
            for h in range(5):
                frame = p.frame + 4*h
                focal = [lookup[d[h]] for d in hourly_nodes]
                ids = np.flatnonzero(frames == frame)
                eligible = ids[np.isfinite(xyz[ids]).all(axis=1) & np.isfinite(nanog[ids])]
                neighbors = eligible[~np.isin(eligible, focal)]
                if (not np.all(frames[focal] == frame) or any(a <= frame <= b for a,b in spec['quality_intervals'])
                        or not np.isin(focal, eligible).all() or len(neighbors) < max(8, .8*(len(ids)-2))):
                    excluded.append(dict(embryo=unit, mother=p.mother, hour=h, reason='Incomplete scene'))
                    break
                if (unit, frame) not in available:
                    available[unit,frame] = {(unit,str(names[segments[i]])):float(nanog[i]) for i in eligible}
                    if len(available[unit,frame]) != len(eligible):
                        raise ValueError('Repeated track within a single frame')
                distances = np.linalg.norm(xyz[focal, None, :] - xyz[neighbors], axis=2)
                keys = [(unit,str(names[segments[i]])) for i in neighbors]
                scenes.append(Scene(unit, frame, keys, nanog[neighbors], names[neighbors],
                                    distances, len(ids)-2))
            if len(scenes) == 5:
                windows.append((p, scenes))
    used = {(s.unit,s.frame) for _, scenes in windows for s in scenes}
    return windows, {f: available[f] for f in sorted(used)}, excluded


def measure(windows, k=3, time_weights=TIME_WEIGHTS, relative=False):
    rows = []
    for p, scenes in windows:
        flags, logs = [], []
        for s in scenes:
            threshold = np.quantile(s.nanog, .75)
            high = s.nanog >= threshold
            near = s.local(k)
            present = near[:,high].any(axis=1)
            nearest = s.distance[:,high].min(axis=1)
            if relative:
                flag = [0.5, 0.5] if np.isclose(*nearest, rtol=1e-12, atol=0) else nearest == nearest.min()
            else:
                flag = present
            flags.append(flag)
            logs.append(dict(frame=s.frame, eligible=len(s.keys), tracked=s.tracked_others,
                             threshold=float(threshold), high_count=int(high.sum()),
                             nearest=s.nodes[high][s.distance[:,high].argmin(axis=1)].tolist(),
                             local_ids=[s.nodes[v].tolist() for v in near],
                             local_high_ids=[s.nodes[v & high].tolist() for v in near],
                             exposed=np.asarray(flag).tolist()))
        hours = time_weights @ np.asarray(flags)
        rows.append(dict(embryo=p.embryo, mother=p.mother, daughters=p.daughters, scenes=logs,
                         exposure_h=hours.tolist(), delta_h=float(hours[0]-hours[1]),
                         markers_h0=p.trace[:,0].tolist(), markers_h4=p.trace[:,4].tolist(),
                         gata6_h8=p.trace[:,8,1].tolist(), iqr=p.iqr.tolist()))
    return rows


def design(rows, adjustment):
    baseline = []
    for hour in adjustment:
        values = np.asarray([r['markers_h'+str(hour)] for r in rows])
        baseline.append((values[:,0]-values[:,1])/np.asarray([r['iqr'] for r in rows]))
    changes = np.asarray([r['gata6_h8'] for r in rows]) - np.asarray([r['markers_h4'] for r in rows])[:,:,1]
    y = (changes[:,0]-changes[:,1])/np.array([r['iqr'][1] for r in rows])
    return np.column_stack(baseline), y, changes, weights([r['embryo'] for r in rows])


def fit(rows, adjustment=(4,)):
    baseline, y, changes, w = design(rows, adjustment)
    x = np.array([r['delta_h'] for r in rows])
    winners = x*y > 0
    more_change = np.where(x>0, changes[:,0], changes[:,1])
    estimate = linear_fit(np.column_stack([x,baseline]), y, w)[0]
    return dict(pairs=len(rows), unequal=int(np.count_nonzero(x)), wins=int(winners.sum()),
                losses=int((x*y<0).sum()), response_ties_unequal=int(((x!=0)&(y==0)).sum()),
                winners_rising=int((winners & (more_change>0)).sum()),
                exposure_hours_difference_median=float(np.median(abs(x))),
                coefficient=float(estimate))


def shuffled_slopes(x, baseline, y, w):
    """One weighted partial regression per column, including equal-duration families."""
    root = np.sqrt(w)
    cov = baseline*root[:,None]
    q, _ = np.linalg.qr(cov, mode='reduced')
    xw = x*root[:,None]
    residual = xw - q@(q.T@xw)
    denom = (residual**2).sum(axis=0)
    if np.any(denom<1e-12):
        raise ValueError('Unidentified shuffled exposure coefficient')
    return (residual.T@(y*root))/denom


def null_controls(windows, available, rows):
    keys = sorted({key for values in available.values() for key in values})
    key_id = {key:i for i,key in enumerate(keys)}
    frames = sorted(available)
    values = np.full((len(frames),len(keys)), np.nan)
    frame_id = {key:i for i,key in enumerate(frames)}
    for f, scene in available.items():
        for key, intensity in scene.items():
            values[frame_id[f],key_id[key]] = intensity
    membership = defaultdict(list)
    for j, key in enumerate(keys):
        membership[key[0],tuple(np.flatnonzero(np.isfinite(values[:,j])))].append(j)
    rng = np.random.Generator(np.random.PCG64(SEED))
    priorities = rng.random((DRAWS,len(keys)))
    donors = np.broadcast_to(np.arange(len(keys)),priorities.shape).copy()
    rng = np.random.Generator(np.random.PCG64(SEED+1))
    for group in membership.values():
        if len(group)>1:
            order = np.argsort(rng.random((DRAWS,len(group))), axis=1)
            donors[:,group] = np.asarray(group)[order]

    diffs = np.zeros((2,len(rows),DRAWS))
    for i, (_, scenes) in enumerate(windows):
        for weight, s in zip(TIME_WEIGHTS, scenes, strict=True):
            ids = np.array([key_id[k] for k in s.keys])
            k = int((s.nanog>=np.quantile(s.nanog,.75)).sum())
            fs = frame_id[s.unit,s.frame]
            priority = priorities[:,ids]
            randomized = priority <= np.partition(priority,k-1,axis=1)[:,k-1,None]
            transferred = values[fs,donors[:,ids]]
            if not np.isfinite(transferred).all():
                raise ValueError('Donor trajectory missing on target frame')
            # A linear-quantile high label equals >= the ceil order statistic, including ties.
            high_index = int(np.ceil(.75*(len(ids)-1)))
            high = transferred >= np.partition(transferred,high_index,axis=1)[:,high_index,None]
            a,b = s.local(3)
            for j,labels in enumerate((randomized,high)):
                diff = labels[:,a].any(axis=1).astype(int) - labels[:,b].any(axis=1)
                diffs[j,i] += weight*diff
    baseline,y,_,w = design(rows,(4,))
    observed = fit(rows)['coefficient']
    nulls, summaries = {}, {}
    for name,diff in zip(('track_priorities','observed_trajectories'), diffs, strict=True):
        slopes = shuffled_slopes(diff,baseline,y,w)
        nulls[name] = slopes
        count = int((slopes>=observed).sum())
        summaries[name] = dict(draws=DRAWS, above_or_equal=count, upper_tail=(1+count)/(1+DRAWS),
                               mean=float(slopes.mean()), central_95=np.quantile(slopes,[.025,.975]).tolist())
    exchangeable = {keys[j] for group in membership.values() if len(group)>1 for j in group}
    summaries['track_coverage'] = dict(total=len(keys), exchangeable=len(exchangeable),
                                      exchangeable_by_movie={u:sum(key[0]==u for key in exchangeable)
                                                             for u in sorted({u for u,_ in keys})},
                                      frames=len(frames))
    return summaries, nulls


def main():
    windows, available, excluded = load_windows()
    rows = measure(windows)
    primary = fit(rows)
    units = sorted({r['embryo'] for r in rows})
    by_movie = {u:fit([r for r in rows if r['embryo']==u]) for u in units}
    omit = {u:fit([r for r in rows if r['embryo']!=u]) for u in units}
    sensitivity = dict(hour_zero_markers=fit(rows,(0,)), both_marker_times=fit(rows,(4,0)),
                       nearest_one=fit(measure(windows,1)), nearest_five=fit(measure(windows,5)),
                       left_endpoints=fit(measure(windows,time_weights=[1,1,1,1,0])),
                       relatively_closer=fit(measure(windows,relative=True)))
    shuffles, raw = null_controls(windows,available,rows)
    result = dict(protocol_sha256=sha(PROTOCOL), excluded=excluded, by_movie=by_movie, omit_movie=omit,
                  primary=primary, sensitivity=sensitivity, shuffles=shuffles)
    REVIEW.mkdir(parents=True,exist_ok=True)
    for filename,obj in [('summary',result),('families',rows)]:
        (REVIEW/(filename+'.json')).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
    np.savez_compressed(REVIEW/'shuffled_slopes.npz',**raw)
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
