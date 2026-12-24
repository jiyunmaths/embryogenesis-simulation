"""Compare marker rank persistence after aligning birth time and nuclear separation."""
import json
import math
from collections import defaultdict
from statistics import mean

import numpy as np

from benchmarks.stage_response.double_positive_formation import MOVIES, ROOT, sha
from benchmarks.stage_response.sister_marker_order import REVIEW as PARENT, succeeded

REVIEW = ROOT / 'archive/study-reviews/2026-11-23-sister-distance-match'
PROTOCOL = ROOT / 'docs/sister_distance_match_protocol.md'
PLAIN = MOVIES / 'live-reporter-python-reader-v1/extraction-v2'
PINS = {
    'families.json': 'cc94230df4aa8836d4c5821d8f5f884f4b0559754d4de981e7d6677f48cc2aeb',
    'pair_orderings.json': '7a216556ea93567d734b237498a29c8b66d21e92881639eb6aca9628b421aa2d',
    'summary.json': 'ddc0c521aedb7a1c2ec40b253ba2cf77d342a6c47f595be7d16a8c34df6bb5b7',
}


def read_inputs():
    for name, expected in PINS.items():
        if sha(PARENT/name) != expected:
            raise ValueError(f'Parent digest mismatch for {name}')
    manifest = PLAIN/'result.json'
    if sha(manifest) != '8841759d271168dc5c8718f59aba630d3eaa50c61fc6b3abec12b9b14f82c0ee':
        raise ValueError('Input manifest changed')
    family, rankings, parent = [json.loads((PARENT/k).read_text()) for k in PINS]
    files = json.loads((ROOT/'benchmarks/stage_response/raw_division_config.json').read_text())['recordings']
    hashes = json.loads(manifest.read_text())['artifacts']
    for u, rows in family.items():
        path = PLAIN/'plain'/files[u]['file']
        if sha(path) != hashes[str(path)]:
            raise ValueError('Centroid source digest mismatch')
        with np.load(path) as z:
            lookup = {n:i for i,n in enumerate(z['Name'])}
            xyz = np.stack([z['Centroid_'+axis] for axis in 'XYZ'],axis=-1)
        positions = {}
        for f in rows:
            for name,nodes in zip(f['daughters'],f['sampled_nodes'],strict=True):
                ts = [int(n.split('_')[0]) for n in nodes]
                if ts != list(range(f['first_sample'],f['first_sample']+36,4)):
                    raise ValueError('Unexpected position timestamps')
                positions[name] = xyz[[lookup[n] for n in nodes]]
        yield u, rows, positions, rankings[u], parent['analyses']['primary']['units'][u]


def candidate_geometry(families, positions, rankings, z_scale):
    by_id = {f['mother']:f for f in families}
    candidates = []
    scale = np.array([1.,1.,z_scale])
    for pair in rankings['controls']:
        a, b = by_id[pair['a']], by_id[pair['b']]
        frame = max(a['first_sample'],b['first_sample'])
        gap = abs(a['birth_frame']-b['birth_frame'])
        if gap>4 or a['root']==b['root']:
            raise ValueError('Invalid birth-time comparison')
        paired = [(a,pair['daughter_a'],b,pair['daughter_b']), (b,pair['daughter_b'],a,pair['daughter_a'])]
        for f, focal, g, unrelated in paired:
            other = next(k for k in f['daughters'] if k!=focal)
            i, j = (frame-f['first_sample'])//4, (frame-g['first_sample'])//4
            anchor = positions[focal][i:i+5]
            sister_dist = np.linalg.norm((anchor-positions[other][i:i+5])*scale,axis=1)
            unrelated_dist = np.linalg.norm((anchor-positions[unrelated][j:j+5])*scale,axis=1)
            valid = np.isfinite(sister_dist) & np.isfinite(unrelated_dist) & (sister_dist>0) & (unrelated_dist>0)
            if not valid[0]:
                continue
            ratio = float(unrelated_dist[0]/sister_dist[0])
            rms = float(np.sqrt(np.mean(np.log(unrelated_dist/sister_dist)**2))) if valid.all() else None
            candidates.append(dict(mother=f['mother'],focal=focal,sister=other,other=unrelated,
                                   other_mother=g['mother'],comparison_frame=frame,birth_gap=gap,
                                   same_frame=f['first_sample']==g['first_sample'],
                                   sister_distance=float(sister_dist[0]),other_distance=float(unrelated_dist[0]),
                                   ratio=ratio,log_gap=abs(math.log(ratio)),rms_log_gap=rms,
                                   real=succeeded(rankings['sister'][f['mother']],False),
                                   control=succeeded(pair['signs'],False),
                                   real_end=succeeded(rankings['sister'][f['mother']],True),
                                   control_end=succeeded(pair['signs'],True)))
    return candidates


def evaluate(rows, factor=1.25, *, both=False, simultaneous=False, closest=False, trajectory=False,
             endpoint=False, save_matches=False):
    all_by_anchor = defaultdict(list)
    selected = defaultdict(dict)
    metric = 'rms_log_gap' if trajectory else 'log_gap'
    y, yc = ('real_end','control_end') if endpoint else ('real','control')
    for r in rows:
        if simultaneous and not r['same_frame']:
            continue
        if r[metric] is not None:
            all_by_anchor[r['mother'],r['focal']].append(r)
    for (mother,focal), pool in all_by_anchor.items():
        valid = [r for r in pool if r[metric]<=math.log(factor)+1e-14]
        if valid and closest:
            best = min(r[metric] for r in valid)
            valid = [r for r in valid if math.isclose(r[metric],best,rel_tol=1e-12,abs_tol=1e-14)]
        if valid:
            selected[mother][focal] = valid
    unique = {}
    counts = defaultdict(int)
    families = []
    anchors = []
    for mother,sides in sorted(selected.items()):
        if both and len(sides)!=2:
            continue
        sister_outcome = next(iter(sides.values()))[0][y]
        arm_stats = []
        for focal, matches in sorted(sides.items()):
            pool = all_by_anchor[mother,focal]
            for r in matches:
                key = tuple(sorted([focal,r['other']]))
                unique[key] = r[yc]
            counts['uses'] += len(matches)
            counts['positive_uses'] += sum(r[yc] for r in matches)
            stats = dict(spatial=mean(r[yc] for r in matches),time_only=mean(r[yc] for r in pool),
                         mismatch_before=mean(r['log_gap'] for r in pool),mismatch_after=mean(r['log_gap'] for r in matches),
                         log_ratio_before=mean(math.log(r['ratio']) for r in pool),
                         log_ratio_after=mean(math.log(r['ratio']) for r in matches))
            arm_stats.append(stats)
            if save_matches:
                anchors.append(dict(mother=mother,focal=focal,selected=[r['other'] for r in matches],
                                    available=len(pool),**stats))
        families.append(dict(mother=mother,arms=len(sides),sister=int(sister_outcome),
                             **{k:mean(s[k] for s in arm_stats) for k in arm_stats[0]}))
    n = len(families)
    avg = {k:mean(f[k] for f in families) if n else None for k in (
        'sister','time_only','spatial','mismatch_before','mismatch_after','log_ratio_before','log_ratio_after')}
    result = dict(families=n,arms=sum(f['arms'] for f in families),both_arms=sum(f['arms']==2 for f in families),
                  sister_events=sum(f['sister'] for f in families),control_pairs=len(unique),
                  control_events=sum(unique.values()),uses=counts['uses'],positive_uses=counts['positive_uses'],**avg)
    if save_matches:
        result.update(family_results=families,anchor_results=anchors)
    return result


def aggregate(units):
    us = [r for r in units.values() if r['families']]
    counts = {k:sum(r[k] for r in us) for k in ('families','arms','both_arms','sister_events',
              'control_pairs','control_events','uses','positive_uses')}
    means = {k:mean(r[k] for r in us) if us else None for k in (
        'sister','time_only','spatial','mismatch_before','mismatch_after','log_ratio_before','log_ratio_after')}
    return dict(embryos=len(us),**counts,**means)


def main():
    branches = defaultdict(dict)
    geometry, coverage = {}, {}
    for u, fs, xyz, orders, parent in read_inputs():
        candidates = candidate_geometry(fs,xyz,orders,1.)
        geometry[u] = candidates
        full = evaluate(candidates,math.inf)
        if (full['families']!=parent['matched'] or full['sister_events']!=parent['true_positive']
                or full['control_events']!=parent['control_positive'] or full['control_pairs']!=parent['control_pairs']
                or abs(full['time_only']-parent['control'])>1e-13):
            raise ValueError('Birth-time-only result changed')
        branches['parent_full'][u]=full
        for name, params in [
                ('primary',dict(save_matches=True)), ('factor_1.10',dict(factor=1.10)),
                ('factor_1.50',dict(factor=1.50)), ('closest',dict(closest=True)), ('both_arms',dict(both=True)),
                ('simultaneous',dict(simultaneous=True)), ('endpoint',dict(endpoint=True)),
                ('five_frame_geometry',dict(trajectory=True))]:
            branches[name][u]=evaluate(candidates,**params)
        for label,z in [('z_halved',.5),('z_doubled',2.),('z_acquisition_stress',2/.208)]:
            branches[label][u]=evaluate(candidate_geometry(fs,xyz,orders,z))
        supported = {r['mother'] for r in branches['primary'][u]['family_results']}
        # Retain every birth-time partner for each supported mother, even if
        # the partner's own family has no spatial match.
        branches['time_only_matched_mothers'][u]=evaluate(
            [r for r in candidates if r['mother'] in supported], math.inf)
        coverage[u]=dict(unmatched_mothers=[f['mother'] for f in fs if f['mother'] not in supported],
                         finite_positions=sum(int(np.isfinite(v).all(axis=1).sum()) for v in xyz.values()),
                         expected_positions=9*len(xyz), directed_candidates=len(candidates))
    output = {k:dict(units=v,combined=aggregate(v)) for k,v in branches.items()}
    for u in coverage:
        r=aggregate({key:v for key,v in branches['primary'].items() if key!=u})
        coverage[u]['difference_after_omitting_embryo']=r['sister']-r['spatial']
    REVIEW.mkdir(parents=True,exist_ok=True)
    for name,data in [('result',dict(protocol_sha256=sha(PROTOCOL),inputs=PINS,coverage=coverage,analyses=output)),
                      ('candidate_geometry',geometry)]:
        (REVIEW/f'{name}.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
