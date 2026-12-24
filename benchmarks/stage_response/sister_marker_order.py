"""Score sustained, opposing reporter ranks in true and birth-time-matched sister controls."""
import itertools
import json
from collections import Counter, defaultdict
from dataclasses import dataclass
from statistics import mean

import numpy as np

from benchmarks.stage_response.double_positive_formation import ROOT, movie_inputs, sha
from benchmarks.stage_response.icm_daughter_formation import Movie, same_cell

REVIEW = ROOT / 'archive/study-reviews/2026-11-23-sister-marker-order'
PROTOCOL = ROOT / 'docs/sister_marker_order_protocol.md'
EXPECTED = {'NG-2': 28, 'NG-5': 23, 'NG-7': 26}


@dataclass
class Family:
    founder: str
    root: str
    birth: int
    first: int
    icm: bool
    daughters: list
    nodes: list
    values: np.ndarray


def family_tracks(m):
    parents = {c:i for i, kids in enumerate(m.children) for c in kids}
    labels = np.where(np.isfinite(m.markers).all(axis=1), m.names, '?')
    lookup = {key:i for i,key in enumerate(m.names)}
    families = []
    flow = Counter()
    for i in np.flatnonzero(m.baseline):
        flow['entry_nuclei'] += 1
        _, _, reason, daughters = same_cell(m, i, labels, m.entry)
        if reason != 'division':
            flow['mother_stop_' + reason] += 1
            continue
        flow['first_divisions'] += 1
        paths = [same_cell(m, k, labels, m.entry) for k in daughters]
        if min(len(p[1]) for p in paths)<9:
            flow['incomplete_pair'] += 1
            continue
        root = i
        while root in parents:
            root = parents[root]
        starts = {p[0] for p in paths}
        births = {int(m.frames[k]) for k in daughters}
        if len(starts)!=1 or len(births)!=1:
            raise ValueError('Non-simultaneous sisters')
        first, birth = starts.pop(), births.pop()
        nodes = [p[1][:9] for p in paths]
        inds = [[lookup[key] for key in path] for path in nodes]
        if not np.all(m.frames[inds] == first + 4*np.arange(9)):
            raise ValueError('Daughter path does not follow native hourly grid')
        families.append(Family(str(m.names[i]), str(m.names[root]), birth, first,
                               bool(m.final_icm[i]), [str(m.names[k]) for k in daughters],
                               nodes, m.markers[inds]))
    flow['complete_pairs'] = len(families)
    return families, dict(flow)


def order(a, b, margin):
    if a.shape!=(9,2) or b.shape!=(9,2) or not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError('Require two complete traces with nine joint samples')
    dn, dg = (a-b).T
    pos = (dn > margin[0]) & (dg < -margin[1])
    neg = (dn < -margin[0]) & (dg > margin[1])
    return ''.join(np.select([pos,neg],['+','-'],default='.'))


def succeeded(signs, endpoint):
    window = signs[4:] if endpoint else signs
    return '+++++' in window or '-----' in window


def comparisons(families, margin):
    sister = {f.founder:order(f.values[0],f.values[1],margin) for f in families}
    controls = []
    for a,b in itertools.combinations(families,2):
        if a.root==b.root or abs(a.birth-b.birth)>4:
            continue
        for i,j in itertools.product(range(2),repeat=2):
            controls.append(dict(a=a.founder,b=b.founder,daughter_a=a.daughters[i],daughter_b=b.daughters[j],
                                 same_frame=a.first==b.first,birth_gap_frames=abs(a.birth-b.birth),
                                 signs=order(a.values[i],b.values[j],margin)))
    return sister, controls


def compare(selected, sister, controls, *, endpoint=False, same_frame=False):
    members = defaultdict(list)
    total = hits = 0
    for r in controls:
        a,b = r['a'],r['b']
        if a not in selected or b not in selected or (same_frame and not r['same_frame']):
            continue
        hit = int(succeeded(r['signs'],endpoint))
        members[a].append(hit)
        members[b].append(hit)
        hits += hit
        total += 1
    rows = []
    for founder in sorted(members):
        values = members[founder]
        rows.append(dict(mother=founder,real=int(succeeded(sister[founder],endpoint)),
                         controls=len(values),control_hits=sum(values),control_fraction=mean(values)))
    sister_rate = mean(r['real'] for r in rows) if rows else None
    unrelated_rate = mean(r['control_fraction'] for r in rows) if rows else None
    return dict(eligible=len(selected),matched=len(rows),unmatched=sorted(selected-members.keys()),
                true_positive=sum(r['real'] for r in rows),control_pairs=total,control_positive=hits,
                sister=sister_rate,control=unrelated_rate,difference=sister_rate-unrelated_rate if rows else None,
                mother_weights=rows)


def equal_embryos(units):
    present = [v for v in units.values() if v['matched']]
    return dict(embryos=len(present), **{k:mean(v[k] for v in present) if present else None
                                        for k in ('sister','control','difference')},
                **{k:sum(v[k] for v in present) for k in ('matched','true_positive','control_pairs','control_positive')})


def save(file,obj):
    (REVIEW/file).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')


def main():
    REVIEW.mkdir(parents=True,exist_ok=True)
    branches = defaultdict(dict)
    paths, pairing, flow, deletion = {}, {}, {}, {}
    for unit, source in movie_inputs():
        m = Movie(*source)
        families, flow[unit] = family_tracks(m)
        flow[unit]['entry_frame'] = m.entry
        flow[unit]['tracked_at_entry'] = int(np.sum(m.frames==m.entry))
        if not m.baseline.any():
            continue
        if len(families)!=EXPECTED[unit]:
            raise ValueError('Roster changed')
        selected = {f.founder for f in families}
        icm = {f.founder for f in families if f.icm}
        paths[unit] = [dict(mother=f.founder,root=f.root,birth_frame=f.birth,first_sample=f.first,
                            final_icm_subtree=f.icm,daughters=f.daughters,sampled_nodes=f.nodes,
                            raw_nanog_gata6=f.values.tolist()) for f in families]
        flow[unit]['entry_iqr_N_G'] = m.iqr.tolist()
        for mult in (0.,.1,.25):
            sister, controls = comparisons(families,m.iqr*mult)
            if mult:
                branches[f'margin_{mult}'][unit] = compare(selected,sister,controls)
                continue
            pairing[unit] = dict(sister=sister,controls=controls)
            branches['primary'][unit] = compare(selected,sister,controls)
            branches['endpoint'][unit] = compare(selected,sister,controls,endpoint=True)
            branches['same_frame'][unit] = compare(selected,sister,controls,same_frame=True)
            branches['eventual_icm'][unit] = compare(icm,sister,controls)
            deletion[unit] = {i:compare(selected-{i},sister,controls)['difference'] for i in sorted(selected)}
    if set(paths)!=set(EXPECTED):
        raise ValueError('Unexpected embryo cohort')
    main_units = branches['primary']
    drop_embryo = {u:mean(r['difference'] for v,r in main_units.items() if v!=u) for u in paths}
    drop_family = {u:{i:mean([value]+[r['difference'] for v,r in main_units.items() if v!=u])
                      for i,value in rows.items()} for u,rows in deletion.items()}
    result = dict(protocol_sha256=sha(PROTOCOL), movie_flow=flow,
                  analyses={k:dict(units=v,summary=equal_embryos(v)) for k,v in branches.items()},
                  leave_one_embryo_differences=drop_embryo,leave_one_family_differences=drop_family)
    save('summary.json',result)
    save('families.json',paths)
    save('pair_orderings.json',pairing)


if __name__=='__main__':
    main()
