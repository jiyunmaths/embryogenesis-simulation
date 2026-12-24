"""Follow prospectively assigned hour-16 marker directions through the movie."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from benchmarks.stage_response import lineage_heldout_persistence as lineage

reader = lineage.prior
ROOT = reader.ROOT
STUDY = '2026-11-24-hour16-opposition'
PIN = ROOT / 'archive/study-launches' / STUDY / 'registration.json'
REVIEW = ROOT / 'archive/study-reviews' / STUDY
PROTOCOL = ROOT / 'docs/hour16_opposition_protocol.md'
UNITS = ('NG-2', 'NG-1')
SIDES = ('N', 'G')
METRICS = ('immediate', 'ever', 'late', 'terminal_match', 'joint', 'opposite_joint', 'late_relative')


def register():
    specs = reader.read(reader.CONFIG)['recordings']
    manifest = reader.NATIVE / 'result.json'
    assert lineage.sha(manifest) == '8841759d271168dc5c8718f59aba630d3eaa50c61fc6b3abec12b9b14f82c0ee'
    expected = reader.read(manifest)['artifacts']
    src = Path(__file__).resolve()
    files = [PROTOCOL, src, src.with_name('hour16_opposition_audit.py'), Path(lineage.__file__),
             Path(reader.__file__), src.with_name('raw_division.py'), Path(reader.previous.__file__),
             reader.CONFIG, reader.previous.AUTHOR, manifest]
    for unit in UNITS:
        p = reader.raw_path(specs[unit])
        assert lineage.sha(p) == expected[str(p)]
        files.append(p)
    lineage.write_new(PIN, dict(frozen_utc=datetime.now(timezone.utc).isoformat(), units=UNITS,
                      evaluation='NG-1', authorization='Use NG-1 after freezing the rule',
                      inputs={str(p):lineage.sha(p) for p in files}))


def verify():
    for path, expected in reader.read(PIN)['inputs'].items():
        if lineage.sha(Path(path)) != expected:
            raise ValueError(f'Registered input changed: {path}')


def direction(xy, median):
    if xy is None or median is None or not np.isfinite(xy).all():
        return '?'
    n, g = np.asarray(xy) - median
    if n > 0 and g < 0:
        return 'N'
    if g > 0 and n < 0:
        return 'G'
    return 'other'


def class_side(label):
    if label is None:
        return '?'
    if label.startswith('EPI'):
        return 'N'
    return 'G' if label == 'PE' else 'other'


def match(profile, side):
    return None if profile == '?' else profile == side


def jointly(values):
    if False in values:
        return False
    return None if None in values else True


def window(calls, hours, side):
    return jointly([match(calls.get(h, '?'), side) for h in hours])


def outcomes(calls, ranks, side, last, terminal):
    late_hours = range(last-4, last+1)
    ends = range(21, last+1)
    runs = {h:window(calls, range(h-4,h+1), side) for h in ends}
    first = next((h for h,v in runs.items() if v is True), None)
    late = window(calls, late_hours, side) if last >= 21 else None
    opp = 'G' if side == 'N' else 'N'
    label = class_side(terminal)
    return dict(immediate=window(calls,range(17,21),side), late=late,
                ever=True if first is not None else (None if not runs or None in runs.values() else False),
                first_run=[first-4,first] if first is not None else None,
                terminal_match=match(label,side), joint=jointly([late,match(label,side)]),
                opposite_joint=jointly([window(calls,late_hours,opp) if last>=21 else None,match(label,opp)]),
                late_relative=window(ranks,late_hours,side) if last>=21 else None)


def cohort_at_landmark(m, entry, ids):
    cut = entry+64
    by_cell = defaultdict(list)
    for i,path,w in lineage.descendants(m, cut):
        by_cell[i].append((path,w))
    parent = {child:i for i,kids in enumerate(m['children']) for child in kids}
    cells, exclusion = {}, Counter()
    for i, paths in by_cell.items():
        f = i
        while f in parent and m['frame'][f] > entry:
            f = parent[f]
        hits = sum(m['names'][p[-1]] in ids for p,_ in paths)
        if m['frame'][f] != entry:
            exclusion['no_entry_founder'] += 1
        elif hits != len(paths):
            exclusion['mixed_descendants' if hits else 'no_terminal_ICM'] += 1
        else:
            before = [i]
            while len(before)<8 and before[-1] in parent:
                j = parent[before[-1]]
                if len(m['children'][j])!=1:
                    break
                before.append(j)
            readings = m['xy'][before]
            valid = readings[np.isfinite(readings).all(axis=1)]
            cells[i] = dict(founder=m['names'][f], raw=valid.mean(0).tolist() if len(valid)>=2 else None,
                            pre_readings=len(valid), paths=paths)
    return cells, exclusion


def tally(rows, side):
    rs = [r for r in rows if r['direction']==side]
    weight = sum(r['weight'] for r in rs)
    def metric(k):
        yes, no = [sum(r['weight'] for r in rs if r[k] is v) for v in (True, False)]
        known = yes+no
        return dict(yes=yes, no=no, unknown=weight-known, known_fraction=known/weight if weight else None,
                    fraction=yes/known if known else None, bounds=[yes/weight, (weight-no)/weight] if weight else None)
    labels = Counter()
    for r in rs:
        labels[r['terminal_label'] or 'unlabelled'] += r['weight']
    binary = [r for r in rs if class_side(r['terminal_label']) in SIDES]
    by_start = {}
    for start_profile in ('same', 'different', 'unknown'):
        subset = [r for r in rs if r['absolute_at_16']==start_profile]
        by_start[start_profile] = dict(weight=sum(r['weight'] for r in subset),
                         joint_yes=sum(r['weight'] for r in subset if r['joint'] is True),
                         joint_unknown=sum(r['weight'] for r in subset if r['joint'] is None))
    return dict(cells=len({r['cell'] for r in rs}), founders=len({r['founder'] for r in rs}),
                leaves=len(rs), weight=weight, metrics={k:metric(k) for k in METRICS}, by_start=by_start,
                terminal_labels=dict(labels), binary_label_agreement=(
                    sum(r['weight'] for r in binary if r['terminal_match'])/sum(r['weight'] for r in binary)
                    if binary else None))


def score(unit):
    spec = reader.read(reader.CONFIG)['recordings'][unit]
    m = reader.movie(spec)
    frame, names = m['frame'], m['names']
    first = int(np.flatnonzero(np.bincount(frame)>=32)[0])
    entry = first + (-first)%spec['stride']
    final = int(frame.max())
    last = (final-entry-1)//4
    ids, labels = reader.annotation(spec)
    assert all(frame[m['index'][n]]==final for n in ids)
    cells, exclude = cohort_at_landmark(m,entry,set(ids))
    valid = [c['raw'] for c in cells.values() if c['raw'] is not None]
    med = np.median(valid,axis=0) if valid else None
    leaves = lineage.descendants(m,entry)
    refs = lineage.terminal_references(m,leaves,labels,'terminal_frame')
    roots = {c['founder'] for c in cells.values()} | {r['root'] for r in refs}
    bounds = {k:lineage.calibrate(refs,k) for k in sorted(roots)}
    diagnostic = defaultdict(Counter)
    for r in refs:
        diagnostic[class_side(r['label'])][lineage.call(r['xy'],bounds[r['root']]['bounds'])] += 1
    accuracy = {s:(diagnostic[s][s]/sum(diagnostic[s].values()) if diagnostic[s] else None) for s in SIDES}
    nodes = defaultdict(set)
    for c in cells.values():
        for path,_ in c['paths']:
            for h,j in enumerate(path[::4],16):
                if h<=last and np.isfinite(m['xy'][j]).all():
                    nodes[h].add(j)
    centers = {h:np.median(m['xy'][sorted(js)],axis=0) for h,js in nodes.items() if js}
    inventory, rows = [], []
    for i,c in cells.items():
        side = direction(c['raw'],med)
        fold = bounds[c['founder']]['bounds']
        at16 = lineage.call(c['raw'],fold)
        inventory.append(dict(cell=names[i], founder=c['founder'], raw=c['raw'], paired_readings=c['pre_readings'],
                              direction=side, absolute_at_16=at16))
        if side not in SIDES:
            continue
        for path,w in c['paths']:
            hours = {h:j for h,j in enumerate(path[::4],16) if 16<h<=last}
            calls = {h:lineage.call(m['xy'][j],fold) for h,j in hours.items()}
            ranks = {h:direction(m['xy'][j],centers.get(h)) for h,j in hours.items()}
            terminal = names[path[-1]]
            rows.append(dict(cell=names[i],founder=c['founder'],direction=side,weight=w,endpoint=terminal,
                       terminal_label=labels.get(terminal),absolute_at_16=('unknown' if at16=='?' else
                       'same' if at16==side else 'different'), absolute_calls=calls,relative_calls=ranks,
                       **outcomes(calls,ranks,side,last,labels.get(terminal))))
    by_side = {s:tally(rows,s) for s in SIDES}
    for s,group in by_side.items():
        assert group['weight']==group['cells']
    gates = dict(early_support=all(g['cells']>=3 and g['founders']>=2 for g in by_side.values()),
                 coverage=all((g['metrics']['joint']['known_fraction'] or 0)>=.8 for g in by_side.values()),
                 matching_majority=all((g['metrics']['joint']['fraction'] or 0)>.5 for g in by_side.values()),
                 calibration=all(x is not None and x>=.8 for x in accuracy.values()))
    return dict(unit=unit, role=spec['role'], entry_frame=entry, final_frame=final, end_hour=(final-entry)/4,
                late_window=list(range(last-4,last+1)) if last>=21 else [], landmark_total=int(sum(frame==entry+64)),
                exclusion=dict(exclude), eligible=len(cells), directions=dict(Counter(r['direction'] for r in inventory)),
                landmark_medians=med.tolist() if med is not None else None, cells=inventory,
                terminal_annotation_counts=dict(Counter(labels.values())), unlabelled_icm=len(set(ids)-set(labels)),
                reference_nodes_outside_entry=sorted(set(labels)-{r['node'] for r in refs}), folds=bounds,
                diagnostic={s:dict(d) for s,d in diagnostic.items()}, accuracy=accuracy,
                sides=by_side, gates=gates, positive_screen=all(gates.values()), paths=rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action',choices=['register','run'])
    if parser.parse_args().action=='register':
        register()
    else:
        verify()
        lineage.write_new(REVIEW/'result.json', dict(registration_sha256=lineage.sha(PIN),
                 scored_utc=datetime.now(timezone.utc).isoformat(),movies={u:score(u) for u in UNITS}))
