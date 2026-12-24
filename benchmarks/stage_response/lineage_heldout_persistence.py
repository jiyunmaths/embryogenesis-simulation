"""Use different 32-cell lineages in NG-2 to calibrate and evaluate joint reporter calls."""
import argparse
import json
import platform
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from benchmarks.stage_response import joint_marker_followup as prior
from benchmarks.stage_response.calibrated_formation import sha

ROOT = prior.ROOT
PROTOCOL = ROOT / 'docs/lineage_heldout_persistence_protocol.md'
LAUNCH = ROOT / 'archive/study-launches/2026-11-24-lineage-heldout-persistence'
REVIEW = ROOT / 'archive/study-reviews/2026-11-24-lineage-heldout-persistence'
UNIT = 'NG-2'
MODES = ('terminal_frame', 'last_two_hours')
LANDMARKS = (16, 20)
SINGLES = ('N', 'G')
OUTCOMES = ('persistent', 'interrupted', 'censored')


def write_new(path, obj):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open('x') as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write('\n')


def register():
    spec = prior.read(prior.CONFIG)['recordings'][UNIT]
    raw = prior.raw_path(spec)
    assert spec['role'] == 'development' and spec['quality_intervals'] == []
    old = prior.read(prior.LAUNCH / 'registration.json')['inputs']
    for p in (raw, prior.CONFIG, prior.previous.AUTHOR, prior.previous.OUT / 'lineages.json'):
        assert sha(p) == old[str(p)], p
    files = [PROTOCOL, Path(__file__), Path(prior.__file__), Path(prior.previous.__file__),
             Path(__file__).with_name('raw_division.py'), Path(__file__).with_name('lineage_heldout_persistence_audit.py'),
             prior.CONFIG, raw, prior.previous.AUTHOR, prior.previous.OUT / 'lineages.json',
             prior.previous.LAUNCH / 'registration.json', prior.LAUNCH / 'registration.json']
    write_new(LAUNCH/'registration.json', dict(inputs={str(p):sha(p) for p in files},
              python=platform.python_version(), numpy=np.__version__, unit=UNIT, landmarks=LANDMARKS))


def descendants(movie, entry):
    leaves = []
    starts = np.flatnonzero(movie['frame'] == entry)
    for root in starts:
        live = [(int(root), [int(root)], 1.)]
        while live:
            node, path, weight = live.pop()
            kids = movie['children'][node]
            if kids:
                live.extend((k, path+[k], weight/len(kids)) for k in kids)
            else:
                leaves.append((int(root), path, weight))
    return leaves


def terminal_references(movie, leaves, labels, mode):
    records = []
    for root, path, _ in leaves:
        node = path[-1]
        name = movie['names'][node]
        if name not in labels:
            continue
        selected = [node]
        if mode == 'last_two_hours':
            for p in path[-2::-1]:
                if movie['frame'][node] - movie['frame'][p] >= 8 or len(movie['children'][p]) != 1:
                    break
                selected.append(p)
        xy = movie['xy'][selected]
        valid = xy[np.isfinite(xy).all(1)]
        minimum = 2 if mode == 'last_two_hours' else 1
        value = valid.mean(0).tolist() if len(valid) >= minimum else None
        records.append(dict(node=name, root=movie['names'][root], label=labels[name], xy=value,
                            readings=len(valid)))
    return records


def calibrate(records, heldout):
    names, lineages, medians = {}, {}, {}
    for label in ('EPI', 'PE'):
        train = [r for r in records if r['root'] != heldout and r['label'].startswith(label) and r['xy'] is not None]
        names[label] = sorted(r['node'] for r in train)
        lineages[label] = sorted({r['root'] for r in train})
        if len(train) >= 3:
            medians[label] = np.median([r['xy'] for r in train], axis=0)
    bounds = None
    if len(medians) == 2:
        e, p = medians['EPI'], medians['PE']
        low, high = np.array([p[0], e[1]]), np.array([e[0], p[1]])
        if (high > low).all():
            bounds = [low.tolist(), high.tolist()]
    return dict(training_nodes=names, training_founders=lineages, bounds=bounds)


def call(x, bounds):
    if x is None or bounds is None:
        return '?'
    lo, hi = np.asarray(bounds)
    return prior.profile((np.asarray(x)-lo)/(hi-lo))


def trace_record(movie, path, weight, entry, landmark, bounds, labels):
    names = movie['names']
    hour_nodes = {h:path[4*h] for h in range(len(path[::4]))}
    missing = np.full(2, np.nan)
    def raw(h):
        return movie['xy'][hour_nodes[h]] if h in hour_nodes else missing
    def average(hours):
        return prior.pair_mean(np.stack([raw(h) for h in hours]))
    before = call(average(range(3)), bounds)
    mean_call = call(average(range(landmark-2, landmark+1)), bounds)
    observed = call(raw(landmark), bounds)
    enrolled = (bounds is not None and before not in (*SINGLES, '?') and
                mean_call in SINGLES and landmark in hour_nodes)
    subsequent = {h:call(raw(h), bounds) for h in range(landmark+1,landmark+5)}
    state, first, at_first = prior.window(subsequent,mean_call,landmark+1,landmark+4) if enrolled else (None,None,None)
    lm_node = hour_nodes.get(landmark)
    end_name = names[path[-1]]
    splits = [names[i] for i in path[4*landmark:4*(landmark+4)] if len(movie['children'][i])>1]
    labels_at_end = labels.get(end_name)
    return dict(founder=names[path[0]], landmark_node=names[lm_node] if lm_node is not None else None,
                end_node=end_name, terminal_label=labels_at_end, weight=weight, entry_profile=before,
                mean_landmark=mean_call, actual_landmark=observed, enrolled=enrolled, calls=subsequent,
                outcome=state, first_contrary_hour=first, first_contrary_profile=at_first,
                division_nodes=splits)


def summarize(rows, strict=False):
    kept = [r for r in rows if r['enrolled'] and (not strict or r['actual_landmark']==r['mean_landmark'])]
    def group(rs):
        wt = {state:sum(r['weight'] for r in rs if r['outcome']==state) for state in OUTCOMES}
        evaluable = wt['persistent']+wt['interrupted']
        return dict(branches=len({r['landmark_node'] for r in rs}), founders=len({r['founder'] for r in rs}),
                    weight=sum(wt.values()), **wt, fraction=wt['persistent']/evaluable if evaluable else None)
    label_table = {s:dict() for s in OUTCOMES}
    for r in kept:
        key = r['mean_landmark']+' to '+(r['terminal_label'] or 'unlabelled')
        t = label_table[r['outcome']]
        t[key] = t.get(key,0.)+r['weight']
    return dict(all=group(kept), by_profile={k:group([r for r in kept if r['mean_landmark']==k]) for k in SINGLES},
                both_high_at_entry=group([r for r in kept if r['entry_profile']=='both_high']),
                starting_both_high_weight=sum(r['weight'] for r in rows if r['entry_profile']=='both_high'),
                evaluable_at_entry=sum(r['weight'] for r in rows if r['entry_profile']!='?'),
                preexisting_single_weight=sum(r['weight'] for r in rows if r['entry_profile'] in SINGLES),
                per_founder={f:group([r for r in kept if r['founder']==f]) for f in sorted({r['founder'] for r in rows})},
                division_nodes=sorted({i for r in kept for i in r['division_nodes']}),terminal_labels=label_table)


def run():
    pin = LAUNCH/'registration.json'
    for p, digest in prior.read(pin)['inputs'].items():
        if sha(Path(p)) != digest:
            raise ValueError('Changed registered input: '+p)
    spec = prior.read(prior.CONFIG)['recordings'][UNIT]
    movie = prior.movie(spec)
    entry = prior.read(prior.previous.LAUNCH/'registration.json')['entry_frames'][UNIT]
    ids, labels = prior.annotation(spec)
    leaves = descendants(movie, entry)
    all_by_root = defaultdict(list)
    for root,path,weight in leaves:
        all_by_root[movie['names'][root]].append((movie['names'][path[-1]],weight))
    assert all(sum(w for _,w in paths)==1 for paths in all_by_root.values())
    cohort = {k for k,ls in all_by_root.items() if all(v in ids for v,w in ls)
              and np.isfinite(movie['xy'][movie['index'][k]]).all()}
    saved = prior.read(prior.previous.OUT/'lineages.json')['founders'][UNIT]
    assert cohort=={k for k,v in saved.items() if v}
    results = dict(registration_sha256=sha(pin), unit=UNIT, entry_frame=entry,
                   final_frame=int(movie['frame'].max()), cohort=sorted(cohort), modes={})
    assert entry + 4*(max(LANDMARKS)+4) < movie['frame'].max()-7
    for mode in MODES:
        refs = terminal_references(movie, leaves, labels, mode)
        folds = {k:calibrate(refs,k) for k in sorted(cohort|{r['root'] for r in refs})}
        accuracy = defaultdict(Counter)
        for r in refs:
            r['heldout_profile'] = call(r['xy'],folds[r['root']]['bounds'])
            lab = 'EPI' if r['label'].startswith('EPI') else r['label']
            accuracy[lab][r['heldout_profile']] += 1
        per_class = {lab:accuracy[lab][pred]/sum(accuracy[lab].values())
                     for lab,pred in [('EPI','N'),('PE','G')] if sum(accuracy[lab].values())}
        by_time = {}
        for h in LANDMARKS:
            rows = [trace_record(movie,path,w,entry,h,folds[movie['names'][i]]['bounds'],labels)
                    for i,path,w in leaves if movie['names'][i] in cohort]
            assert sum(r['weight'] for r in rows)==len(cohort)
            by_time[str(h)] = dict(primary=summarize(rows), actual_landmark_required=summarize(rows,True), rows=rows)
        results['modes'][mode] = dict(reference_nuclei=refs, folds=folds, terminal_accuracy=dict(accuracy),
                  per_class_accuracy=per_class, passes_80_percent=len(per_class)==2 and min(per_class.values())>=.8,
                  terminal_ids_without_entry=sorted(set(ids)-{r['node'] for r in refs}),landmarks=by_time)
    return results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['register','run'])
    if parser.parse_args().action=='register':
        register()
    else:
        write_new(REVIEW/'result.json',run())
