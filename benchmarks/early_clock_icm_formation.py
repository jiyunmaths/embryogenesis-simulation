"""Recount ICM membership, existing NANOG/GATA6 calls and inheritance from saved runs."""

import argparse
from collections import Counter
import json
from pathlib import Path

from benchmarks.early_clock_guidance_lineage_timing import HISTORIES, STUDY, ancestry_step, read_run


LABEL = {1: 'NANOG-high', -1: 'GATA6-high', 0: 'unresolved'}
MARKS = (9.125, 12.125, 18.625, 28.125, 34.5)


def load_frames(root, seed):
    study = root / STUDY.name
    frames = read_run(study, 'standard', seed)
    raw = json.loads((study / 'runs' / f'half128-early-{seed}.json').read_text())
    marked = {row['t']: row for row in raw['layer_cells']}
    companion = root / 'early-clock-lineage-v1' / f'{seed}-0.125-half.json'
    replay = None
    if companion.is_file():
        replay = json.loads(companion.read_text())
        if (replay['seed'] != seed or replay['dt'] != .125 or replay['arm'] != 'half' or replay.get('error')
                or not replay['clean_solver'] or not replay['enclosed'] or replay['reached'] < frames[-1]['t']):
            raise ValueError(f'Unqualified per-step replay: {companion}')
    dense = {row['t']: row for row in replay['history']} if replay else {}
    for frame, layer, history in zip(frames, raw['layer_steps'], raw['history'], strict=True):
        t = frame['t']
        addresses = layer['addresses']
        frame['class'] = dict(zip(addresses, layer['cls'], strict=True))
        original = marked.get(t)
        recorded = dense[t] if replay else original
        if replay and (recorded['addresses'] != addresses or recorded['inner'] != layer['inner']
                       or abs(recorded['water_pl'] - history['water_pl']) > 1e-6):
            raise ValueError(f'Per-step replay differs in position or water at t={t}, history {seed}')
        if original and (original['addresses'] != addresses or any(
                original['inner'][i] != frame['position'][a] for i, a in enumerate(addresses))):
            raise ValueError(f'Marked frame differs in positions at t={t}, history {seed}')
        if recorded and (recorded['addresses'] != addresses or (original and recorded['labels'] != original['labels'])
                         or [recorded['labels'].count(k) for k in (1, -1, 0)] != history['counts']):
            raise ValueError(f'Per-cell markers disagree with original records at t={t}, history {seed}')
        frame['labels'] = (dict(zip(addresses, recorded['labels'], strict=True)) if recorded else None)
        frame['whole_tissue_counts'] = dict(zip((LABEL[k] for k in (1, -1, 0)), history['counts'], strict=True))
    return frames, str(companion) if replay else None


def observed_profile(frame, address):
    if frame['labels'] is None:
        return 'unobserved'
    return LABEL[frame['labels'][address]]


def origin(address, founder_inside):
    if len(address) < 5:
        return 'before_32'
    return 'original_inner' if founder_inside[address[:5]] else 'original_outer'


def census(frame, founder_inside):
    groups = {}
    for kind, addresses in (
        ('ICM-class', [a for a, cls in frame['class'].items() if cls == 'I']),
        ('geometrically_inner', [a for a, inside in frame['position'].items() if inside]),
    ):
        groups[kind] = {}
        for cohort in ('original_inner', 'original_outer'):
            subset = [a for a in addresses if origin(a, founder_inside) == cohort]
            groups[kind][cohort] = dict(cells=len(subset), profiles=Counter(observed_profile(frame, a) for a in subset))
    return dict(t=frame['t'], cells=frame['cells'], water_pl=frame['water_pl'],
                per_cell_labels=frame['labels'] is not None, tissue=frame['whole_tissue_counts'], groups=groups)


def ancestral_path(frames, address):
    """Return ordered saved observations for one endpoint branch and its own ancestors."""
    path = []
    for frame in reversed(frames):
        if address not in frame['class']:
            address = address[:-1]
        path.append((frame, address))
    return path[::-1]


def sampled_events(frames, founder_inside):
    indices = {f['t']: i for i, f in enumerate(frames)}
    resolutions, inheritance = [], []
    for start, stop in zip(MARKS[:-1], MARKS[1:], strict=True):
        window = frames[indices[start]:indices[stop] + 1]
        first, last = window[0], window[-1]
        for address, profile in last['labels'].items():
            if profile == 0 or last['class'][address] != 'I':
                continue
            path = ancestral_path(window, address)
            ancestor = path[0][1]
            if first['labels'][ancestor] == 0 and all(f['class'][a] == 'I' for f, a in path):
                resolutions.append(dict(start=start, stop=stop, ancestor=ancestor, address=address,
                                        origin=origin(address, founder_inside), profile=LABEL[profile],
                                        continuously_inside=all(f['position'][a] for f, a in path)))
        for parent, label in first['labels'].items():
            if label == 0 or first['class'][parent] != 'I' or parent in last['class']:
                continue
            descendants = [[a for a in last['class'] if a.startswith(parent + bit)] for bit in ('0', '1')]
            if not all(descendants):
                raise ValueError(f'Missing daughter branch after t={start}: {parent}')
            inheritance.append(dict(start=start, stop=stop, parent=parent, profile=LABEL[label],
                                    origin=origin(parent, founder_inside), descendants=descendants,
                                    both_branches_retain=all(last['labels'][a] == label for group in descendants for a in group),
                                    both_branches_ICM=all(last['class'][a] == 'I' for group in descendants for a in group)))
    return dict(unresolved_to_high_while_ICM=resolutions, marked_mother_followup=inheritance)


def founder_followup(frames):
    """Follow the stage-32 ICM cohort with the same archived marker times in every history."""
    anchor = frames[0]
    result = {a: dict(anchor_label=LABEL[anchor['labels'][a]], anchor_ICM=anchor['class'][a] == 'I',
                      anchor_inside=inside, descendants={}) for a, inside in anchor['position'].items()}
    for address, label in frames[-1]['labels'].items():
        path = ancestral_path(frames, address)
        founder = result[address[:5]]
        record = dict(endpoint=LABEL[label])
        if founder['anchor_ICM'] and founder['anchor_label'] == LABEL[0]:
            first = next((i for i, (f, a) in enumerate(path) if f['t'] in MARKS and f['labels'][a] != 0), None)
            if first is not None:
                change, cell = path[first]
                earlier = path[:first + 1]
                record.update(first_high=observed_profile(change, cell), first_high_t=change['t'],
                              continuously_ICM=all(f['class'][a] == 'I' for f, a in earlier),
                              continuously_inside=all(f['position'][a] for f, a in earlier))
        founder['descendants'][address] = record
    return result


def first_entries(frames, founder_inside):
    seen = set()
    previous = None
    records = []
    for i, frame in enumerate(frames):
        current = {a for a, cls in frame['class'].items() if cls == 'I'}
        inherited = {a for a in frame['class'] if a in seen or (previous and a not in previous and a[:-1] in seen)}
        for address in sorted(current - inherited):
            event = dict(t=frame['t'], address=address, origin=origin(address, founder_inside),
                         at_entry=observed_profile(frame, address), inside_at_entry=frame['position'][address])
            if frame['labels'][address] == 0:
                for later in frames[i + 1:]:
                    if address not in later['class']:
                        event['next_observation'] = 'divided_before_resolution'
                    elif later['class'][address] != 'I':
                        event['next_observation'] = 'left_ICM_before_resolution'
                    elif later['labels'][address] != 0:
                        event['next_observation'] = observed_profile(later, address)
                    if 'next_observation' in event:
                        event['next_t'] = later['t']
                        break
                else:
                    event['next_observation'] = 'unresolved_through_endpoint'
            records.append(event)
        seen = inherited | current
        previous = frame['class']
    return records


def endpoint_order(frames, founder_inside):
    records = []
    end = frames[-1]
    for address, cls in end['class'].items():
        if cls != 'I' or end['labels'][address] == 0:
            continue
        path = ancestral_path(frames, address)
        first_icm_index = next(i for i, (frame, a) in enumerate(path) if frame['class'][a] == 'I')
        label = end['labels'][address]
        last_disagreement = max((i for i, (frame, a) in enumerate(path) if frame['labels'][a] != label), default=-1)
        onset_index = last_disagreement + 1
        frame, ancestor = path[onset_index]
        entry, entrant = path[first_icm_index]
        records.append(dict(address=address, origin=origin(address, founder_inside), profile=LABEL[label],
                            first_ICM_t=entry['t'], label_at_first_ICM=observed_profile(entry, entrant),
                            stable_profile_t=frame['t'], ICM_at_stable_onset=frame['class'][ancestor] == 'I',
                            continuous_ICM_from_entry_to_onset=(onset_index >= first_icm_index and all(
                                f['class'][a] == 'I' for f, a in path[first_icm_index:onset_index + 1])),
                            inside_at_endpoint=end['position'][address]))
    return records


def sampled_recruitment(frames, founder_inside):
    records = []
    for address, cls in frames[-1]['class'].items():
        if cls != 'I' or founder_inside[address[:5]]:
            continue
        path = ancestral_path(frames, address)
        entry, entrant = next((f, a) for f, a in path if f['class'][a] == 'I')
        if entry['labels'] is not None:
            at_entry, source = observed_profile(entry, entrant), 'per_cell'
        elif entry['whole_tissue_counts'][LABEL[0]] == 0:
            at_entry, source = 'classified_sign_unobserved', 'all_cells_resolved'
        elif entry['whole_tissue_counts'][LABEL[0]] == entry['cells']:
            at_entry, source = 'unresolved', 'all_cells_unresolved'
        else:
            at_entry, source = 'unobserved', 'mixed_tissue_counts'
        first = next(((f, a) for f, a in path if f['labels'] is not None and f['labels'][a] != 0), None)
        record = dict(address=address, first_ICM_t=entry['t'], label_at_entry=at_entry, entry_evidence=source)
        if first is not None:
            frame, a = first
            record.update(first_observed_high_t=frame['t'], first_observed_high=observed_profile(frame, a))
        records.append(record)
    return records


def exact_inheritance(frames, founder_inside):
    records = []
    for i, (before, after) in enumerate(zip(frames[:-1], frames[1:], strict=True)):
        mothers = before['class'].keys() - after['class'].keys()
        for parent in sorted(mothers):
            label = before['labels'][parent]
            if len(parent) not in (5, 6) or label == 0 or before['class'][parent] != 'I':
                continue
            daughters = {}
            for address in (parent + '0', parent + '1'):
                until_split = []
                for frame in frames[i + 1:]:
                    if address not in frame['class']:
                        break
                    until_split.append(frame)
                daughters[address] = dict(at_birth=observed_profile(after, address),
                                          held_until_next_split_or_end=all(f['labels'][address] == label for f in until_split),
                                          ICM_at_birth=after['class'][address] == 'I', last_t=until_split[-1]['t'])
            records.append(dict(parent=parent, t=after['t'], mother_profile=LABEL[label],
                                origin=origin(parent, founder_inside), daughters=daughters))
    return records


def analyze(root, seed):
    frames, companion = load_frames(root, seed)
    for a, b in zip(frames[:-1], frames[1:], strict=True):
        ancestry_step(a['class'], b['class'])
    stage = {n: next(f for f in frames if f['cells'] == n) for n in (32, 64, 128)}
    founder_inside = stage[32]['position']
    if stage[32]['water_pl'] != 0. or any(len(a) != 5 for a in founder_inside):
        raise ValueError(f'No liquid-free 32-cell cohort in history {seed}')
    result = dict(history=seed, companion=companion, frames=len(frames),
                  stage_census={n: census(f, founder_inside) for n, f in stage.items()},
                  saved_mark_census=[census(f, founder_inside) for f in frames if f['t'] in MARKS],
                  sampled=sampled_events(frames, founder_inside),
                  sampled_outer_origin_recruitment=sampled_recruitment(frames, founder_inside),
                  founder_followup=founder_followup([f for f in frames if f['t'] >= stage[32]['t']]))
    if companion:
        result['full_trajectory'] = dict(first_ICM_entries=first_entries(frames, founder_inside),
                                         stable_endpoint_order=endpoint_order(frames, founder_inside),
                                         daughter_retention=exact_inheritance(frames, founder_inside))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--benchmark-root', type=Path, default=STUDY.parent)
    args = parser.parse_args()
    broader = json.loads((args.benchmark_root / STUDY.name / 'registration.json').read_text())['pins']
    overlapping = args.benchmark_root / 'early-clock-lineage-v1' / 'registration.json'
    companion = json.loads(overlapping.read_text())['pins'] if overlapping.is_file() else {}
    common = broader.keys() & companion.keys()
    if any(broader[name] != companion[name] for name in common):
        raise ValueError('The studies disagree on versions of their shared pinned inputs')
    results = [analyze(args.benchmark_root, seed) for seed in HISTORIES]
    if any(row['companion'] for row in results) and not common:
        raise ValueError('The replay files lack matching registered provenance')
    print(json.dumps(dict(arm='half128', marker_calls='archived categorical labels',
                          shared_pinned_inputs=len(common), results=results), indent=2))


if __name__ == '__main__':
    main()
