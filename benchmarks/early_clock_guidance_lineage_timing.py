"""Trace lineage coverage and recruitment in the saved early-clock half-filling pairs."""

import argparse
import json
from pathlib import Path

from benchmarks.early_clock_lineage_score import _position


STUDY = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/early-clock-division-v1')
ARMS = {'standard': 'half128', 'guided': 'r5_half128'}
HISTORIES = range(1311, 1316)
TARGET_PL = 270.
SUSTAINED_TIME = 1.


def read_run(directory, arm, seed):
    path = directory / 'runs' / f'{ARMS[arm]}-early-{seed}.json'
    raw = json.loads(path.read_text())
    ledger = raw['ledger']
    water_moved = ledger['influx'] - ledger['efflux']
    guided_mothers = {row['mother'] for row in raw['axes'] if len(row['mother']) == 5}
    if (raw['job'] != dict(arm=ARMS[arm], clock='early', seed=seed)
            or raw['reached'] != 34.5 or raw['step'] != .125 or raw['rate'] != .5
            or raw.get('error') or raw['status'] or not raw['layer_aligned'] or raw['surface_area_max'] != 0.
            or raw['water_steps'] != len(raw['shell']) or raw['held_from'] is not None
            or ledger['residual_abs'] > 1e-5 * water_moved + 1e-9
            or len(guided_mothers) != (32 if arm == 'guided' else 0)):
        raise ValueError(f'Unqualified half-filling record: {path}')
    frames = []
    for water, cell in zip(raw['history'], raw['layer_steps'], strict=True):
        position = _position(cell)
        if (cell['t'] != water['t'] or len(position) != water['cells']
                or sum(position.values()) != water['inner'] or set(cell['inner']) - {'0', '1'}):
            raise ValueError(f'Position and water records disagree at t={cell["t"]}: {path}')
        frames.append(dict(t=cell['t'], water_pl=water['water_pl'], cells=water['cells'], position=position))
    return frames


def ancestry_step(before, after):
    mothers = before.keys() - after.keys()
    newborns = after.keys() - before.keys()
    if newborns != {mother + bit for mother in mothers for bit in ('0', '1')}:
        raise ValueError('A saved division does not replace one mother by both daughters')
    return newborns


def position_event(frame, address, newborns, first_64, first_128):
    t = frame['t']
    if t <= first_64:
        stage = '32_to_64'
    elif t <= first_128:
        stage = '64_to_128'
    else:
        stage = 'after_128'
    return dict(t=t, water_pl=frame['water_pl'], cells=frame['cells'], address=address, stage=stage,
                route='own_division' if address in newborns else 'same_address', any_division=bool(newborns))


def coverages(position, founders):
    counts = {root: [0, 0] for root in founders}
    for address, inside in position.items():
        count = counts[address[:5]]
        count[0] += int(inside)
        count[1] += 1
    if any(total == 0 for _, total in counts.values()):
        raise ValueError('An original lineage disappeared')
    return counts


def profile(frames, anchor_index):
    frames = frames[anchor_index:]
    anchor = frames[0]
    founders = anchor['position']
    cohort = sorted(a for a, inside in founders.items() if inside)
    first_64 = next(r['t'] for r in frames if r['cells'] == 64)
    first_128 = next(r['t'] for r in frames if r['cells'] == 128)
    match_index = next(i for i, r in enumerate(frames) if r['water_pl'] >= TARGET_PL)
    match = frames[match_index]
    if match['cells'] != 128 or anchor['water_pl'] != 0. or any(len(root) != 5 for root in founders):
        raise ValueError('Expected original 32-cell state before liquid and 128 cells at the volume match')

    episodes = {root: [] for root in cohort}
    entries = {root: [] for root, inside in founders.items() if not inside}
    founder_divisions = {}
    milestones = {}
    previous = anchor['position']
    for frame in frames[1:match_index + 1]:
        position = frame['position']
        births = ancestry_step(previous, position)
        status = coverages(position, founders)
        for mother in sorted(previous.keys() - position.keys()):
            if len(mother) == 5:
                founder_divisions[mother] = dict(t=frame['t'], water_pl=frame['water_pl'],
                                                 mother_inside=previous[mother],
                                                 inside_daughters=[a for a in (mother + '0', mother + '1')
                                                                   if position[a]])
        # Along each initially outside branch, inherit its own ancestors' entry events across cleavage.
        new_entries = {}
        for address, inside in position.items():
            if founders[address[:5]]:
                continue
            predecessor = address[:-1] if address in births else address
            earlier = entries[predecessor]
            event = inside and not previous[predecessor]
            new_entries[address] = (earlier + [position_event(frame, address, births, first_64, first_128)]
                                    if event else earlier)
        entries = new_entries
        for lineage, spells in episodes.items():
            inside, total = status[lineage]
            pending = spells[-1] if spells and 'recovered_t' not in spells[-1] else None
            if inside == total:
                if pending is not None:
                    pending['recovered_t'] = frame['t']
            elif pending is None:
                onsets = [position_event(frame, a, births, first_64, first_128)
                          for a, covered in position.items() if a.startswith(lineage) and not covered]
                routes = {event['route'] for event in onsets}
                spells.append(dict(t=frame['t'], last_t=frame['t'], water_pl=frame['water_pl'], still_inside=inside,
                                   route=next(iter(routes)) if len(routes) == 1 else 'mixed',
                                   events=onsets, any_division=bool(births)))
            else:
                pending['last_t'] = frame['t']
                if frame['t'] - pending['t'] >= SUSTAINED_TIME:
                    pending.setdefault('confirmed_t', frame['t'])
        if frame['t'] in (first_64, first_128, match['t']):
            milestones[str(frame['cells']) if frame is not match else 'at_270'] = dict(
                t=frame['t'], water_pl=frame['water_pl'], cells=frame['cells'],
                original_inside=sum(status[root][0] for root in cohort),
                outside_origin_inside=sum(x[0] for root, x in status.items() if not founders[root]),
                fully_covered=[root for root in cohort if status[root][0] == status[root][1]],
                original_with_any_inside=[root for root in cohort if status[root][0] > 0])
        previous = position

    at_match_positions = match['position']
    if founder_divisions.keys() != founders.keys():
        raise ValueError('The original 32-cell cleavage round is incomplete')
    recruits = {a: dict(founder=a[:5], first_entry=events[0], latest_entry=events[-1], entries=len(events))
                for a, events in sorted(entries.items()) if at_match_positions[a]}
    return dict(original_lineages=cohort, milestones=milestones, exposure_episodes=episodes,
                founder_divisions=founder_divisions, outside_origin_inside_at_270=recruits)


def compare(directory, seed):
    arms = {a: read_run(directory, a, seed) for a in ARMS}
    indices = {a: next(i for i, f in enumerate(rows) if f['cells'] == 32) for a, rows in arms.items()}
    through_anchor = [arms[a][:i + 1] for a, i in indices.items()]
    if through_anchor[0] != through_anchor[1]:
        raise ValueError(f'Paired pre-filling trajectories disagree in history {seed}')
    scored = {a: profile(rows, indices[a]) for a, rows in arms.items()}
    standard, guided = [p['milestones']['at_270'] for p in scored.values()]
    if standard['t'] != guided['t'] or abs(standard['water_pl'] - guided['water_pl']) > 1e-6:
        raise ValueError(f'Matched samples differ in history {seed}')
    lost = sorted(set(standard['fully_covered']) - set(guided['fully_covered']))
    gained = sorted(set(guided['fully_covered']) - set(standard['fully_covered']))
    return dict(history=seed, lost_full_coverage=lost, gained_full_coverage=gained, arms=scored)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study-dir', type=Path, default=STUDY)
    args = parser.parse_args()
    results = [compare(args.study_dir, seed) for seed in HISTORIES]
    print(json.dumps(dict(target_pl=TARGET_PL, sustained_time=SUSTAINED_TIME, results=results), indent=2))


if __name__ == '__main__':
    main()
