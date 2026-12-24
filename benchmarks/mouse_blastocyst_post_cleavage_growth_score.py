"""Independently locate early exterior faces in the wet-cleavage factorial."""

import argparse
from hashlib import sha256
import json
from math import isfinite
from pathlib import Path

from benchmarks.mouse_blastocyst_cleavage_causality_score import (
    COHORTS,
    WALL_CUTOFF,
    arm_quality,
    lineage_state,
    summarize_state,
)


DATA = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
OUT = DATA / 'mouse-blastocyst-post-cleavage-growth-v1'
REFERENCE = DATA / 'mouse-blastocyst-cleavage-causality-v1'
CHECKPOINTS = DATA / 'mouse-blastocyst-cleavage-replay-v1'
HISTORY = 1314
TIMESTEPS = (.0625, .03125)
TARGETS = ('101110', '101111')
START = 9.5
HOLD_END = 9.75
END = 11.
RATE = .10
CUT_TIMES = (9.5, 10.5)
PLATEAU_TOL = 1e-8
PHASES = ('pre_growth', 'post_growth', 'post_guard', 'post_relax', 'post_regraph')
ARMS = ('native_fill', 'native_hold', 'local_fill', 'local_hold')


def source_audit(seed, dt, checkpoint, reference, checkpoints):
    suffix = '' if dt == TIMESTEPS[0] else f'-dt{dt:g}'
    archive = json.loads((reference / f'{seed}{suffix}.json').read_text())
    payload = checkpoints / f'{seed}-t{START:g}.checkpoint.pkl'
    if (archive['seed'] != seed or archive['dt'] != dt or not archive['native_audit']['passes']
            or checkpoint != archive['checkpoint_sha256'] or checkpoint != sha256(payload.read_bytes()).hexdigest()):
        raise ValueError('The factorial does not use the verified wet-cleavage checkpoint')
    return archive['arms']


def compare_reference(rows, cuts, archive):
    """Check the unchanged full-fill path without requiring equal endpoints."""
    archive_rows = {row['t']: row for row in archive['rows']}
    archive_cuts = {row['t']: row for row in archive['cuts']}
    matches = all(all(row[key] == archive_rows[row['t']][key] for key in ('addresses', 'inner', 'labels', 'crossing'))
                  for row in rows)
    water = max(abs(row['water_pl'] - archive_rows[row['t']]['water_pl']) for row in rows)
    area = max(abs(a - b) for row in rows for a, b in zip(row['exterior_area_um2'],
                                                        archive_rows[row['t']]['exterior_area_um2'], strict=True))
    division = all(cut['addresses'] == archive_cuts[cut['t']]['addresses'] and
                   [a <= WALL_CUTOFF for a in cut['outer']] ==
                   [a <= WALL_CUTOFF for a in archive_cuts[cut['t']]['outer']] for cut in cuts)
    return dict(passes=bool(matches and division and water <= 1e-6 and area <= 1e-4),
                discrete_fields_match=matches, cut_coverage_matches=division,
                maximum_water_difference_pl=water, maximum_area_difference_um2=area)


def sample_counts(addresses, outer, cohorts):
    if any(not isfinite(value) or value < 0. for value in outer):
        raise ValueError('Invalid raw exterior face areas')
    mask = [area <= WALL_CUTOFF for area in outer]
    return {key: summarize_state(lineage_state(addresses, mask, cohorts[key])) for key in COHORTS}


def clock_grid(dt):
    return [START + i * dt for i in range(round((END - START) / dt) + 1)]


def verify_timeline(arm, dt):
    rows, cuts, stages = (arm[k] for k in ('rows', 'cuts', 'stages'))
    if (arm['dt'] != dt or [row['t'] for row in rows] != clock_grid(dt)
            or tuple(cut['t'] for cut in cuts) != CUT_TIMES or len(stages) + 1 != len(rows)):
        raise ValueError('Unexpected saved timeline or cleavage schedule')
    if not isfinite(arm['accepted_relaxation']) or not 0. <= arm['accepted_relaxation'] <= arm['proposed_relaxation']:
        raise ValueError('Invalid accepted mechanical interval')
    if abs(arm['proposed_relaxation'] - RATE * (END - START)) > 1e-12:
        raise ValueError('The nominal mechanical mobility changed')
    by_cut = {cut['t']: cut for cut in cuts}
    for first, last, step in zip(rows[:-1], rows[1:], stages, strict=True):
        if ((step['t'], step['end_t']) != (first['t'], last['t']) or set(step['phases']) != set(PHASES)
                or step['addresses'] != last['addresses'] or len(last['inner']) != len(last['addresses'])):
            raise ValueError('A mechanical-stage trace is out of order')
        if (not isfinite(step['area_to_um2']) or step['area_to_um2'] <= 0.
                or not isfinite(step['water_pl']) or step['water_pl'] < 0.
                or not isinstance(step['guard_nudges'], int) or step['guard_nudges'] < 0):
            raise ValueError('Invalid mechanical-stage metadata')
        for phase in PHASES:
            source = step['phases'][phase]
            if not isfinite(source['cavity_outer_max']) or source['cavity_outer_max'] < 0.:
                raise ValueError('Invalid cavity exterior face area')
            if len(source['outer']) != len(step['addresses']):
                raise ValueError('Exterior face areas do not align with the stage')
        start = by_cut.get(first['t'], first)
        pre_growth = step['phases']['pre_growth']['outer']
        if start['addresses'] != step['addresses']:
            raise ValueError('A division stage is misaligned with the daughter addresses')
        if 'outer' in start:
            starts_match = pre_growth == start['outer']
        else:
            starts_match = all(abs(area * step['area_to_um2'] - saved) <= 1e-8
                               for area, saved in zip(pre_growth, start['exterior_area_um2'], strict=True))
        end = step['phases']['post_regraph']['outer']
        ends_match = all(abs(area * step['area_to_um2'] - saved) <= 1e-8
                         for area, saved in zip(end, last['exterior_area_um2'], strict=True))
        end_mask = ''.join('1' if value <= WALL_CUTOFF else '0' for value in end)
        if not starts_match or not ends_match or end_mask != last['inner']:
            raise ValueError('The stage boundary geometry disagrees with the independently saved readout')
    return rows, by_cut, stages


def stage_events(rows, cuts, stages, cohorts):
    events = []
    for first, step in zip(rows[:-1], stages, strict=True):
        common = dict(t=step['t'], end_t=step['end_t'], addresses=step['addresses'], scale=step['area_to_um2'])
        if first['t'] in cuts:
            cut = cuts[first['t']]
            events.append(dict(common, phase='cleavage_refit', water_pl=first['water_pl'], outer=cut['outer']))
        for phase in PHASES:
            source = step['phases'][phase]
            events.append(dict(common, phase=phase, water_pl=step['water_pl'], **source))
    for event in events:
        event['cohort_counts'] = sample_counts(event['addresses'], event['outer'], cohorts)
    return events


def first_exterior(events, cell, um2_cutoff=None):
    for event in events:
        area = event['outer'][event['addresses'].index(cell)]
        um2 = area * event['scale']
        exposed = area > WALL_CUTOFF if um2_cutoff is None else um2 > um2_cutoff
        if exposed:
            return dict(t=event['t'], end_t=event['end_t'], phase=event['phase'],
                        water_pl=event['water_pl'], exterior_area_um2=um2)
    return None


def arm_summary(arm, dt, held):
    rows, cuts, stages = verify_timeline(arm, dt)
    cohorts = arm['cohorts']
    events = stage_events(rows, cuts, stages, cohorts)
    hold_events = [event for event in events if event['end_t'] <= HOLD_END]
    initial_water = rows[0]['water_pl']
    through_hold = [row['water_pl'] for row in rows if row['t'] <= HOLD_END]
    through_hold.extend(event['water_pl'] for event in hold_events)
    drift = max(abs(water - initial_water) for water in through_hold)
    hold_row = next(row for row in rows if row['t'] == HOLD_END)
    held_steps = [step for step in stages if step['end_t'] <= HOLD_END]
    initial_body = held_steps[0]['body_ids']
    no_new_lens = not any(event['t'] <= HOLD_END for event in arm['new_lens_events'])
    same_body = len(initial_body) == 1 and all(step['body_ids'] == initial_body for step in held_steps)
    no_free_water = all(0. <= step['free_water_pl'] <= PLATEAU_TOL for step in held_steps)
    body_plateau = all(abs(step['body_water_pl'] - initial_water) <= PLATEAU_TOL for step in held_steps)
    passes_hold = drift <= PLATEAU_TOL and no_new_lens and same_body and no_free_water and body_plateau
    if held and passes_hold != arm['hold_qualified']:
        raise ValueError('The independently recomputed volume hold disagrees with the runner')
    plateau = dict(start_pl=initial_water, volume_at_hold_end_pl=hold_row['water_pl'],
                   maximum_change_pl=drift, passes=(passes_hold if held else drift > PLATEAU_TOL),
                   same_cavity=same_body, no_new_lens=no_new_lens,
                   resumed=rows[-1]['water_pl'] - hold_row['water_pl'] > PLATEAU_TOL)
    measurements = {cell: dict(first_exterior=first_exterior(events, cell),
                               first_exterior_during_hold_interval=first_exterior(hold_events, cell),
                               first_above_point_one_um2=first_exterior(events, cell, .1),
                               first_above_one_um2=first_exterior(events, cell, 1.),
                               area_at_hold_boundary_um2=hold_row['exterior_area_um2'][hold_row['addresses'].index(cell)],
                               area_at_end_um2=rows[-1]['exterior_area_um2'][rows[-1]['addresses'].index(cell)])
                    for cell in TARGETS}
    lineage = {}
    start_mask = [flag == '1' for flag in rows[0]['inner']]
    for name in COHORTS:
        states = [event['cohort_counts'][name] for event in events]
        during_hold = [event['cohort_counts'][name] for event in hold_events]
        at_start = summarize_state(lineage_state(rows[0]['addresses'], start_mask, cohorts[name]))
        kept = set(at_start['covered_roots'])
        lineage[name] = dict(at_checkpoint=at_start, at_hold_boundary=during_hold[-1], at_end=states[-1],
                             always_covered_through_hold=sorted(kept.intersection(*(set(s['covered_roots']) for s in during_hold))),
                             always_covered=sorted(kept.intersection(*(set(s['covered_roots']) for s in states))))
    return dict(quality=arm_quality(arm), plateau=plateau, daughters=measurements, cohorts=lineage,
                guard_nudges=[step['t'] for step in stages if step['guard_nudges']],
                cutoff_raw=WALL_CUTOFF, minimum_observed_cavity_pl=min(row['water_pl'] for row in rows))


def recount(path, dt, reference=REFERENCE, checkpoints=CHECKPOINTS):
    data = json.loads(path.read_text())
    if ((data['seed'], data['dt'], data['hold_start'], data['hold_end'], data['endpoint']) !=
            (HISTORY, dt, START, HOLD_END, END) or set(data['arms']) != set(ARMS)):
        raise ValueError('The four branch settings differ from the planned factorial')
    archive = source_audit(HISTORY, dt, data['checkpoint_sha256'], reference, checkpoints)
    arms = data['arms']
    start = arms['native_fill']['rows'][0]
    if any(arms[name]['rows'][0] != start or arms[name]['cohorts'] != arms['native_fill']['cohorts'] for name in ARMS):
        raise ValueError('The branches do not share the same wet checkpoint or lineage cohorts')
    runs = {name: arm_summary(arms[name], dt, name.endswith('hold')) for name in ARMS}
    fill_audits = {}
    matched_split = {}
    for mode in ('native', 'local'):
        fill, hold = f'{mode}_fill', f'{mode}_hold'
        a, b = arms[fill]['cuts'][0], arms[hold]['cuts'][0]
        matched_split[mode] = a['addresses'] == b['addresses'] and a['outer'] == b['outer']
        fill_audits[fill] = compare_reference(arms[fill]['rows'], arms[fill]['cuts'], archive[mode])
        if fill_audits[fill]['passes'] != data['fill_audits'][fill]['passes']:
            raise ValueError('The independently recomputed fill audit disagrees with the runner')
    qualified = (all(item['passes'] for item in fill_audits.values()) and all(matched_split.values())
                 and all(run['quality']['solver'] and run['quality']['sampled_containment']
                         and run['plateau']['passes'] and run['plateau']['resumed'] for run in runs.values()))
    return dict(seed=HISTORY, dt=dt, qualified=qualified, shared_first_refit=matched_split,
                fill_audits=fill_audits, arms=runs)


def score(directory, reference=REFERENCE, checkpoints=CHECKPOINTS):
    return [recount(directory / f'{HISTORY}-{dt:g}.json', dt, reference, checkpoints) for dt in TIMESTEPS]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runs-dir', type=Path, default=OUT)
    parser.add_argument('--reference-dir', type=Path, default=REFERENCE)
    parser.add_argument('--checkpoint-dir', type=Path, default=CHECKPOINTS)
    args = parser.parse_args()
    print(json.dumps(score(args.runs_dir, args.reference_dir, args.checkpoint_dir), indent=2, allow_nan=False))
