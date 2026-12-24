"""Attribute observed exterior-face gains within a saved mechanical time step."""

from math import isclose, isfinite


PHASES = (
    'baseline', 'after_cleavage', 'after_cleavage_regraph', 'before_growth',
    'after_growth_refit', 'after_cavity_guard', 'after_relaxation', 'end_of_step',
)
METRICS = ('outer_area_um2', 'body_contact_area_um2', 'outer_thickness_um')
TIME_TOL = 1.e-9


def _snapshot(row):
    addresses = row['addresses']
    unique = set(addresses)
    if not addresses or len(unique) != len(addresses) or any(set(a) - {'0', '1'} for a in addresses):
        raise ValueError('A stage has invalid binary cell addresses')
    if any(a[:n] in unique for a in addresses for n in range(len(a))):
        raise ValueError('A stage lists a mother and her descendant together')
    columns = [row.get(key) for key in METRICS]
    values = zip(row['inside'], *(x if x is not None else [None] * len(addresses) for x in columns), strict=True)
    cells = {}
    for a, (inside, *metrics) in zip(addresses, values, strict=True):
        if inside not in (True, False) or any(x is not None and not isfinite(x) for x in metrics):
            raise ValueError(f'Invalid stage data for cell {a}')
        cells[a] = dict(inside=bool(inside), **dict(zip(METRICS, metrics, strict=True)))
    water = row['water_pl']
    if not isfinite(water) or water < -TIME_TOL:
        raise ValueError('A stage has invalid water volume')
    return cells, water


def _predecessors(before, after):
    """Map each address to its closest earlier ancestor and check complete replacement."""
    result = {}
    branches = {a: [] for a in before}
    for address in after:
        ancestor = next((address[:n] for n in range(len(address), -1, -1) if address[:n] in before), None)
        if ancestor is None:
            raise ValueError(f'{address} has no ancestor in the preceding observation')
        result[address] = ancestor
        branches[ancestor].append(address)
    for ancestor, leaves in branches.items():
        depth = max(map(len, leaves), default=len(ancestor))
        if sum(1 << (depth - len(leaf)) for leaf in leaves) != 1 << (depth - len(ancestor)):
            raise ValueError(f'Incomplete descendant set for {ancestor}')
    return result


def _family_coverage(cells, roots):
    coverage = {a: [0, 0] for a in roots}
    for address, cell in cells.items():
        if address[:5] in coverage:
            count = coverage[address[:5]]
            count[0] += int(cell['inside'])
            count[1] += 1
    if any(total == 0 for _, total in coverage.values()):
        raise ValueError('An original inner lineage disappeared')
    return coverage


def _milestone(t, cells, water, coverage, exposures=None):
    covered = sorted(a for a, (inner, total) in coverage.items() if inner == total)
    any_inner = sorted(a for a, (inner, _) in coverage.items() if inner)
    inside = sum(cell['inside'] for cell in cells.values())
    original_inside = sum(inner for inner, _ in coverage.values())
    return dict(t=t, water_pl=water, n_cells=len(cells), n_inside=inside, original_inside=original_inside,
                original_descendants=sum(total for _, total in coverage.values()),
                outside_origin_inside=inside-original_inside, fully_covered=covered, any_inner=any_inner,
                exposed_branch_onsets=dict(exposures or {}))


def _gain(previous_phase, phase, previous_water, water, address, ancestor, before, after):
    return dict(address=address, ancestor=ancestor, predecessor_phase=previous_phase, phase=phase,
                previous_water_pl=previous_water, water_pl=water,
                before=before[ancestor], after=after[address])


def _step(frame, baseline, roots, tallies, exposures):
    """Track each branch's first gain and the exposure episodes visible within one step."""
    cells, water = baseline
    coverage = _family_coverage(cells, roots)
    first_gains, branch_events, unresolved = {}, {}, {}
    previous_phase = 'previous_end'
    growth = frame['stages'].get('before_growth', {})
    for phase in PHASES:
        if phase not in frame['stages']:
            continue
        next_cells, next_water = _snapshot(frame['stages'][phase])
        predecessors = _predecessors(cells, next_cells)
        if cells.keys() != next_cells.keys() and phase != 'after_cleavage':
            raise ValueError(f'Cell addresses change outside the cleavage stage at t={frame["t"]}, {phase}')
        next_coverage = _family_coverage(next_cells, roots)
        losses, next_branch_events, next_exposures = {}, {}, {}
        for a, ancestor in predecessors.items():
            if a[:5] not in roots:
                continue
            was_inside, is_inside = cells[ancestor]['inside'], next_cells[a]['inside']
            tracked = branch_events.get(ancestor)
            if was_inside and not is_inside:
                event = _gain(previous_phase, phase, water, next_water, a, ancestor, cells, next_cells)
                event['target_water_pl'] = growth.get('target_water_pl')
                next_exposures[a] = dict(phase=phase, cell_at_onset=a, ancestor_at_onset=ancestor,
                                         t=frame['t'], end_t=frame['end_t'], water_pl=next_water)
                losses.setdefault(a[:5], []).append(event)
                tallies[phase]['gain_transitions'] += 1
                if tracked is None:
                    first_gains[a] = event
                    tracked = (a, False)
            elif not was_inside and is_inside and tracked is not None:
                tracked = (tracked[0], True)
            elif not is_inside:
                next_exposures[a] = exposures[ancestor]
            if tracked is not None:
                next_branch_events[a] = tracked
        for root, (inner, total) in next_coverage.items():
            if inner == total:
                unresolved.pop(root, None)
            elif coverage[root][0] == coverage[root][1]:
                unresolved[root] = dict(phase=phase, predecessor_phase=previous_phase,
                                        water_pl=next_water, new_exterior=losses[root])
        cells, water, coverage, previous_phase = next_cells, next_water, next_coverage, phase
        branch_events = next_branch_events
        exposures = next_exposures
    for event in first_gains.values():
        event.update(regained_within_step=False, exterior_at_end=False, gain_held_to_end=False)
    for a, (origin, recovered) in branch_events.items():
        event = first_gains[origin]
        event['regained_within_step'] |= recovered
        event['exterior_at_end'] |= not cells[a]['inside']
        event['gain_held_to_end'] |= not cells[a]['inside'] and not recovered
    for event in first_gains.values():
        tally = tallies[event['phase']]
        tally['first_gains'] += 1
        tally['regained_within_step'] += int(event['regained_within_step'])
        tally['exterior_at_end'] += int(event['exterior_at_end'])
        tally['first_gain_held_to_end'] += int(event['gain_held_to_end'])
    return (cells, water), coverage, unresolved, list(first_gains.values()), exposures


def score(frames, *, persistence=1.):
    """Score dry-32 inner families; require persistent loss at consecutive end samples."""
    if not isfinite(persistence) or persistence <= 0.:
        raise ValueError('persistence must be finite and positive')
    previous_t = None
    anchor_index = None
    for i, frame in enumerate(frames):
        start, stop = frame['t'], frame['end_t']
        if not isfinite(start) or not isfinite(stop) or stop <= start or (previous_t is not None and
                not isclose(previous_t, start, rel_tol=0., abs_tol=TIME_TOL)):
            raise ValueError('Frames must have contiguous positive time intervals')
        previous_t = stop
        stages = frame['stages']
        if not stages.keys() <= set(PHASES) or 'end_of_step' not in stages:
            raise ValueError('Unexpected stage name or missing end_of_step')
        end = stages['end_of_step']
        if anchor_index is None and len(end['addresses']) == 32:
            if abs(end['water_pl']) > TIME_TOL or any(len(a) != 5 for a in end['addresses']):
                raise ValueError('The first 32-cell end sample must be dry with its original addresses')
            anchor_index = i
    if anchor_index is None:
        raise ValueError('No 32-cell end sample')

    anchor_frame = frames[anchor_index]
    baseline = _snapshot(anchor_frame['stages']['end_of_step'])
    roots = {a for a, cell in baseline[0].items() if cell['inside']}
    coverage = _family_coverage(baseline[0], roots)
    anchor = _milestone(anchor_frame['end_t'], *baseline, coverage)
    anchor.update(original_ids=sorted(roots), all_ids=sorted(baseline[0]))
    milestones = dict(first64=None, first128=None, endpoint=anchor)
    stage_gains = {k: dict(first_gains=0, regained_within_step=0, exterior_at_end=0,
                           first_gain_held_to_end=0, gain_transitions=0) for k in PHASES}
    sustained_by_phase = dict.fromkeys(PHASES, 0)
    first_sustained_losses, pending = {}, {}
    step_events, exposures = [], {}
    for frame in frames[anchor_index + 1:]:
        baseline, coverage, unresolved, gains, exposures = _step(frame, baseline, roots, stage_gains, exposures)
        time = frame['end_t']
        if gains:
            step_events.append(dict(t=frame['t'], end_t=time, first_gains=gains))
        for a, (inner, total) in coverage.items():
            if a in first_sustained_losses:
                continue
            if inner == total:
                pending.pop(a, None)
            elif a not in pending:
                # Every pending episode begins at a sampled covered -> incomplete transition.
                pending[a] = dict(unresolved[a], step_start_t=frame['t'], first_incomplete_end_t=time)
            elif time - pending[a]['first_incomplete_end_t'] >= persistence - TIME_TOL:
                first_sustained_losses[a] = dict(pending.pop(a), confirmed_end_t=time)
                sustained_by_phase[first_sustained_losses[a]['phase']] += 1
        current = _milestone(time, *baseline, coverage, exposures)
        milestones['endpoint'] = current
        for count, name in ((64, 'first64'), (128, 'first128')):
            if current['n_cells'] == count and milestones[name] is None:
                milestones[name] = current
    return dict(anchor=anchor, milestones=milestones, persistence=persistence, stage_gains=stage_gains,
                sustained_by_phase=sustained_by_phase, first_sustained_losses=first_sustained_losses,
                pending_losses_at_end=pending,
                step_events=step_events)


def compare(full_frames, half_frames, *, persistence=1.):
    """Pair phase attribution with each arm's actual volumes and endpoint coverage."""
    full = score(full_frames, persistence=persistence)
    half = score(half_frames, persistence=persistence)
    a, b = full['anchor'], half['anchor']
    anchor_match = a['all_ids'] == b['all_ids'] and a['original_ids'] == b['original_ids'] and isclose(
        a['t'], b['t'], rel_tol=0., abs_tol=TIME_TOL)
    return dict(anchor_match=anchor_match, shared_original_ids=sorted(set(a['original_ids']) & set(b['original_ids'])),
                full=full, half=half)


def assess(folder, seeds=(1313, 1314)):
    """Score complete matching replays and preserve strict containment failures."""
    import json

    assessments = {}
    for seed in seeds:
        reports = {}
        for arm in ('full', 'half'):
            path = folder / f'{seed}-0.125-{arm}.json'
            record = json.loads(path.read_text())
            if record['reached'] != 27. or not record.get('clean_solver') or not record.get('audit', {}).get('match'):
                raise ValueError(f'Replay has not passed the complete archive audit: {path}')
            reports[arm] = record
        pair = compare(reports['full']['frames'], reports['half']['frames'])
        if not pair['anchor_match']:
            raise ValueError(f'The dry 32-cell anchors disagree for history {seed}')
        anchors = [next(f['stages']['end_of_step'] for f in report['frames'] if f['end_t'] == pair['full']['anchor']['t'])
                   for report in reports.values()]
        pair['dry_anchor_max_outer_area_error_um2'] = max(abs(a - b) for a, b in zip(
            anchors[0]['outer_area_um2'], anchors[1]['outer_area_um2'], strict=True))
        pair['trajectory_audits'] = {arm: report['audit'] for arm, report in reports.items()}
        pair['containment'] = {arm: {'strict_pass': report['enclosed'],
                                     'max_crossing': report['max_crossing'],
                                     'max_body_exterior_area': report['surface_area_max']}
                               for arm, report in reports.items()}
        assessments[str(seed)] = pair
    return assessments


if __name__ == '__main__':
    import argparse
    import json
    from pathlib import Path

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    folder = parser.parse_args().folder
    summary = assess(folder)
    (folder / 'summary.json').write_text(json.dumps(summary, allow_nan=False))
