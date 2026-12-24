"""Compare full-filling retention after growth or relaxation subcycling."""

from itertools import product
from math import isclose, isfinite

from benchmarks.early_clock_lineage_score import (
    PUMP_ONSET, TIME_TOL, _position, _prefix_match, _trajectory,
)


SEEDS = (1313, 1314)
ARMS = ('growth2', 'relax2')
DT = .125
END = 27.
TARGETS_PL = (205., 270., 400., 450.)
PRIMARY_PL = 450.
REQUIRED_CELLS = {205.: 64, PRIMARY_PL: 128}
VOLUME_TOL_PL = 3.6
PERSISTENCE = 1.


def _trace(record):
    if not isclose(record['dt'], DT, rel_tol=0., abs_tol=TIME_TOL):
        raise ValueError(f'Expected outer timestep {DT}')
    rows = record['history']
    for tick, row in enumerate(rows, 1):
        bits = row['inner']
        if (not isclose(row['t'], tick * DT, rel_tol=0., abs_tol=TIME_TOL) or
                not isfinite(row['water_pl']) or row['water_pl'] < -TIME_TOL or
                not isinstance(bits, str) or set(bits) - {'0', '1'} or len(bits) != len(row['addresses'])):
            raise ValueError(f'Invalid dense lineage trace at t={row["t"]}')
    if not rows or rows[-1]['t'] != record['reached']:
        raise ValueError('Saved trace and reported finishing time disagree')
    return rows


def _status(record, rows):
    last_t = rows[-1]['t']
    saved_cross = max(row['crossing'] for row in rows)
    strict = record.get('strict_lens_containment')
    return dict(reached=last_t, finished=last_t == END, end_cells=len(rows[-1]['addresses']),
                clean_solver=record['clean_solver'],
                saved_enclosure=bool(record['enclosed'] and saved_cross == 0),
                saved_max_crossing=saved_cross, max_crossing=record.get('max_crossing'),
                surface_area_max=record.get('surface_area_max'),
                strict_lens_containment=strict, hydraulic_crossings=record.get('hydraulic_crossings'),
                reference_gate=record.get('reference_gate'),
                error=record.get('error'))


def _cavity_volume(row):
    """Largest liquid region. This equals total liquid once the cavity has coalesced."""
    share = row['share']
    if not isfinite(share) or not -TIME_TOL <= share <= 1. + TIME_TOL:
        raise ValueError('Invalid cavity volume fraction')
    return row['water_pl'] * min(1., max(0., share))


def _sample(rows, trajectory, index, persistence):
    row = rows[index]
    current = trajectory[index]
    before = current['t'] - persistence
    after = current['t'] + persistence
    first = next((i for i in range(index, -1, -1) if rows[i]['t'] <= before + TIME_TOL), None)
    last = next((i for i in range(index, len(rows)) if rows[i]['t'] >= after - TIME_TOL), None)
    covered = set(current['all_inside'])

    def throughout(start, stop):
        return sorted(covered.intersection(*(x['all_inside'] for x in trajectory[start:stop + 1])))

    inside = sum(len(x['inside']) for x in current['lineages'].values())
    total = sum(len(x['descendants']) for x in current['lineages'].values())
    return dict(t=row['t'], cells=len(row['addresses']), water_pl=row['water_pl'], share=row.get('share'),
                cavity_volume_pl=_cavity_volume(row),
                root_count=len(current['lineages']), fully_covered=sorted(covered),
                any_inside=sorted(current['any_inside']), descendants_inside=inside, descendants_total=total,
                recruited_inside=current['inner_cells'] - inside, crossing=row['crossing'],
                sustained_exits=current['sustained_exits'], continuously_covered_since_anchor=current['continuously_inside'],
                covered_through_previous_window=throughout(first, index) if first is not None else None,
                covered_through_next_window=throughout(index, last) if last is not None else None,
                previous_window_start_t=rows[first]['t'] if first is not None else None,
                next_window_end_t=rows[last]['t'] if last is not None else None)


def _contrast(candidate, control):
    def count_delta(key):
        if candidate[key] is None or control[key] is None:
            return None
        return len(candidate[key]) - len(control[key])

    a, b = set(candidate['fully_covered']), set(control['fully_covered'])
    return dict(fully_covered_delta=len(a) - len(b), candidate_only_covered=sorted(a - b),
                control_only_covered=sorted(b - a), any_inside_delta=count_delta('any_inside'),
                descendants_inside_delta=candidate['descendants_inside'] - control['descendants_inside'],
                descendants_total_delta=candidate['descendants_total'] - control['descendants_total'],
                covered_through_previous_window_delta=count_delta('covered_through_previous_window'),
                covered_through_next_window_delta=count_delta('covered_through_next_window'))


def _pair(rows, trajectories, target, persistence):
    brackets = {}
    for name, trace in rows.items():
        crossing = next((i for i, row in enumerate(trace) if _cavity_volume(row) >= target), None)
        brackets[name] = () if crossing is None else trace[max(0, crossing-1):crossing+1]
    candidates = {name: tuple(r for r in (bracket or ()) if r is not None) for name, bracket in brackets.items()}
    required_cells = REQUIRED_CELLS.get(target)
    report = dict(target_pl=target, tolerance_pl=VOLUME_TOL_PL, required_cells=required_cells, matched=False,
                  brackets={name: [dict(t=r['t'], cells=len(r['addresses']), water_pl=r['water_pl'],
                                         cavity_volume_pl=_cavity_volume(r))
                                   for r in bracket] for name, bracket in candidates.items()})
    if not all(candidates.values()):
        return dict(report, reason='target_not_reached')
    same_population = [(a, b) for a, b in product(*candidates.values())
                       if set(a['addresses']) == set(b['addresses'])]
    if not same_population:
        return dict(report, reason='no_same_population_bracket')
    if required_cells is not None:
        same_population = [(a, b) for a, b in same_population if len(a['addresses']) == required_cells]
        if not same_population:
            return dict(report, reason='required_population_not_bracketed')
    limit = VOLUME_TOL_PL + TIME_TOL
    eligible = [(a, b) for a, b in same_population if
                max(abs(_cavity_volume(a) - target), abs(_cavity_volume(b) - target),
                    abs(_cavity_volume(a) - _cavity_volume(b))) <= limit]
    if not eligible:
        return dict(report, reason='volume_gap_exceeds_tolerance')

    def deviation(pair):
        a, b = pair
        v1, v2 = _cavity_volume(a), _cavity_volume(b)
        d1, d2 = abs(v1 - target), abs(v2 - target)
        return max(d1, d2), d1 + d2, abs(v1 - v2), a['t'], b['t']

    selected = min(eligible, key=deviation)
    samples = {name: _sample(trace, trajectories[name], trace.index(row), persistence)
               for (name, trace), row in zip(rows.items(), selected, strict=True)}
    candidate, control = samples['candidate'], samples['control']
    same_roster_bracket = all(all(set(row['addresses']) == set(picked['addresses']) for row in candidates[name])
                              for name, picked in zip(rows, selected, strict=True))
    brackets_coverage = None
    if same_roster_bracket:
        brackets_coverage = {}
        for name, trace in rows.items():
            local = [_sample(trace, trajectories[name], trace.index(row), persistence) for row in candidates[name]]
            brackets_coverage[name] = [
                dict(t=x['t'], cavity_volume_pl=x['cavity_volume_pl'], fully_covered=len(x['fully_covered']),
                     any_inside=len(x['any_inside']), descendants_inside=x['descendants_inside']) for x in local
            ]
    return dict(report, matched=True, samples=samples,
                volume_gap_pl=abs(candidate['cavity_volume_pl'] - control['cavity_volume_pl']),
                time_gap=candidate['t'] - control['t'],
                contrast=_contrast(candidate, control), same_roster_bracket=same_roster_bracket,
                brackets_coverage=brackets_coverage)


def compare(candidate, control, *, persistence=PERSISTENCE):
    """Pair nearest volume brackets at identical populations in one history."""
    if not isfinite(persistence) or persistence <= 0.:
        raise ValueError('Persistence must be finite and positive')
    seed = candidate['seed']
    if seed not in SEEDS or control['seed'] != seed or candidate['arm'] not in ARMS or control['arm'] != 'full':
        raise ValueError('Expected growth2/relax2 and archived full filling of the same registered history')
    raw = {name: _trace(record) for name, record in (('candidate', candidate), ('control', control))}
    status = {name: _status(record, raw[name]) for name, record in (('candidate', candidate), ('control', control))}
    anchor = next((r for r in raw['control'] if len(r['addresses']) == 32), None)
    if (anchor is None or anchor['t'] != PUMP_ONSET or abs(anchor['water_pl']) > TIME_TOL or
            any(len(a) != 5 for a in anchor['addresses'])):
        raise ValueError('The reference lacks a dry 32-cell anchor at pump onset')
    roots = _position(anchor)
    own = sorted(a for a, inside in roots.items() if inside)
    if not own:
        raise ValueError('The reference has no original inner lineage')
    prefix_match = _prefix_match(raw['control'], raw['candidate'], anchor['t'])
    result = dict(seed=seed, arm=candidate['arm'], dt=DT, status=status, anchor_t=anchor['t'],
                  registered_tolerance_pl=VOLUME_TOL_PL, primary_target_pl=PRIMARY_PL,
                  original_inner=own, dry_prefix_match=prefix_match, persistence=persistence,
                  comparisons={}, primary=None, matched_endpoint=None,
                  qualified_saved_trace=False, qualified_strict_containment=False)
    if not prefix_match:
        return dict(result, reason='dry_prefix_mismatch')
    rows = {name: [r for r in trace if r['t'] >= anchor['t']] for name, trace in raw.items()}
    trajectories = {name: _trajectory(trace, sorted(roots), own, persistence) for name, trace in rows.items()}
    matches = {f'{target:g}': _pair(rows, trajectories, target, persistence) for target in TARGETS_PL}
    primary = matches[f'{PRIMARY_PL:g}']
    gate = status['candidate']['reference_gate']
    saved_ok = bool(primary['matched'] and gate and gate['same_division_schedule'] and gate['same_dry_prefix']
                    and all(s['finished'] and s['end_cells'] == 128 and s['clean_solver']
                            and s['saved_enclosure'] and not s['error'] for s in status.values()))
    strict_ok = bool(saved_ok and all(s['strict_lens_containment'] is True for s in status.values()))
    end_t = min(trace[-1]['t'] for trace in rows.values())
    indices = {name: next(i for i, r in enumerate(trace) if r['t'] == end_t) for name, trace in rows.items()}
    end = {name: _sample(trace, trajectories[name], indices[name], persistence) for name, trace in rows.items()}
    end['same_population'] = (set(rows['candidate'][indices['candidate']]['addresses']) ==
                              set(rows['control'][indices['control']]['addresses']))
    end['contrast'] = _contrast(end['candidate'], end['control']) if end['same_population'] else None
    return dict(result, comparisons=matches, primary=primary, matched_endpoint=end,
                qualified_saved_trace=saved_ok, qualified_strict_containment=strict_ok)


def summarize(comparisons):
    """Pool counts for the registered pairs, keeping strict lens results identifiable."""
    reports = {}
    for arm in ARMS:
        pairs = [p for p in comparisons if p['arm'] == arm]
        if len({p['seed'] for p in pairs}) != len(pairs):
            raise ValueError(f'Duplicate history for {arm}')
        reports[arm] = {'available_seeds': sorted(p['seed'] for p in pairs)}
        for label, qualification in (('saved_trace', 'qualified_saved_trace'),
                                     ('strict_containment', 'qualified_strict_containment')):
            qualified = [p for p in pairs if p[qualification]]
            counts = {}
            for role in ('candidate', 'control'):
                samples = [p['primary']['samples'][role] for p in qualified]
                counts[role] = dict(root_count=sum(s['root_count'] for s in samples),
                                    fully_covered=sum(len(s['fully_covered']) for s in samples),
                                    any_inside=sum(len(s['any_inside']) for s in samples),
                                    descendants_inside=sum(s['descendants_inside'] for s in samples),
                                    descendants_total=sum(s['descendants_total'] for s in samples))
            reports[arm][label] = dict(seeds=sorted(p['seed'] for p in qualified), counts=counts,
                                       contrasts_by_seed={p['seed']: p['primary']['contrast'] for p in qualified})
    return reports


def assess(folder):
    """Load all four runs and carry forward the audited control containment flags."""
    from hashlib import sha256
    import json

    from benchmarks import inner_surface_stage_replay as stage
    from benchmarks.inner_retention_growth_relax import reference_path

    pairs = []
    for seed in SEEDS:
        raw = reference_path(seed).read_bytes()
        control = json.loads(raw)
        previous = json.loads((stage.OUT / f'{seed}-{DT:g}-full.json').read_text())
        if (previous['archived_sha256'] != sha256(raw).hexdigest() or
                not previous['audit']['match'] or not previous['clean_solver']):
            raise ValueError(f'The stricter crossing audit cannot be assigned to control {seed}')
        control.update(strict_lens_containment=previous['enclosed'], max_crossing=previous['max_crossing'])
        for arm in ARMS:
            candidate = json.loads((folder / f'{seed}-{DT:g}-{arm}.json').read_text())
            pairs.append(compare(candidate, control))
    return dict(pairs=pairs, pooled=summarize(pairs))


if __name__ == '__main__':
    import argparse
    from pathlib import Path

    from benchmarks.inner_expulsion_pilot import write

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('folder', type=Path)
    folder = parser.parse_args().folder
    write(folder / 'summary.json', assess(folder))
