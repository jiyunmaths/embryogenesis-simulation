"""Recount full-filling ICM retention from engulfment study records and their controls."""

import argparse
import json
from math import isclose, isfinite
from pathlib import Path
from statistics import mean

from benchmarks.early_clock_guidance_lineage_timing import ancestry_step
from benchmarks.early_clock_lineage_score import TIME_TOL, _position, _trajectory


BENCH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
STUDY = BENCH / 'engulfment-threshold-v1'
CONTROL = BENCH / 'early-clock-division-v1'
ARMS = ('k10', 'k15', 'lock', 'lock_k10', 'lock_k15')
SEEDS = tuple(range(1311, 1316))


def load_record(path):
    return json.loads(path.read_text())


def adapt_lineage_full(record, *, activation=9.125):
    """Read the dense full-filling controls from early-clock-lineage-v1 without inventing ICM flags."""
    if record.get('arm') != 'full':
        raise ValueError('The lineage archive is not the full-filling arm')
    history = record['history']
    return dict(record, schema='lineage_full', job=dict(arm='full', clock='early', seed=record['seed']),
                step=record['dt'], rate=1., activate=activation, hold=None, shell=[],
                history=[dict(row, cells=len(row['addresses']), inner=sum(_position(row).values())) for row in history],
                layer_steps=[dict(t=row['t'], addresses=row['addresses'], inner=row['inner'], cls=None)
                             for row in history], layer_cells=history,
                cavity=[dict(row['cavity'], t=row['t']) for row in history if row['cavity'] is not None],
                has_crossing=any(row['crossing'] for row in history))


def status(record):
    ledger = record.get('ledger') or {}
    if all(k in ledger for k in ('influx', 'efflux', 'residual_abs')):
        limit = 1e-5 * (ledger['influx'] - ledger['efflux']) + 1e-9
        ledger_pass = 0 <= ledger['residual_abs'] <= limit
    else:
        ledger_pass = False
    finished = (bool(record.get('history')) and not record.get('error')
                and record.get('reached') == record.get('planned_end')
                and record['history'][-1]['t'] == record.get('reached'))
    shell_steps = record.get('water_steps', 0)
    if record.get('schema') == 'lineage_full':
        saved_trace_pass = bool(record.get('clean_solver'))
        enclosed = bool(record.get('enclosed')) and not record['has_crossing']
    else:
        saved_trace_pass = record.get('layer_aligned') and 0 < shell_steps == len(record.get('shell', ()))
        enclosed = True
    technical_pass = (finished and not record.get('status') and ledger_pass
                      and saved_trace_pass and record.get('envelope_vol_error', float('inf')) < 1e-9)
    surface_max = record.get('surface_area_max')
    return dict(finished=finished, technical_pass=bool(technical_pass),
                enclosure_pass=finished and enclosed and surface_max == 0.,
                solver_status=record.get('status'), run_error=record.get('error'), surface_area_max=surface_max,
                ledger_residual_abs=ledger.get('residual_abs'), envelope_vol_error=record.get('envelope_vol_error'),
                rejected_steps=record.get('rejected_steps'), step=record.get('step'), rate=record.get('rate'),
                k=record.get('k'), lock=record.get('lock'), activation=record.get('activate'),
                reached=record.get('reached'), planned_end=record.get('planned_end'))


def read_position_trace(record):
    cavity = {r['t']: r for r in record['cavity']}
    shell = {r['t']: r for r in record['shell']}
    markers = {r['t']: r for r in record['layer_cells']}
    rows = []
    previous = None
    for water, cell in zip(record['history'], record['layer_steps'], strict=True):
        t = water['t']
        position = _position(cell)
        cls = cell['cls']
        if (cell['t'] != t or len(position) != water['cells'] or sum(position.values()) != water['inner']
                or set(cell['inner']) - {'0', '1'} or (cls is not None and (
                    len(cls) != len(position) or set(cls) - {'T', 'I', 'U'})) or (rows and t <= rows[-1]['t'])):
            raise ValueError(f'Position, class and water traces disagree at t={t}')
        if previous is not None:
            ancestry_step(previous, position)
        mark = markers.get(t)
        if mark is not None and (mark['addresses'] != cell['addresses'] or _position(mark) != position):
            raise ValueError(f'Marker and position traces disagree at t={t}')
        rows.append(dict(cell, water_pl=water['water_pl'], share=water['share'], cavity=cavity.get(t),
                         shell=shell.get(t), labels=mark['labels'] if mark is not None else None))
        previous = position
    anchor = next((i for i, r in enumerate(rows) if len(r['addresses']) == 32), None)
    if (anchor is None or any(len(a) != 5 for a in rows[anchor]['addresses'])
            or rows[anchor]['t'] > record['activate'] + TIME_TOL or rows[anchor]['water_pl'] > TIME_TOL):
        raise ValueError('The run has no dry 32-cell anchor before filling')
    roots = _position(rows[anchor])
    return rows[anchor:], roots


def cohort_sample(series, index, cohort, persistence):
    current = series[index]
    start = current['t'] - persistence
    recent = None
    if start >= series[0]['t'] - TIME_TOL:
        # Include the last observation at or before the start of the window.
        first = next(i for i in range(index, -1, -1) if series[i]['t'] <= start + TIME_TOL)
        recent = sorted(cohort.intersection(*(row['all_inside'] for row in series[first:index + 1])))
    lineages = current['lineages']
    return dict(roots=sorted(cohort), root_count=len(cohort),
                fully_inside=sorted(cohort.intersection(current['all_inside'])),
                any_inside=sorted(cohort.intersection(current['any_inside'])),
                continuously_inside=sorted(cohort.intersection(current['continuously_inside'])),
                inside_for_last_window=recent,
                descendants_inside=sum(len(lineages[root]['inside']) for root in cohort),
                descendants_total=sum(len(lineages[root]['descendants']) for root in cohort),
                mean_descendant_coverage=mean(lineages[root]['fraction'] for root in cohort) if cohort else None,
                sustained_exits={root: current['sustained_exits'][root] for root in sorted(cohort)
                                 if root in current['sustained_exits']})


def sample(rows, series, index, cohorts, persistence):
    if index is None:
        return None
    current = series[index]
    row = rows[index]
    recruited = sorted(set(current['inner_members']) - {descendant for root in cohorts['own']
                                                       for descendant in current['lineages'][root]['descendants']})
    shell = row['shell'] or {}
    cavity = current['cavity'] or {}
    shell_pressure = shell.get('pressure_pa')
    if shell_pressure is not None:
        pressure, pressure_water, pressure_stage = shell_pressure, shell['water_pl'], 'pre_step_shell'
    elif cavity.get('pressure_pa') is not None:
        pressure, pressure_water, pressure_stage = cavity['pressure_pa'], current['water_pl'], 'post_step_cavity'
    else:
        pressure, pressure_water, pressure_stage = None, None, None
    icm_class = ({a for a, cls in zip(row['addresses'], row['cls'], strict=True) if cls == 'I'}
                 if row['cls'] is not None else None)
    icm_high = None
    if icm_class is not None and row['labels'] is not None:
        by_label = dict(zip(row['addresses'], row['labels'], strict=True))
        icm_high = {name: sum(by_label[a] == label for a in icm_class)
                    for name, label in (('NANOG_high', 1), ('GATA6_high', -1), ('unresolved', 0))}
    return dict(t=current['t'], cells=current['cells'], water_pl=current['water_pl'], inner_cells=current['inner_cells'],
                cavity_share=current['share'], cavity_bodies=cavity.get('bodies'), cavity_depth=cavity.get('depth'),
                near_um=cavity.get('near_um'), far_um=cavity.get('far_um'),
                pressure_pa=pressure, pressure_sample_water_pl=pressure_water, pressure_sample_stage=pressure_stage,
                icm_class_cells=len(icm_class) if icm_class is not None else None, icm_class_markers=icm_high,
                icm_class_exposed=len(icm_class.difference(current['inner_members'])) if icm_class is not None else None,
                icm_side_cos=shell.get('icm_side_cos'), icm_lining_share=shell.get('icm_lining_share'),
                recruited_inside=recruited, recruited_inside_count=len(recruited),
                cohorts={name: cohort_sample(series, index, cohort, persistence) for name, cohort in cohorts.items()},
                root_inside_counts={root: len(data['inside']) for root, data in current['lineages'].items()})


def prepare(record, persistence):
    rows, roots = read_position_trace(record)
    series = _trajectory(rows, sorted(roots), sorted(roots), persistence)
    own = {root for root, inside in roots.items() if inside}
    return rows, roots, series, own


def describe(record, data, control_own, shared, volume_targets, persistence, common_end):
    rows, roots, series, own = data
    cohorts = dict(own=own, common=shared, control_origin=control_own)
    stages = dict(anchor=0, first_64=next((i for i, row in enumerate(series) if row['cells'] == 64), None),
                  first_128=next((i for i, row in enumerate(series) if row['cells'] == 128), None), end=len(series) - 1,
                  common_end=next((i for i, row in enumerate(series) if abs(row['t'] - common_end) <= TIME_TOL), None))
    volumes = {f'{target:g}': next((i for i, r in enumerate(series) if r['water_pl'] >= target), None)
               for target in volume_targets}
    result = dict(job=record['job'], status=status(record), dry_32_roots=sorted(roots),
                  dry_32_inner=sorted(own), stages={}, volume_samples={})
    for name, index in stages.items():
        result['stages'][name] = sample(rows, series, index, cohorts, persistence)
    for name, index in volumes.items():
        selected = sample(rows, series, index, cohorts, persistence)
        if selected is not None:
            selected['crossing_step_pl'] = series[index]['water_pl'] - series[index - 1]['water_pl'] if index else None
        result['volume_samples'][name] = selected
    return result


def compare(candidate, control, *, volume_targets=(270., 420., 450.), persistence=1.):
    """Pair one seed's candidate and full-rate control, preserving their distinct pre-fill cohorts."""
    if not isfinite(persistence) or persistence <= 0 or any(not isfinite(v) or v <= 0 for v in volume_targets):
        raise ValueError('Volume targets and the persistence window must be finite and positive')
    if candidate['job']['seed'] != control['job']['seed']:
        raise ValueError('Candidate and control seeds differ')
    if any(r.get('rate') != 1. or r.get('hold') is not None for r in (candidate, control)):
        raise ValueError('Full-rate filling without a hold is required for both arms')
    if not isclose(candidate['step'], control['step'], rel_tol=0, abs_tol=TIME_TOL):
        raise ValueError('Use a control at the same timestep as the candidate')
    c = prepare(candidate, persistence)
    b = prepare(control, persistence)
    if c[1].keys() != b[1].keys():
        raise ValueError('Candidate and control 32-cell founder addresses differ')
    shared = c[3] & b[3]
    candidate_end, control_end = c[2][-1]['t'], b[2][-1]['t']
    common_end = min(candidate_end, control_end)
    candidate_out = describe(candidate, c, b[3], shared, volume_targets, persistence, common_end)
    control_out = describe(control, b, b[3], shared, volume_targets, persistence, common_end)
    matches = {}
    for key, candidate_sample in candidate_out['volume_samples'].items():
        control_sample = control_out['volume_samples'][key]
        if candidate_sample is None or control_sample is None:
            matches[key] = dict(both_reached=False, candidate_reached=candidate_sample is not None,
                                control_reached=control_sample is not None)
            continue
        gap = abs(candidate_sample['water_pl'] - control_sample['water_pl'])
        step = max(candidate_sample['crossing_step_pl'] or 0., control_sample['crossing_step_pl'] or 0.)
        matches[key] = dict(both_reached=True, volume_gap_pl=gap, within_one_local_step=gap <= step + TIME_TOL,
                            time_gap=abs(candidate_sample['t'] - control_sample['t']),
                            same_cell_count=candidate_sample['cells'] == control_sample['cells'])
    ce, be = candidate_out['stages']['common_end'], control_out['stages']['common_end']
    ratio = ce['water_pl'] / be['water_pl'] if ce and be and be['water_pl'] > 0. else None
    same_end = abs(candidate_end - control_end) <= TIME_TOL
    return dict(seed=candidate['job']['seed'], arm=candidate['job']['arm'], persistence=persistence,
                candidate_only_originals=sorted(c[3] - shared), control_only_originals=sorted(b[3] - shared),
                common_originals=sorted(shared), same_individual_endpoint=same_end, common_end_t=common_end if ce and be else None,
                end_water_ratio=ratio if same_end else None, common_end_water_ratio=ratio,
                volume_matches=matches, candidate=candidate_out, control=control_out)


def raw_path(directory, arm, seed):
    runs = directory / 'runs' if (directory / 'runs').is_dir() else directory
    return runs / f'{arm}-early-{seed}.json'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--study-dir', '--candidate-dir', type=Path, default=STUDY)
    parser.add_argument('--control-dir', type=Path, default=CONTROL)
    parser.add_argument('--control-arm', default='early128')
    parser.add_argument('--control-lineage-dir', type=Path, help='read {seed}-{step}-full.json controls from this archive')
    parser.add_argument('--arm', action='append')
    parser.add_argument('--seed', action='append', type=int)
    parser.add_argument('--volume', action='append', type=float)
    parser.add_argument('--persistence', type=float, default=1.)
    args = parser.parse_args()
    volumes = args.volume or (270., 420., 450.)
    comparisons, missing, invalid = [], [], []
    for arm in dict.fromkeys(args.arm or ARMS):
        for seed in dict.fromkeys(args.seed or SEEDS):
            files = dict(candidate=raw_path(args.study_dir, arm, seed),
                         control=raw_path(args.control_dir, args.control_arm, seed))
            try:
                if args.control_lineage_dir and files['candidate'].is_file():
                    step = load_record(files['candidate'])['step']
                    files['control'] = args.control_lineage_dir / f'{seed}-{step:g}-full.json'
            except (ValueError, KeyError, TypeError, OSError) as err:
                invalid.append(dict(arm=arm, seed=seed, error=str(err), file=str(files['candidate'])))
                continue
            absent = {role: str(path) for role, path in files.items() if not path.is_file()}
            if absent:
                missing.append(dict(arm=arm, seed=seed, files=absent))
                continue
            try:
                pair = {role: load_record(path) for role, path in files.items()}
                if args.control_lineage_dir:
                    pair['control'] = adapt_lineage_full(pair['control'])
                comparisons.append(compare(**pair, volume_targets=volumes, persistence=args.persistence))
            except (ValueError, KeyError, TypeError, OSError) as err:
                invalid.append(dict(arm=arm, seed=seed, error=str(err),
                                    files={role: str(path) for role, path in files.items()}))
    print(json.dumps(dict(volume_targets_pl=volumes, persistence=args.persistence, pairs=comparisons,
                          missing=missing, invalid=invalid), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
