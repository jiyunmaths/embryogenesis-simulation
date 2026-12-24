"""Score progenitor-repair-v1 from its saved trajectories and matched shams."""
import argparse
import hashlib
import json
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from statistics import median

import numpy as np

from benchmarks.stage_response import progenitor_repair as study
from embryo.reporting import write_json


CLASSES = 'NGCO'
DIRECTION = {'remove_N': 'N', 'remove_G': 'G', 'add_N': 'G', 'add_G': 'N'}
LAUNCH = study.ROOT / 'archive/study-launches/2026-11-22-progenitor-repair'


def digest(path):
    with path.open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def classify(state):
    """Apply the registered dimensionless marker cutoffs to any leading axes."""
    g = state[..., 0] / 2.202
    n = state[..., 1] / 1.856
    label = np.full(g.shape, 'O')
    label[(g >= .25) & (n >= .25)] = 'C'
    label[(g >= .8) & (n <= .1)] = 'G'
    label[(n >= .8) & (g <= .1)] = 'N'
    return label


def n_share(labels):
    counts = Counter(labels)
    committed = counts['N'] + counts['G']
    return Fraction(counts['N'], committed) if committed else None


def composition_gap(labels, reference):
    observed, target = Counter(labels), Counter(reference)
    return sum(abs(Fraction(observed[c], len(labels)) - Fraction(target[c], len(reference)))
               for c in CLASSES) / 2


def recovery(after, end, sham):
    initial, final, target = map(n_share, (after, end, sham))
    values = {'tv_after': composition_gap(after, sham), 'tv_end': composition_gap(end, sham)}
    if None in (initial, final, target):
        return values
    start_gap = abs(initial - target)
    end_gap = abs(final - target)
    return dict(values, start_gap=start_gap, end_gap=end_gap, reduction=start_gap-end_gap,
                crossed=(initial-target)*(final-target) < 0,
                closed=(start_gap-end_gap)/start_gap if start_gap else None)


def labels_and_indices(raw, row):
    _, arm, _, _, op, k, _ = row['task']
    with np.load(raw) as saved:
        times = saved['t']
        path = saved['y']
        initial = saved['y_op']
        op_state = initial[:64].reshape(16, 4)
        prep = classify(op_state)
        kept = np.arange(len(prep))
        if op.startswith('remove'):
            members = np.flatnonzero(prep == op[-1])
            check(len(members) >= k, f'{raw.name}: insufficient cells')
            kept = np.delete(kept, members[:k])
        after_state = op_state[kept]
        if op.startswith('add'):
            donor = op_state[prep == op[-1]].mean(axis=0)
            after_state = np.vstack((after_state, np.tile(donor, (k, 1))))
        n = len(after_state)
        check(path.shape == (len(times), 4*n + 3), f'{raw.name}: shape')
        check(np.isfinite(path).all() and np.isfinite(times).all(), f'{raw.name}: nonfinite state')
        check(np.array_equal(times, np.arange(0, 601, 5) + (600 if arm == 'hetero' else 0)),
              f'{raw.name}: times')
        history = path[:, :4*n].reshape(-1, n, 4)
        check(np.array_equal(after_state, history[0]), f'{raw.name}: starting cells')
        check(path[0, 4*n] == initial[64], f'{raw.name}: starting ligand')
        after = classify(after_state)
        end = classify(history[-1])
        tail = classify(history[times >= times[-1]-100])
        constant = bool(np.all(tail == end))
    for value, name in [(kept, 'kept'), (prep, 'op_bands'), (after, 'after_bands'), (end, 'end_bands')]:
        check(value.tolist() == row[name], f'{raw.name}: {name}')
    for labels, name in [(after, 'f_N_after'), (end, 'f_N_end')]:
        share = n_share(labels)
        check((float(share) if share is not None else None) == row[name], f'{raw.name}: {name}')
    return initial, prep, kept, after, end, constant


def measure(prep, kept, after, end, sham, op):
    sham_stable = np.array_equal(prep, sham)
    tagged = prep[kept] == 'C'
    orig = end[:len(kept)]
    single = np.isin(prep[kept], ['N', 'G'])
    to = Counter(orig[tagged])
    desired = DIRECTION.get(op)
    direction = None
    if desired and tagged.any() and sham_stable:
        opposite = 'N' if desired == 'G' else 'G'
        direction = bool(to[desired] and not to[opposite])
    return dict(recovery(after, end, sham), tagged=to, direction=direction, sham_stable=sham_stable,
                single_changes=int(np.count_nonzero(single & (orig != prep[kept]))))


def med(rows, field, scale=1):
    values = [r[field] for r in rows if r.get(field) is not None]
    return float(scale*median(values)) if values else None


def summarize(rows):
    defined = [r for r in rows if 'start_gap' in r]
    displaced = [r for r in defined if r['start_gap']]
    neutral = [r for r in defined if not r['start_gap']]
    directions = [r['direction'] for r in rows if r['direction'] is not None]
    return {
        'feasible': len(rows), 'stable_shams': sum(r['sham_stable'] for r in rows),
        'tagged_end_classes': {c: sum(r['tagged'][c] for r in rows) for c in CLASSES},
        'direction_success': sum(directions), 'direction_evaluable': len(directions),
        'previously_single_high_changed': sum(r['single_changes'] for r in rows),
        'undefined_shares': len(rows)-len(defined), 'displaced': len(displaced),
        'closer': sum(r['reduction'] > 0 for r in displaced),
        'equal_distance': sum(r['reduction'] == 0 for r in displaced),
        'farther': sum(r['reduction'] < 0 for r in displaced),
        'exact_returns': sum(r['end_gap'] == 0 for r in displaced),
        'crossed_target': sum(r['crossed'] for r in displaced),
        'initially_on_target': len(neutral), 'stayed_on_target': sum(r['end_gap'] == 0 for r in neutral),
        'median_start_gap_pp': med(displaced, 'start_gap', 100),
        'median_end_gap_pp': med(displaced, 'end_gap', 100),
        'median_reduction_pp': med(displaced, 'reduction', 100),
        'median_fraction_closed': med(displaced, 'closed'),
        'median_all_class_distance_after_pp': med(rows, 'tv_after', 100),
        'median_all_class_distance_end_pp': med(rows, 'tv_end', 100)}


def paired_removals(group, k):
    g, n = (group.get((op, k), {}) for op in ('remove_G', 'remove_N'))
    keys = [key for key in sorted(g.keys() & n.keys())
            if g[key]['direction'] is not None and n[key]['direction'] is not None]
    passed = [key for key in keys if g[key]['direction'] and n[key]['direction']]
    return {'both_evaluable': len(keys), 'both_succeeded': len(passed),
            'noise_histories_evaluable': len({key[1] for key in keys}),
            'noise_histories_succeeding_at_one_or_more_spreads': len({key[1] for key in passed}),
            'by_spread': {str(s): [sum(g[key]['direction'] and n[key]['direction']
                                       for key in keys if key[0] == s),
                                   sum(key[0] == s for key in keys)] for s in range(3)}}


def score(run):
    for file in ['scoring_amendment_pins.json', 'registration_pins.json']:
        pins = json.loads((LAUNCH / file).read_text())['files']
        for name, expected in pins.items():
            check(digest(study.ROOT / name) == expected, f'changed pin: {name}')
    result = json.loads((run / 'result.json').read_text())
    rows = json.loads((run / 'rows.json').read_text())
    expected_tasks = set(study.tasks())
    check(not result['smoke'] and result['gates']['complete'] and not result['failures'] and
          len(rows) == len(expected_tasks) and {tuple(r['task']) for r in rows} == expected_tasks,
          'production task list incomplete')
    check(result['protocol_sha256'] == digest(study.PROTOCOL), 'protocol fingerprint')
    # Process shams first so each treated cell can be matched to its original index.
    shams, groups = {}, defaultdict(lambda: defaultdict(dict))
    late_changes, numerical_flags, path_count = [], defaultdict(list), 0
    for row in sorted(rows, key=lambda r: (r['task'][4] != 'sham', r['task'])):
        _, arm, spread, pop, op, k, method = row['task']
        sham_key = (arm, spread, pop, method)
        if row.get('skipped'):
            _, prep, _ = shams[sham_key]
            members = list(prep).count(op[-1])
            needed = k if op.startswith('remove') else 1
            check(list(prep) == row['op_bands'] and members < needed, f'invalid skip: {row["task"]}')
            continue
        file = run / 'cases' / ('-'.join(map(str, row['task'])) + '.npz')
        check(digest(file) == row['sha'], f'changed trajectory: {file.name}')
        initial, prep, kept, after, end, constant = labels_and_indices(file, row)
        path_count += 1
        if not constant:
            late_changes.append(row['task'])
        for name, limit in [('end_rate', 1.e-6), ('physical_slack', 1.e-9), ('budget_relative', 1.e-9)]:
            if row[name] > limit:
                numerical_flags[name].append({'task': row['task'], 'value': row[name]})
        if op == 'sham':
            if arm == 'identical' and method == 'BDF':
                parent, ligand = study.endpoint(spread, pop)
                check(np.array_equal(initial, np.r_[parent.ravel(), ligand, 0., 0.]),
                      f'mismatch with parent: {file.name}')
            if not np.array_equal(prep, end):
                numerical_flags['changed_sham'].append({'task': row['task']})
            shams[sham_key] = (initial, prep, end)
        else:
            sham_state, _, sham_end = shams[sham_key]
            check(np.array_equal(initial, sham_state), f'mismatched control: {file.name}')
            if method == 'BDF':
                groups[arm][op, k][spread, pop] = measure(prep, kept, after, end, sham_end, op)
    strata, paired = {}, {}
    for arm, group in groups.items():
        paired[arm] = {str(k): paired_removals(group, k) for k in (2, 4)}
        strata[arm] = {}
        for (op, k), cases in sorted(group.items()):
            rows_for_group = list(cases.values())
            strata[arm][f'{op}{k}'] = dict(summarize(rows_for_group),
                by_spread={str(s): summarize([r for (spread, _), r in cases.items() if spread == s])
                           for s in range(3)})
    return {'amendment_sha256': digest(study.ROOT/'docs/progenitor_repair_scoring_amendment.md'),
            'result_sha256': digest(run/'result.json'), 'rows_sha256': digest(run/'rows.json'),
            'registered_qualified': result['qualified'], 'registered_gates': result['gates'],
            'registered_R4': result['item_detail']['R4'], 'tasks': len(rows),
            'verified_trajectory_files': path_count, 'skipped': len(rows)-path_count,
            'changing_in_sampled_final_100': late_changes, 'numerical_exceptions': dict(numerical_flags),
            'paired_removals': paired, 'strata': strata}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    write_json(args.output, score(args.run))
