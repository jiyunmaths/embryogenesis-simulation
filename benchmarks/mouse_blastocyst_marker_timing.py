"""Recount anatomical and marker-defined inner cells from saved histories."""

import argparse
from bisect import bisect_left
from collections import Counter
import json
from pathlib import Path
from statistics import mean


DATA = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
STAGES = ((0, 32), (32, 64), (64, 90), (90, 120), (120, 1000))
SCOPES = ('inside', 'icm_class')
LABELS = ((1, 'nanog_high'), (-1, 'gata6_high'), (0, 'unresolved'))
THRESHOLDS = (.75, 1.)
PERSISTENCE = 1.
MINORITY_FRACTION = .10


def inner_ids(row, scope):
    if scope == 'inside':
        mask = [i == '1' for i in row['inner']]
    elif 'te' in row:
        mask = [i == -1 for i in row['te']]
    else:
        mask = [i == 'I' for i in row['cls']]
    return [i for i, included in enumerate(mask) if included]


def stage_table(rows, scope):
    results = []
    for lower, upper in STAGES:
        observations = []
        for row in rows:
            if not lower <= row['n'] < upper:
                continue
            selected = inner_ids(row, scope)
            if not selected:
                continue
            counts = Counter(row['labels'][i] for i in selected)
            observed = {'cells': len(selected), **{key: counts[label] for label, key in LABELS}}
            for threshold in THRESHOLDS:
                if 'ng' in row:
                    count = sum(min(row['ng'][i]) >= threshold for i in selected)
                else:
                    count = row['coexpression_proxy'][str(threshold)][scope]
                observed[f'coexpression_{threshold:g}'] = count
            observations.append(observed)
        if not observations:
            continue
        keys = observations[0].keys() - {'cells'}
        results.append(dict(cell_count_bin=[lower, upper], samples=len(observations),
                            mean_compartment=mean(x['cells'] for x in observations),
                            means={key: mean(x[key] for x in observations) for key in sorted(keys)},
                            fractions={key: mean(x[key] / x['cells'] for x in observations) for key in sorted(keys)}))
    return results


def state(row, label_cells):
    return {row['addresses'][i]: row['labels'][i] for i in label_cells}


def stable_in_window(address, label, window):
    for later in window:
        daughters = [value for descendant, value in later.items() if descendant.startswith(address)]
        if not daughters or any(value != label for value in daughters):
            return False
    return True


def earliest_events(rows, scope):
    times = [r['t'] for r in rows]
    compartment = [state(row, inner_ids(row, scope)) for row in rows]
    whole = [state(row, range(row['n'])) for row in rows]
    fractions = [{label: sum(lab == label for lab in cs.values()) / len(cs) if cs else 0.
                  for label in (1, -1)} for cs in compartment]
    lineage, coexistence, first_seen = {}, None, {}
    for i, (row, cells) in enumerate(zip(rows, compartment, strict=True)):
        for label, name in LABELS[:2]:
            if name not in first_seen and label in cells.values():
                first_seen[name] = dict(t=row['t'], n=row['n'])
        end = bisect_left(times, row['t'] + PERSISTENCE)
        if end == len(rows):
            continue
        for label, name in LABELS[:2]:
            if name in lineage:
                continue
            # Division addresses append bits. A selected ancestor must retain its label,
            # as must all descendants, irrespective of any later change in their position.
            stable = [address for address, assigned in cells.items() if assigned == label
                      and stable_in_window(address, label, whole[i:end + 1])]
            if stable:
                through_division = [a for a in stable if a not in whole[end]]
                lineage[name] = dict(t=row['t'], n=row['n'], addresses=stable,
                                     through_division=through_division, observed_until=times[end])
        if coexistence is None and all(v[1] >= MINORITY_FRACTION and v[-1] >= MINORITY_FRACTION
                                       for v in fractions[i:end + 1]):
            coexistence = dict(t=row['t'], n=row['n'], observed_until=times[end])
    return dict(first_observed_profile=first_seen, first_persistent_lineage=lineage,
                first_sustained_coexistence=coexistence)


def audit_rows(rows, dt, end):
    if not rows or len(rows) != round(end / dt):
        raise ValueError('Incomplete marker trace')
    previous = None
    for k, row in enumerate(rows, 1):
        addresses = set(row['addresses'])
        if row['t'] != k * dt or len(addresses) != row['n']:
            raise ValueError('Invalid marker trace time or address count')
        for key in ('addresses', 'inner', 'labels', 'te' if 'te' in row else 'cls'):
            if len(row[key]) != row['n']:
                raise ValueError(f'Misaligned cell arrays in {key}')
        if set(row['labels']) - {-1, 0, 1} or set(row['inner']) - {'0', '1'}:
            raise ValueError('Unexpected label or inside bit in marker trace')
        if previous is not None:
            parents = previous - addresses
            daughters = {parent + bit for parent in parents for bit in ('0', '1')}
            if addresses - previous != daughters:
                raise ValueError('Marker trace does not preserve binary-address ancestry')
        previous = addresses
        if 'ng' in row and (len(row['ng']) != row['n'] or any(len(v) != 2 for v in row['ng'])):
            raise ValueError('Misaligned normalized marker values')


def inspect_file(path, cohort):
    record = json.loads(path.read_text())
    if 'job' in record:
        job = record['job']
        seed, end, dt = job['seed'], job['end'], job['opt'].get('dt') or .125
        rows, reached = record['rows'], record['reached']
    else:
        seed, end, dt = record['seed'], record['end'], record['dt']
        rows, reached = record['history'], record['t_reached']
    if record.get('error') or reached != end:
        raise ValueError(f'Run {path.name} did not complete')
    audit_rows(rows, dt, end)
    return dict(cohort=cohort, source=str(path), seed=seed, dt=dt, end=end,
                coexpression_data='rounded_normalized_markers' if 'ng' in rows[0] else 'stored_proxy',
                results={scope: dict(stages=stage_table(rows, scope), events=earliest_events(rows, scope))
                         for scope in SCOPES})


def recount(data):
    explore = data / 'explore-retention'
    groups = (
        ('m1', explore / 'm1', 'combo-*.json'),
        ('m1h', explore / 'm1h', 'combo_dt-*.json'),
        ('m1f', explore / 'm1f', 'combo_dt-*.json'),
        ('m2', explore / 'm2', 'lead-*.json'),
        ('paired_control', data / 'mouse-blastocyst-paired-v1', '*-area8cohesive-t27*-recovery.json'),
        ('paired_clearance', data / 'mouse-blastocyst-paired-v1', '*-area8cohesiveclear-t27*-recovery.json'),
    )
    return [inspect_file(path, group) for group, folder, pattern in groups for path in sorted(folder.glob(pattern))]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=DATA)
    args = parser.parse_args()
    print(json.dumps(recount(args.data), indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
