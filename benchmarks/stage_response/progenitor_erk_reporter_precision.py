"""Five-minute repeatability of the Simon et al. mouse embryo ERK-KTR ratio."""
import argparse
import csv
import hashlib
import json
import math
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np


DATA = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/progenitor-erk-reporter-precision-v1')
REVIEW = Path(__file__).resolve().parents[2] / 'archive/study-reviews/2026-11-23-progenitor-erk-reporter-precision'
HASHES = {
    'PD03.csv': 'ad6d43ed82d237e1820c7c679a39a6db3c1817d4b0d1daeab59778cf4941a809',
    'Lineage_2hr.csv': 'e87e8defeb685363d62d875958d3640c9fb0edc53f1aefb99f349a8b6626b69b',
}


def load_tracks(folder, filename):
    path = folder / filename
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASHES[filename]:
        raise ValueError(f'Input checksum mismatch for {filename}')
    groups = defaultdict(lambda: defaultdict(lambda: defaultdict(dict)))
    with path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            if row['TE.ICM'] != 'ICM' or any(flag in row['Label'] for flag in ('Mitosis', 'Apoptosis')):
                continue
            ratio = float(row['Value'])
            if not (math.isfinite(ratio) and ratio > 0):
                continue
            if filename == 'PD03.csv':
                group = {'Control': 'control', '1uM PD03': 'MEKi'}[row['Treatment']]
            elif row['Identity'] == 'DP' and row['Stage'] == '32_64':
                group = 'early_DP'
            else:
                continue
            time = int(row['TimeM'])
            series = groups[group][row['Embryo.Id']][row['MtUniqueID']]
            if time in series:
                raise ValueError(f'Duplicate track and time at {row["SpotID"]}')
            series[time] = ratio
    return groups


def summarize_embryo(tracks, start):
    variances = []
    transitions = defaultdict(list)
    n_pairs = 0
    for series in tracks.values():
        window = {t: v for t, v in series.items() if start <= t <= 115}
        if len(window) < 5:
            continue
        differences = []
        for t, value in window.items():
            if t + 5 in window:
                following = window[t + 5]
                differences.append(math.log(following) - math.log(value))
                transitions[t].append((value, following))
        if differences:
            variances.append(float(np.mean(np.square(differences))) / 2)
            n_pairs += len(differences)
    if not variances:
        return None
    concordant = discordant = ties = 0
    for pairs in transitions.values():
        for (a0, a1), (b0, b1) in combinations(pairs, 2):
            direction = (a0 - b0) * (a1 - b1)
            if direction == 0:
                ties += 1
            elif direction > 0:
                concordant += 1
            else:
                discordant += 1
    n_ranked = concordant + discordant
    return dict(cells=len(variances), pairs=n_pairs, variance=float(np.mean(variances)),
                concordant=concordant, discordant=discordant, ties=ties,
                concordance=concordant / n_ranked if n_ranked else None)


def as_cv(variance):
    return np.sqrt(np.expm1(variance))


def summarize_group(embryos, start):
    rows = {e: result for e, tracks in sorted(embryos.items())
            if (result := summarize_embryo(tracks, start)) is not None}
    if not rows:
        raise ValueError('No eligible embryo')
    variance = np.array([r['variance'] for r in rows.values()])
    rng = np.random.default_rng(20261123)
    sample = rng.choice(variance, size=(4000, len(variance)), replace=True)
    ci = np.quantile(as_cv(sample.mean(axis=1)), [.025, .975])
    ranks = [r['concordance'] for r in rows.values() if r['concordance'] is not None]
    for r in rows.values():
        r['cv'] = float(as_cv(r['variance']))
    return dict(embryos=len(rows), cells=sum(r['cells'] for r in rows.values()),
                pairs=sum(r['pairs'] for r in rows.values()), cv=float(as_cv(variance.mean())),
                cv_range=as_cv([variance.min(), variance.max()]).tolist(), ci=ci.tolist(),
                rank_embryos=len(ranks), concordance=float(np.mean(ranks)) if ranks else None,
                rank_comparisons=sum(r['concordant'] + r['discordant'] for r in rows.values()),
                rank_ties=sum(r['ties'] for r in rows.values()), details=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=DATA)
    parser.add_argument('--out', type=Path, default=REVIEW / 'summary.json')
    args = parser.parse_args()
    groups = {}
    for filename in HASHES:
        groups.update(load_tracks(args.data, filename))
    windows = {name: {group: summarize_group(tracks, start) for group, tracks in groups.items()}
               for name, start in [('late', 60), ('all', 0)]}
    late = windows['late']
    overlaps = {f'{a}/{b}': sorted(late[a]['details'].keys() & late[b]['details'].keys())
                for a, b in combinations(sorted(late), 2)}
    report = dict(source_commit='351a636f60d5bb428cccb4e3f92814c2defc58c9',
                  files=HASHES, windows=windows, embryo_id_overlap=overlaps)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    for window, groups in windows.items():
        for group, result in groups.items():
            print(window, group, {k: v for k, v in result.items() if k != 'details'})
    print('Overlapping embryo IDs', overlaps)


if __name__ == '__main__':
    main()
