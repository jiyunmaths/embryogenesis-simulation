"""Conditional marker forecasts. Calibration reads only the original preparations."""
import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
BASE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks')
LAUNCH = ROOT/'archive/study-launches/2026-11-23-progenitor-fresh-forecast'
OLD_TAGS = ROOT/'archive/study-reviews/2026-11-22-progenitor-same-cell/cells.jsonl.gz'
LOW, HIGH = .027952, .032078
CANDIDATES = (0, 2, 4, 8, 12, 16, 24, 32, 48, 64, 96, 128)


def save(path, obj):
    with path.open('x') as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write('\n')


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def longest_below(t, values, threshold):
    """Maximum single interval strictly below the fold, linearly interpolating S."""
    inside = values < threshold
    if not inside.any():
        return 0.
    transitions = np.flatnonzero(inside[1:] != inside[:-1])
    crossings = (t[transitions] + (threshold-values[transitions]) *
                 np.diff(t)[transitions]/np.diff(values)[transitions])
    edges = np.r_[t[0], crossings, t[-1]]
    return float(np.max(np.diff(edges)[0 if inside[0] else 1::2]))


def predict(t, ligand, gain, duration):
    signal = gain*ligand/(2.+ligand)
    dwell = longest_below(t, signal, LOW)
    final = 'N' if signal[-1] < LOW else ('G' if signal[-1] > HIGH else 'C')
    duration_call = 'N' if dwell > 0 and dwell >= duration else ('G' if signal[-1] > HIGH else 'C')
    return dict(final=final, ever_N=bool(np.min(signal) < LOW), duration=duration_call,
                longest_below=dwell, min_signal=float(min(signal)), final_signal=float(signal[-1]))


def calibrate():
    tags = defaultdict(list)
    with gzip.open(OLD_TAGS, 'rt') as f:
        for line in f:
            row = json.loads(line)
            if row['ligand_source'] == 'native':
                tags[row['spread'], row['history']].append(row)
    rows, inputs = [], {}
    for (spread, history), group in sorted(tags.items()):
        folder = BASE/'progenitor-erk-shuffle-v1'/f's{spread}-h{history}'
        times, ligands = [], []
        for part in sorted(folder.glob('t*.npz'), key=lambda p: int(p.stem[1:])):
            with np.load(part) as data:
                segment = slice(1 if times else 0, None)
                times.append(data['times'][segment])
                ligands.append(data['a0_N'][segment, -3])
        t, ligand = np.concatenate(times), np.concatenate(ligands)
        if t[0] != 0 or not np.all(np.diff(t) == 5):
            raise ValueError(folder)
        inputs[folder.name] = hashlib.sha256(np.stack([t, ligand]).tobytes()).hexdigest()
        for tag in group:
            d = predict(t, ligand, tag['erk_gain'], 0.)['longest_below']
            rows.append((history, tag['after_N_loss'] == 'N', d))
    history, actual, dwell = np.array(rows).T
    losses = {}
    for duration in CANDIDATES:
        wrong = ((dwell > 0) & (dwell >= duration)) != actual
        class_error = []
        for y in (0, 1):
            class_error.append(np.mean([wrong[(history == h) & (actual == y)].mean()
                                        for h in np.unique(history[actual == y])]))
        losses[duration] = float(np.mean(class_error))
    best = min(CANDIDATES, key=lambda d: (losses[d], d))
    save(LAUNCH/'calibration.json', dict(duration=best, balanced_errors=losses, tags=len(rows),
         histories=len(set(history)), positives=int(actual.sum()), tags_sha256=digest(OLD_TAGS),
         old_ligand_sha256=inputs))
    print('Training only:', len(rows), 'tags;', int(actual.sum()), 'N outcomes; selected duration', best)


if __name__ == '__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    calibrate()
