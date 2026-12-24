"""Plot paired composition errors for the two-cell ablations after scoring."""
import argparse
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def share(labels):
    n, g = labels.count('N'), labels.count('G')
    return Fraction(n, n + g) if n + g else None


def main(run):
    folder = Path(__file__).resolve().parent
    scored = json.loads((folder/'recovery.json').read_text())['strata']
    rows = [r for r in json.loads((run/'rows.json').read_text())
            if not r.get('skipped') and r['task'][-1] == 'BDF']
    shams = {tuple(r['task'][1:4]): share(r['end_bands']) for r in rows if r['task'][4] == 'sham'}
    fig, axes = plt.subplots(2, 2, figsize=(8, 7.0), sharex=True, sharey=True, layout='constrained')
    limit = 0
    for i, (arm, arm_name) in enumerate([('identical', 'Identical kinetics'),
                                         ('hetero', 'Variable ERK sensitivity')]):
        for j, (op, marker) in enumerate([('remove_G', 'GATA6'), ('remove_N', 'NANOG')]):
            ax = axes[i, j]
            points = Counter()
            for r in rows:
                if r['task'][1] != arm or r['task'][4:6] != [op, 2]:
                    continue
                target = shams[tuple(r['task'][1:4])]
                start, end = share(r['after_bands']), share(r['end_bands'])
                if None not in (target, start, end) and start != target:
                    points[abs(start-target), abs(end-target)] += 1
            expected = scored[arm][op+'2']
            if sum(points.values()) != expected['displaced']:
                raise ValueError('figure denominator differs from the audit')
            for (before, after), count in points.items():
                shade = '#16716a' if after < before else '#a34129' if after > before else '#52616b'
                x, y = 100*float(before), 100*float(after)
                limit = max(limit, x, y)
                ax.scatter(x, y, s=29*count, facecolor=shade, edgecolor='white',
                           linewidth=.5, alpha=.78, zorder=3)
            ax.set_title(f'{arm_name}\nRemove two {marker}-high cells', fontsize=11)
            ax.text(.04, .95, f"{expected['closer']}/{expected['displaced']} closer",
                    ha='left', va='top', transform=ax.transAxes, fontsize=10)
    cap = max(5, int(np.ceil(limit/5))*5)
    for ax in axes.flat:
        ax.plot([0, cap], [0, cap], '--', color='#56616a', linewidth=1, zorder=1)
        ax.grid(alpha=.16)
        ax.set(xlim=(-2, cap+2), ylim=(-2, cap+2), aspect='equal')
    fig.supxlabel('Gap immediately after depletion (percentage points)', fontsize=11)
    fig.supylabel('Gap after 600 model time units (percentage points)', fontsize=11)
    fig.savefig(folder/'depletion_recovery.png', dpi=175, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    main(parser.parse_args().run)
