"""Plot the experimental unit for the short-lag ERK reporter analysis."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response.progenitor_erk_reporter_precision import REVIEW


def main():
    group = json.loads((REVIEW / 'summary.json').read_text())['windows']['late']
    fig, ax = plt.subplots(figsize=(8.5, 3.1), layout='constrained')
    for i, key in enumerate(['control', 'MEKi', 'early_DP']):
        row = group[key]
        cvs = sorted(v['cv'] * 100 for v in row['details'].values())
        jitter = np.linspace(-.1, .1, len(cvs))
        ax.scatter(cvs, i + jitter, color='#467c87', s=29, label='Individual embryo' if i == 0 else None)
        ax.plot(np.array(row['ci']) * 100, [i + .23] * 2, color='#172f50', linewidth=2)
        ax.scatter(100 * row['cv'], i + .23, color='#172f50', marker='D', s=33,
                   label='Pooled estimate and 95% interval' if i == 0 else None)
    ax.axvline(2, color='#974623', linestyle=':', label='2% reference in reporter units')
    ax.set_yticks([0, 1, 2], ['ICM, control', 'ICM, MEK inhibitor', 'Early, double-positive'])
    ax.set_xlabel('Apparent five-minute variability of ERK reporter ratio (%)')
    ax.set_xlim(0, 12)
    ax.set_ylim(2.45, -.35)
    ax.spines[['right', 'top']].set_visible(False)
    ax.legend(loc='upper center', bbox_to_anchor=(.47, 1.33), ncol=2, frameon=False, fontsize=8)
    fig.savefig(REVIEW / 'reporter_repeatability.png', dpi=170, bbox_inches='tight')
    plt.close(fig)


if __name__ == '__main__':
    main()
