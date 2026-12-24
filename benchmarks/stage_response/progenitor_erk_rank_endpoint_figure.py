"""Display the experimental unit and which marker classes the forecast detects."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from benchmarks.stage_response.progenitor_erk_rank_endpoint import CLASSES, REVIEW, STAGES


def main():
    score = json.loads((REVIEW / 'summary.json').read_text())['primary']
    folds = json.loads((REVIEW / 'predictions.json').read_text())['primary']['folds']
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 3.5), layout='constrained')
    for i, stage in enumerate(STAGES):
        gains = sorted(r['logloss'][0] - r['logloss'][1] for r in folds if r['stage'] == stage)
        ax.scatter(gains, i + np.linspace(-.1, .1, len(gains)), s=28, color='#33787d')
        ax.scatter(np.mean(gains), i+.24, marker='D', color='#162e4e', s=40)
    ax.axvline(0, ls=':', color='#755337')
    ax.set(yticks=[0,1], yticklabels=['32–64 cells','64–128 cells'], ylim=(1.52,-.38),
           xlabel='Reduction in log loss (nats)', title='Gain in each held-out embryo')
    ax.plot([], [], 'o', color='#33787d', label='One embryo')
    ax.plot([], [], 'D', color='#162e4e', label='Stage mean')
    ax.legend(frameon=False, fontsize=8, loc='upper right')
    x = np.arange(3)
    for index, (label, color) in enumerate([('Stage only','#9aaab3'), ('Stage + ERK rank','#22696e')]):
        values = [100 * score['by_class'][k]['recall'][index] for k in CLASSES]
        bx.bar(x + (index-.5)*.34, values, width=.34, label=label, color=color)
    bx.set(xticks=x, xticklabels=['NANOG+','Double-positive','GATA6+'], ylim=(0,100),
           ylabel='Cells correctly called (%)', title='Detection by endpoint class')
    bx.legend(frameon=False, fontsize=8)
    for a in (ax,bx):
        a.spines[['right', 'top']].set_visible(False)
    fig.savefig(REVIEW / 'heldout_by_embryo.png', dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    main()
