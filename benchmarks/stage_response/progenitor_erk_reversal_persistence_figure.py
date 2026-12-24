"""Plot embryo-weighted persistence together with the underlying same-pair paths."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np

from benchmarks.stage_response.progenitor_erk_reversal_persistence import REVIEW, TIMES


def main():
    stats = json.loads((REVIEW/'summary.json').read_text())['times']
    pairs = json.loads((REVIEW/'pairs.json').read_text())
    initial = [r['g_minus_n'] for r in pairs if r['g_minus_n'][0] < 0]
    paths = np.array(sorted(tuple(3 if v is None else int(np.sign(v))+1 for v in row) for row in initial))
    orange, blue = '#ac5428', '#316882'
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(8.9,3.9), width_ratios=[1.55,1],
                                 layout='constrained')
    for key, label, color, style in [('at_time','Reversed at this frame',blue,'o--'),
                                     ('uninterrupted','Reversed at every frame so far',orange,'s-')]:
        values = [100*stats[str(t)][key]['mean'] for t in TIMES]
        ax.plot(TIMES, values, style, color=color, label=label)
    row = stats['20']['uninterrupted']
    ax.vlines(20, *np.multiply(row['interval'],100), color=orange, lw=2)
    ax.set(xlim=(-.8,21), ylim=(0,106), xticks=TIMES, xlabel='Minutes from the first image',
           ylabel='Initially reversed pairs (%)', title='Equal weight per embryo')
    ax.legend(frameon=False, loc='lower left', fontsize=8.5)
    ax.spines[['top','right']].set_visible(False)
    bx.imshow(paths, aspect='auto', cmap=ListedColormap([orange,'#d9d9d9',blue,'#fcfcfc']),
              vmin=-.5, vmax=3.5, interpolation='nearest')
    bx.set(xticks=range(len(TIMES)), xticklabels=TIMES, yticks=[], xlabel='Minutes from the first image',
           ylabel='One row per pair, sorted by observed path', title=f'All {len(initial)} initially reversed pairs')
    bx.plot([],[], 's', color=orange, label='GATA6+ cell lower')
    bx.plot([],[], 's', color=blue, label='GATA6+ cell higher')
    bx.legend(frameon=False, loc='upper center', bbox_to_anchor=(.5,-.16), ncol=2, fontsize=8,
              handletextpad=.15, columnspacing=.5)
    fig.savefig(REVIEW/'reversal_paths.png', dpi=180)
    plt.close(fig)


if __name__ == '__main__':
    main()
