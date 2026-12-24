"""Plot matched descendant reversals at two times from completed native replays."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


def main():
    root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/zygote-cue-mixing-v1')
    cases = ('aligned_fine', 'oblique_fine')
    results = [json.loads((root / case / 'result.json').read_text()) for case in cases]
    fig = plt.figure(figsize=(9.5, 6.9), layout='constrained')
    grid = fig.add_gridspec(2, 2)
    axes = [fig.add_subplot(grid[0, 0])]
    axes.append(fig.add_subplot(grid[0, 1], sharey=axes[0]))
    rates=['m0','m0.25','m1','m2','m4','m6','m8','m10','m12','complete']
    x=np.arange(len(rates))
    for ax,anchor,title in zip(axes,('last_cleavage','t24'),('At the last cleavage','At model time 24')):
        for amp,offset,color,marker,label in (
                ('0.05',-.07,'#25558a','o','Weaker initial patch'),
                ('0.5',.07,'#aa4516','s','Stronger initial patch')):
            for orientation,style,fill,shift in [('aligned','-',color,-.045),('oblique',':','white',.045)]:
                counts=np.array([[record['anchors'][anchor]['rows'][amp][r]['direct'] for r in rates]
                                 for record in results if record['case'].startswith(orientation)])
                for row in np.unique(counts,axis=0):
                    ax.plot(x+offset+shift,row,color=color,lw=1.25,linestyle=style,
                            marker=marker,markersize=4.6,markerfacecolor=fill)
        ax.set_xticks(x,['0','¼','1','2','4','6','8','10','12','full'])
        ax.set_yticks([0,8,16,24,32])
        ax.set_ylim(-1.5,34)
        ax.set_xlabel('Mixing half-lives per 3 model time units')
        ax.set_title(title,loc='left')
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.23)
        ax.set_axisbelow(True)
    axes[0].set_ylabel('Descendants switching N-high ↔ G-high')
    axes[0].legend(handles=[Line2D([],[],color='#444',label='Aligned cleavage'),
                            Line2D([],[],color='#444',linestyle=':',label='Rotated cleavage')],
                   loc='lower left',bbox_to_anchor=(.0,.12),frameon=False)
    axes[1].legend(handles=[Line2D([],[],color='#25558a',marker='o',label='Weaker initial patch'),
                            Line2D([],[],color='#aa4516',marker='s',label='Stronger initial patch')],
                   loc='lower left',bbox_to_anchor=(.02,.12),frameon=False)
    ax = fig.add_subplot(grid[1, :])
    for case, style in zip(cases, ('-', ':')):
        timing = json.loads((root / case / 'timing.json').read_text())
        for name, color in (('m8_0.05', '#25558a'), ('m10_0.5', '#aa4516')):
            counts = timing['conditions'][name]['directional_counts']
            ax.step(timing['times'], counts, color=color, linestyle=style, where='post', lw=1.7)
    ax.set_title('When did the descendants acquire opposite profiles?', loc='left')
    ax.set_xlabel('Model time after the zygote stage')
    ax.set_ylabel('Descendants following cue')
    ax.set_xlim(14.5, 24.1)
    ax.set_ylim(-1.5, 34)
    ax.set_xticks(range(15, 25))
    ax.set_yticks([0, 8, 16, 24, 32])
    ax.spines[['top', 'right']].set_visible(False)
    ax.grid(axis='y', alpha=.23)
    ax.legend(handles=[Line2D([], [], color='#25558a', label='Weaker patch, mixing index 8'),
                       Line2D([], [], color='#aa4516', label='Stronger patch, mixing index 10')],
              loc='upper left', frameon=False)
    fig.savefig(Path(__file__).with_suffix('.png'),dpi=180,bbox_inches='tight')
    plt.close(fig)


if __name__=='__main__':
    main()
