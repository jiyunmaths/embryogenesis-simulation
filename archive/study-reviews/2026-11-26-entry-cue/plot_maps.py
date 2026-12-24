"""Draw the two readouts for the same 32 addresses at the doses spanning the transition."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np


def draw(source, output):
    with source.open() as stream:
        tables = {(int(r['history']), r['anchor'], float(r['eps']), r['address']): r
                  for r in csv.DictReader(stream) if r['clock']=='fine' and r['threshold']=='0.2/0.8'}
    doses = [(1e-6, 'zero', '0')]
    for val, label in [(1e-6,'0.000001'), (1e-4,'0.0001'), (.001,'0.001'), (.01,'0.01')]:
        doses.extend([(val, 'plus', '+'+label), (val, 'minus', '−'+label)])
    colors = ['#D0D5DA', '#1C6494', '#C65B2A']
    scale = ListedColormap(colors)
    fig, axes = plt.subplots(2, 3, figsize=(11.4, 5.6), sharex=True, sharey=True)
    fig.subplots_adjust(left=.11, right=.985, top=.81, bottom=.19, wspace=.08, hspace=.30)
    for j, h in enumerate((1201, 1202, 1203)):
        for i, anchor in enumerate(('last_cleavage', 't24')):
            ax = axes[i,j]
            table = np.array([[{'I':0, 'N':1, 'G':2}[tables[h,anchor,val,format(col,'05b')][arm]]
                               for col in range(32)] for val,arm,_ in doses])
            ax.imshow(table, aspect='auto', interpolation='nearest', cmap=scale, vmin=-.5, vmax=2.5)
            ax.axvline(15.5, lw=1.4, color='white')
            for row in (.5, 2.5, 4.5, 6.5):
                ax.axhline(row, lw=1, color='white')
            ax.set_yticks(range(len(doses)), [label for _,_,label in doses], fontsize=8)
            ax.set_xticks([7.5,23.5], ['First daughter 0','First daughter 1'], fontsize=8)
            ax.tick_params(length=0, pad=4)
            for spine in ax.spines.values():
                spine.set_visible(False)
            title = f'History {h} · last cleavage' if i == 0 else f'History {h} · t = 24'
            ax.set_title(title, loc='left', fontsize=10)
    fig.text(.035,.50,'Signed cue size',rotation=90,va='center',fontsize=10)
    fig.text(.11,.95,'Which descendants respond when the first-cleavage cue reverses?',fontsize=16,weight='bold')
    fig.text(.11,.895,'Each column follows the same lineage address. The + sign gives N to first daughter 0, the − sign to first daughter 1.',fontsize=10)
    fig.legend([Patch(color=c) for c in colors],['Intermediate','N-high','G-high'],
               loc='lower left',bbox_to_anchor=(.105,.016), ncol=3,frameon=False,fontsize=9)
    fig.text(.98,.045,'Native-knot replay · fine geometry clock · primary marker rule',ha='right',fontsize=8)
    fig.savefig(output,dpi=170,facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    import sys
    draw(Path(sys.argv[1]),Path(sys.argv[2]))
