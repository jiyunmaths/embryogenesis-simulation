"""Plot every primary same-cell record and mark the first sample of each settled run."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from benchmarks.stage_response.double_positive_formation import REVIEW


def plot():
    data = json.loads((REVIEW/'founders.json').read_text())
    colors = ['#ffffff', '#9eafbd', '#e8edf1', '#117767', '#bd5116']
    keys = ' DONG'
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 6.2))
    fig.subplots_adjust(top=.84,bottom=.21,wspace=.31,left=.13,right=.98)
    panels = [('movie_32_0.25_12', 'Untreated movies · 31 cells'),
              ('circuit_10_2.3_0_0.25_12', 'Fixed circuit · 42 cells')]
    for ax, (key,title) in zip(axes,panels,strict=True):
        rows = data[key]
        mat = np.zeros((len(rows),13),int)
        for i,r in enumerate(rows):
            states=r['hourly']
            mat[i,:len(states)] = [keys.index(ch) for ch in states]
            if r['onset_h'] is not None:
                ax.scatter(r['onset_h'], i, s=8, color='white', marker='o', linewidth=0)
        ax.imshow(mat, aspect='auto', interpolation='nearest', cmap=ListedColormap(colors),vmin=0,vmax=4)
        ax.set_xticks(range(0,13,2))
        ax.set_xlabel('Hours since the starting observation')
        ax.set_title(title, fontsize=12, loc='left')
        if key.startswith('movie'):
            grouped = {u:[i for i,r in enumerate(rows) if r['unit']==u] for u in sorted({r['unit'] for r in rows})}
            ax.set_yticks([np.mean(positions) for positions in grouped.values()],grouped.keys())
            for positions in list(grouped.values())[1:]:
                ax.axhline(positions[0]-.5,color='#454b50',lw=.7)
        else:
            ax.set_yticks([])
            ax.set_ylabel('One row per cell, grouped by preparation')
        ax.tick_params(length=2,color='#81909b')
        for spine in ax.spines.values():
            spine.set_color('#a5b2bc')
    handles = [Patch(facecolor=colors[i],label=label,edgecolor='#b9c3c9',linewidth=.5)
               for i,label in [(1,'Double-positive'),(2,'Other profile'),(3,'NANOG-only'),(4,'GATA6-only'),(0,'After division')]]
    handles.append(Line2D([],[],marker='o',ls='',markersize=5,markerfacecolor='white',
                          markeredgecolor='#455863',label='Onset of sustained run'))
    fig.legend(handles=handles,ncol=3,loc='lower center',frameon=False,fontsize=9,bbox_to_anchor=(.52,.025))
    fig.suptitle('Where initially double-positive cells went',x=.075,ha='left',fontsize=17,fontweight='bold')
    fig.savefig(REVIEW/'formation.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    plot()
