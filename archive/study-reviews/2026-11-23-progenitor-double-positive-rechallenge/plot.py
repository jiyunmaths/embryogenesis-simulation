"""Plot the response of every tag in each of its five matched starting states."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np


def category(call):
    if not call['sham_stable']:
        return 4
    g=call['triplet'][1]=='G'
    n=call['triplet'][2]=='N'
    return 0 if g and n else 1 if g else 2 if n else 3


def main():
    folder=Path(__file__).resolve().parent
    rows=json.loads((folder/'recount.json').read_text())['cells']
    names=['original','pre_pulse','post_pulse','intact_late','unpulsed_late']
    labels=['Original\nprogenitor','Immediately\nbefore pulse','Settled after\none-unit pulse','Age-matched\nintact control','Age-matched\nno-pulse G-high']
    colors=['#85c3ba','#d3b6e2','#eac095','#e4e7e7','#b6c4ce']
    keys=['Both','G only','N only','Neither','—']
    matrix=np.array([[category(r['calls'][k]) for k in names] for r in rows])
    fig,ax=plt.subplots(figsize=(8.8,7.8),layout='constrained')
    ax.imshow(matrix,aspect='auto',interpolation='nearest',cmap=ListedColormap(colors),vmin=-.5,vmax=4.5)
    for i,row in enumerate(matrix):
        for j,outcome in enumerate(row):
            ax.text(j,i,keys[outcome],va='center',ha='center',fontsize=8.3,color='#163239')
        if i and rows[i]['history']!=rows[i-1]['history']:
            ax.axhline(i-.5,color='white',lw=1.4)
    ax.set(xticks=range(len(names)),xticklabels=labels,yticks=range(len(rows)),
           yticklabels=[f"{r['history']} / {r['cell_id']}" for r in rows],ylabel='History / tagged cell ID')
    ax.xaxis.tick_top()
    ax.tick_params(length=0,pad=5)
    ax.set_title('Which missing marker state can the same cell replenish?',loc='left',fontsize=15,pad=16)
    ax.legend(handles=[Patch(color=colors[4],label='—   Intact control did not stay double-positive')],
              loc='upper center',bbox_to_anchor=(.5,-.013),frameon=False,fontsize=9)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.savefig(folder/'rechallenge_outcomes.png',dpi=165)
    plt.close(fig)


if __name__=='__main__':
    main()
