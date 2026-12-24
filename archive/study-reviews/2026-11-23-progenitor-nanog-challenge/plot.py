"""Show each tag's settled outcome across prespecified NANOG-favoring pulses."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle
import numpy as np


def main():
    directory=Path(__file__).resolve().parent
    rows=json.loads((directory/'recount.json').read_text())['cells']
    rows.sort(key=lambda r:(r['history'],r['spread'],r['cell_id']))
    durations=[c['duration'] for c in rows[0]['cases']]
    codes=['G','C','N','O']
    col=['#acd5d3','#e6e7e9','#ecc39c','#d7cce1']
    arr=np.array([[codes.index(c['settled']) for c in r['cases']] for r in rows])
    fig,ax=plt.subplots(figsize=(8.6,7.7),layout='constrained')
    ax.imshow(arr,interpolation='nearest',aspect='auto',cmap=ListedColormap(col),vmin=-.5,vmax=3.5)
    for i,row in enumerate(arr):
        for j,k in enumerate(row):
            ax.text(j,i,codes[k],ha='center',va='center',size=8,color='#1c353e')
        if i>0 and rows[i-1]['history']!=rows[i]['history']:
            ax.axhline(i-.5,color='white',lw=1.5)
    ax.add_patch(Rectangle((durations.index(1.)-.48,-.48),.96,len(rows)-.04,
                           fill=False,edgecolor='#3d4b52',lw=1.7))
    ax.set(yticks=range(len(rows)),yticklabels=[f"{r['history']} / {r['cell_id']}" for r in rows],
           ylabel='History / tagged cell ID',xticks=range(len(durations)),
           xticklabels=['None' if t==0 else f'{t:g}' for t in durations],
           xlabel='Duration of complete ERK activation block (model time units)')
    ax.set_title('Settled marker state after pulse withdrawal',loc='left',fontsize=14,pad=10)
    fig.supxlabel('G = GATA6-high     C = double-positive     N = NANOG-high     O = other',fontsize=9)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.savefig(directory/'pulse_outcomes.png',dpi=155)
    plt.close(fig)


if __name__=='__main__':
    main()
