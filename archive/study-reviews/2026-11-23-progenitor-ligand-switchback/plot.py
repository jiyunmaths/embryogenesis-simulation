"""Plot the withdrawal response and first marker detection for the same tagged cells."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

import numpy as np


def main():
    folder=Path(__file__).resolve().parent
    data=json.loads((folder/'recount.json').read_text())
    cells=sorted(data['cases'],key=lambda c:(c['earliest_success'] is None,c['earliest_success'] or 0))
    # A single onset per cell makes a sorted bracket/marker comparison meaningful.
    assert all(len(c['brackets'])==1 and c['earliest_success']==c['brackets'][0][1] for c in cells)
    limit=max(max(c['first_marker'], c['earliest_success']) for c in cells)
    common=[v for v in data['by_duration'] if v['time']<=max(60,limit+10)]
    navy, coral='#176271','#ad4b28'
    fig,(left,right)=plt.subplots(1,2,figsize=(11.4,7.7),width_ratios=(1,1.3),layout='constrained')
    y=[len(v['cells']) for v in common]
    left.scatter([v['time'] for v in common],y,color=navy,s=33,zorder=3)
    left.set(xlabel='Time on higher ligand before switch',ylabel='Tagged cells that settled GATA6-high',
             title='Outcome after return to original ligand',ylim=(-.8,24),yticks=[0,5,10,15,20,23])
    left.set_box_aspect(.95)
    left.grid(axis='both',alpha=.15)
    left.text(.03,.96,'23 cells from 13 histories',transform=left.transAxes,va='top',fontsize=10)
    for i,c in enumerate(cells):
        lo,hi=c['brackets'][0]
        right.hlines(i,hi,c['first_marker'],color='#c3cbcd',lw=1.7)
        right.hlines(i,lo,hi,color=navy,lw=3)
        right.plot(hi,i,'o',color=navy,ms=4.1)
        right.plot(c['first_marker'],i,'o',mfc='white',mec=coral,ms=5)
    right.set(yticks=range(len(cells)),yticklabels=[f"{c['history']} / {c['cell_id']}" for c in cells],
              ylabel='History / tagged cell ID',xlabel='Model time after GATA6-high depletion',
              title='Exposure needed by each tagged cell')
    right.invert_yaxis()
    right.grid(axis='x',alpha=.15)
    right.legend(handles=[Line2D([],[],marker='o',ls='',color=navy,label='Earliest successful switch tested'),
                          Line2D([],[],marker='o',ls='',mfc='white',mec=coral,label='First GATA6-high marker crossing')],
                 loc='upper left',bbox_to_anchor=(0,-.085),frameon=False,ncol=1,fontsize=9)
    for ax in (left,right):
        ax.spines[['top','right']].set_visible(False)
    fig.savefig(folder/'switchback.png',dpi=160)
    plt.close(fig)


if __name__=='__main__':
    main()
