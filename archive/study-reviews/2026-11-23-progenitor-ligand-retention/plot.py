"""Plot the independently recounted responses and within-tag retention brackets."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def main():
    folder = Path(__file__).resolve().parent
    data = json.loads((folder/'recount.json').read_text())
    if not data['summary']['single_upward_bracket_each']:
        raise ValueError('This panel requires one retention bracket per tag.')
    grid = data['summary']['grid']
    ticks = sorted(map(int,grid))
    fig, (left,right) = plt.subplots(1,2,figsize=(10.6,6.3), width_ratios=(1.25,1),
                                     layout='constrained')
    colors = dict(G='#136B57', N='#A74429', C='#3D66A1', O='#797781')
    names = dict(G='GATA6-high', C='Double-positive', O='Outside marker classes', N='NANOG-high')
    for label in ('N','O','C','G'):
        counts = [grid[str(t)]['G_copy'].get(label,0) for t in ticks]
        if any(counts):
            left.plot(np.asarray(ticks)*100/256,counts,'o-',color=colors[label],label=names[label],lw=2,ms=5)
    left.set(xlabel='Ligand (% of intact-control level)',ylabel='Tagged cells at settlement',
             title='Outcomes from a GATA6-high start',ylim=(-.8,24),xlim=(-3,103))
    left.set_xticks([0,25,50,75,87.5,100],['0','25','50','75','87.5','100'])
    left.set_yticks([0,5,10,15,20,23])
    left.legend(frameon=False,loc='center left',fontsize=9)
    rows = sorted(data['cells'],key=lambda c:(c['edges'][0]['ticks'][1],c['history'],c['cell_id']))
    for y,c in enumerate(rows):
        lo,hi = np.asarray(c['edges'][0]['ticks'])*100/256
        right.plot([lo,hi],[y,y],color=colors['G'],lw=1.7)
        right.plot(lo,y,'o',mfc='white',mec=colors['G'],ms=4)
        right.plot(hi,y,'o',color=colors['G'],ms=4)
    right.set_yticks(range(len(rows)),[f"{c['history']} / {c['cell_id']}" for c in rows],fontsize=8)
    right.set(xlabel='Ligand (% of intact-control level)',ylabel='History / cell ID',
              title='GATA6-high retention boundary')
    right.xaxis.set_major_locator(MaxNLocator(nbins=6))
    right.plot([],[],'o',mfc='white',mec=colors['G'],ms=5,label='Last failing dose')
    right.plot([],[],'o',color=colors['G'],ms=5,label='First retaining dose')
    right.legend(frameon=False,fontsize=8,loc='lower right')
    for ax in (left,right):
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='x',color='#DDDDDD',linewidth=.6)
        ax.set_axisbelow(True)
    fig.savefig(folder/'ligand_retention.png',dpi=160)
    plt.close(fig)


if __name__=='__main__':
    main()
