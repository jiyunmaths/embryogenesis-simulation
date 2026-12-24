"""Top views of the exact fixed wall triangles studied beside the two ports."""
from pathlib import Path
import json,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
def draw(S):
    v=json.loads((S/'verification.json').read_text());p=json.loads((S/'patches.json').read_text());last=v['levels'][-1];prev=v['levels'][-2]
    mx=100*np.maximum(abs(np.array(last['force_change'])),abs(np.array(prev['force_change'])))
    fig,axs=plt.subplots(1,2,figsize=(8.8,3.9),layout='constrained')
    fig.suptitle('Where the near-end wall forces were measured',fontsize=14)
    for end,ax in zip([-1,1],axs):
        side='left' if end<0 else 'right';subset=[(j,g) for j,g in enumerate(p) if g['name'].startswith(side+'-roof')]
        ref=min((-end*np.array(g['vertices'])[:,1]).min() for j,g in subset)
        for j,g in subset:
            verts=np.array(g['vertices']);d=1-end*verts[:,0];r=-end*verts[:,1]-ref;xy=np.column_stack([d,r])
            floor=v['names'].index(g['name'].replace('roof','floor'));worst=max(mx[j],mx[floor]);label=g['name'].split('-')
            ax.add_patch(Polygon(xy,facecolor='#dbedeb' if worst<5 else '#f5d1aa',edgecolor='#405867',lw=1))
            ax.text(*xy.mean(0),f'{label[2]} {label[3]}\n{worst:.1f}%',ha='center',va='center',fontsize=8)
        ax.axvline(0,c='black',lw=1.1,ls='--');ax.set_aspect('equal');ax.autoscale_view()
        ax.set_title(side.capitalize()+' opening');ax.set_xlabel('Distance inward from port (µm)');ax.spines[['top','right']].set_visible(False)
    axs[0].set_ylabel('Distance toward outer rim (µm)')
    fig.savefig(S/'patch_map.png',dpi=170);plt.close(fig)
if __name__=='__main__':draw(Path(sys.argv[1]))
