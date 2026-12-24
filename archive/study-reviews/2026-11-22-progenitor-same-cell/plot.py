"""Plot three recorded native cells in marker space under the matched challenges."""
from pathlib import Path
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np

from benchmarks.stage_response.progenitor_same_cell import run

CASES=[(10,1,6),(1,0,5),(1,0,12)]
BRANCHES=[('sham','Intact control','#4f5865','s'),('G','GATA6-high loss','#a6481a','o'),
          ('N','NANOG-high loss','#176b93','^')]


def main():
    fig,axes=plt.subplots(1,3,figsize=(9.9,3.75),layout='constrained',sharex=True,sharey=True)
    for ax,(history,spread,cell) in zip(axes,CASES):
        d=run.parent.OLD/f's{spread}-h{history}'
        with np.load(d/'inputs.npz') as z:
            rows={op:int(np.flatnonzero(z[op]==cell).item()) for op,_,_,_ in BRANCHES}
        paths={op:[] for op in rows}
        for block in json.loads((d/'done.json').read_text())['blocks']:
            with np.load(d/f't{block["end"]}.npz') as z:
                for op in paths:
                    j=4*rows[op]
                    paths[op].append(z['a0_'+op][:,j:j+2]/[2.202,1.856])
        for x,y,w,h in [(.25,.25,.75,.75),(.8,0,.2,.1),(0,.8,.1,.2)]:
            ax.add_patch(Rectangle((x,y),w,h,facecolor='#eaf0ec',edgecolor='#b6c6ba',linewidth=.8))
        # Draw the near-stationary control last so it is visible at the shared start.
        for op,label,color,marker in [*BRANCHES[1:],BRANCHES[0]]:
            coords=np.concatenate(paths[op])
            ax.plot(*coords.T,color=color,lw=1.9)
            ax.scatter(*coords[-1],marker=marker,s=36,facecolor=color,edgecolor='white',lw=.6,zorder=5)
        ax.set(xlim=(-.025,1.025),ylim=(-.025,1.025),aspect='equal',
               title=f'History {history} · spread {spread} · cell {cell}')
        ax.tick_params(labelsize=9)
        ax.set_xticks([0,.25,.5,.75,1])
        ax.set_yticks([0,.25,.5,.75,1])
        ax.spines[['top','right']].set_visible(False)
    axes[0].set_ylabel('NANOG / reference level')
    axes[1].set_xlabel('GATA6 / reference level')
    fig.legend(handles=[Line2D([],[],color=c,marker=m,label=l) for _,l,c,m in BRANCHES],
               loc='outside lower center',ncol=3,frameon=False,fontsize=10)
    fig.savefig(Path(__file__).with_name('same_cell_paths.png'),dpi=165,bbox_inches='tight')
    plt.close(fig)


if __name__=='__main__':
    main()
