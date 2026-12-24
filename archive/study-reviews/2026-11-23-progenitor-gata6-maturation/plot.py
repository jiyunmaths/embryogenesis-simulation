"""Show marker classes at pulse withdrawal and after restored signaling."""
from collections import Counter
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch


def main():
    folder=Path(__file__).resolve().parent
    rows=json.loads((folder/'recount.json').read_text())['cells']
    palette={'G':'#88c8c0','C':'#d2d9e0','N':'#e9af80','O':'#c4b7dc'}
    names={'G':'GATA6-high','C':'Double-positive','N':'NANOG-high','O':'Other'}
    fig,axes=plt.subplots(1,2,figsize=(10.5,4.6),sharey=True,layout='constrained')
    for ax,d in zip(axes,(1,5)):
        for base,s in zip((0,3,6),('early','marker','settled')):
            for offset,readout in enumerate(('release','settled')):
                counts=Counter(r['calls'][f'{s}_chronological_{d}'][readout] for r in rows)
                left=0
                for code,color in palette.items():
                    n=counts[code]
                    if n:
                        ax.barh(base+offset,n,left=left,height=.73,color=color)
                        ax.text(left+n/2,base+offset,str(n),ha='center',va='center',fontsize=9)
                        left+=n
        ax.set(title=f'{d}-unit ERK block',xlabel='Tagged cells',xlim=(0,23),
               xticks=[0,5,10,15,20,23],ylim=(7.65,-.65))
        ax.spines[['left','right','top']].set_visible(False)
        ax.tick_params(axis='y',length=0)
    axes[0].set(yticks=[0,1,3,4,6,7],yticklabels=['Early · withdrawal','Early · settled outcome',
                       'First marker crossing · withdrawal','First marker crossing · settled outcome',
                       'Settled GATA6-high · withdrawal','Settled GATA6-high · settled outcome'])
    fig.suptitle('Response to the same pulse at three stages',fontsize=15)
    axes[1].legend(handles=[Patch(color=color,label=names[k]) for k,color in palette.items()],
                   loc='upper right',bbox_to_anchor=(1,-.22),ncol=2,frameon=False)
    fig.savefig(folder/'maturation_response.png',dpi=160)
    plt.close(fig)


if __name__=='__main__':
    main()
