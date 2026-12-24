"""Visualize the reciprocal replay, with identical color scaling across operations."""
from pathlib import Path
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main():
    folder=Path(__file__).resolve().parent
    r=json.loads((folder/'result.json').read_text())
    n=r['draws']
    names=('C','random_C')
    labels=['Double-positive','Equal-count\nrandom']
    fig,axes=plt.subplots(1,3,figsize=(9.4,3.4),layout='constrained',sharey=True)
    for ax,key,title in zip(axes,('G','N','both'),('After GATA6-high loss','After NANOG-high loss','Both challenges')):
        values=np.array([[r['counts'][source][recv]['successes'][key]/n for recv in names] for source in names])
        img=ax.imshow(values,vmin=0,vmax=1,cmap='Blues')
        for (i,j),v in np.ndenumerate(values):
            ax.text(j,i,f'{100*v:.1f}%',ha='center',va='center',fontweight='bold',color='white' if v>.56 else '#102239')
        ax.set_xticks([0,1],labels)
        ax.set_yticks([0,1],labels)
        ax.tick_params(length=0,pad=6)
        ax.set_title(title,fontsize=11)
    axes[0].set_ylabel('Gains protected in ligand source')
    fig.supxlabel('Gains protected in receiver',fontsize=11)
    cb=fig.colorbar(img,ax=axes,shrink=.78,ticks=[0,.5,1])
    cb.set_label('Success fraction')
    fig.savefig(folder/'reciprocal_replay.png',dpi=165,bbox_inches='tight')
    plt.close(fig)


if __name__=='__main__':
    main()
