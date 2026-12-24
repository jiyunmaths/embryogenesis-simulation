"""Show how often each preparation replenished both states after gain reassignment."""
import gzip
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main():
    folder = Path(__file__).resolve().parent
    with gzip.open(folder/'preparations.json.gz','rt') as f:
        preparations = json.load(f)
    groups = ('native','all','survivors','within_marker')
    matrix = []
    for r in sorted(preparations,key=lambda x:(x['history'],x['spread'])):
        if r['outcomes']['native'][0]['two_way'] is None:
            continue
        matrix.append([np.mean([d['two_way'] for d in r['outcomes'][g]]) for g in groups])
    matrix = np.asarray(sorted(matrix,key=lambda row:row[0])).T
    split = int(np.sum(matrix[0]==0))
    fig,ax = plt.subplots(figsize=(10.0,3.4),layout='constrained')
    plot = ax.imshow(matrix,aspect='auto',vmin=0,vmax=1,cmap='viridis',interpolation='nearest')
    ax.axvline(split-.5,color='white',linewidth=2)
    ax.set_xticks([(split-1)/2,(split+matrix.shape[1]-1)/2],
                  [f'Native two-way response absent ({split})',
                   f'Native two-way response present ({matrix.shape[1]-split})'])
    ax.set_yticks(range(4),['Native assignment','All cells shuffled',
                            'Removal gains fixed','Removal gains fixed, within class'])
    ax.tick_params(length=0,pad=6)
    ax.set_xlabel('One column per preparation',labelpad=8)
    bar=fig.colorbar(plot,ax=ax,pad=.015,ticks=[0,.5,1])
    bar.set_label('Two-way success fraction')
    ax.set_title('Two-way replenishment in the same preparations',loc='left',pad=10)
    fig.savefig(folder/'assignment_responses.png',dpi=170,bbox_inches='tight',pad_inches=.12)
    plt.close(fig)


if __name__=='__main__':
    main()
