"""Show two-way responses and the class-specific gain over equal-count protection."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np


def main():
    folder = Path(__file__).resolve().parent
    data = json.loads((folder/'result.json').read_text())
    groups = ('C', 'G', 'N')
    names = ['Double-positive', 'GATA6-high', 'NANOG-high']
    y = np.arange(3)
    fig, (freq, effect) = plt.subplots(1, 2, figsize=(9.4, 3.8), layout='constrained',
                                     gridspec_kw={'width_ratios': [1.3, 1]})
    for ax in (freq, effect):
        ax.set_ylim(2.5, -.5)
        ax.set_yticks(y)
        ax.grid(axis='x', alpha=.16)
        ax.spines[['top', 'right', 'left']].set_visible(False)
        ax.tick_params(axis='y', length=0)
    freq.set_yticklabels(names)
    effect.set_yticklabels([])
    for j,(prefix,color,marker,label) in enumerate([
            ('','#16697a','o','Protect the named class'),
            ('random_','#ae6d26','s','Protect equal number at random')]):
        x = [100*data['families'][prefix+c]['rate'] for c in groups]
        freq.scatter(x, y+(j-.5)*.22, s=52, color=color, marker=marker, label=label, zorder=3)
    freq.set_xlim(left=0)
    ref = 100*data['families']['removal']['rate']
    freq.axvline(ref, color='#555', linestyle=':',label='Removal cells only')
    freq.legend(loc='upper center',bbox_to_anchor=(.48,-.22),frameon=False,ncol=1,fontsize=8.5)
    freq.set_title('Two-way replenishment',loc='left',fontweight='bold')
    freq.set_xlabel('Successful assignments (%)')
    effect.axvline(0,color='#555',linewidth=.9)
    for i,c in enumerate(groups):
        v = data['size_matched_differences'][c]
        m, (lo,hi) = 100*v['difference'], 100*np.array(v['interval'])
        effect.plot([lo,hi],[i,i],color='#16697a',linewidth=2)
        effect.scatter(m,i,s=48,color='#16697a',zorder=3)
    effect.xaxis.set_major_locator(MaxNLocator(nbins=5,integer=True))
    effect.set_title('Effect beyond number protected',loc='left',fontweight='bold')
    effect.set_xlabel('Paired difference (percentage points)')
    fig.savefig(folder/'class_protection.png',dpi=170,bbox_inches='tight',pad_inches=.15)
    plt.close(fig)


if __name__=='__main__':
    main()
