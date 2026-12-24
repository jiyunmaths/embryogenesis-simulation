"""Compare focal-cell two-way responses across the paired composition edits."""
from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def main():
    root=Path(__file__).resolve().parent
    data=json.loads((root/'result.json').read_text())['arm_totals']
    panels=[
        ('singleton','Started as the sole progenitor',[
            ('native','Original'),('add_C','Add double-positive'),('add_G','Add GATA6-high'),('add_N','Add NANOG-high'),
            ('swap_C','Swap in double-positive'),('swap_G','Swap in GATA6-high'),('swap_N','Swap in NANOG-high')]),
        ('multiple','Started with other progenitors',[
            ('native','Original'),('remove_one','Remove one peer'),('remove_all','Remove all peers'),
            ('remove_all_control','Remove matched single-highs'),('refill_C','Refill with double-positive'),
            ('refill_single','Refill with single-highs')])]
    fig,axes=plt.subplots(1,2,figsize=(10,4.25),layout='constrained')
    for ax,(group,title,arms) in zip(axes,panels):
        for j,(arm,label) in enumerate(arms):
            v=data[arm][group]
            val=100*v['both']/v['n']
            ax.barh(j,val,height=.44,color='#227582' if arm not in ('native','add_G','add_N','swap_G','swap_N','remove_all_control','refill_single') else '#8299a4')
            ax.text(val+.55,j,f"{v['both']}/{v['n']}",va='center',fontsize=9)
        ax.set_yticks(np.arange(len(arms)),[label for _,label in arms])
        ax.invert_yaxis()
        ax.spines[['left','right','top']].set_visible(False)
        ax.tick_params(axis='y',length=0)
        ax.set_title(title,loc='left',fontsize=11,fontweight='bold')
        ax.set_xlim(0,36)
        ax.set_xticks([0,10,20,30])
        ax.grid(axis='x',alpha=.15)
        ax.set_xlabel('Dual-responsive focal observations (%)')
    fig.savefig(root/'number_response.png',dpi=165,bbox_inches='tight',pad_inches=.12)
    plt.close(fig)


if __name__=='__main__':
    main()
