"""Show embryo-level comparisons and the nine observations in each successful real pair."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

from benchmarks.stage_response.sister_marker_order import REVIEW, succeeded


def main():
    results=json.loads((REVIEW/'summary.json').read_text())['analyses']['primary']
    pairs=json.loads((REVIEW/'pair_orderings.json').read_text())
    fig,(left,right)=plt.subplots(1,2,figsize=(10,4.5),gridspec_kw={'width_ratios':[1,1.45]})
    fig.subplots_adjust(left=.085,right=.98,bottom=.22,top=.78,wspace=.43)
    labels=list(results['units'])+['Mean']
    values=list(results['units'].values())+[results['summary']]
    for i,r in enumerate(values):
        a,b=[100*r[key] for key in ('sister','control')]
        left.plot([a,b],[i,i],color='#a7acb0',lw=1.6)
        left.scatter(a,i,color='#157769',s=48,label='Sisters' if i==0 else None,zorder=4)
        left.scatter(b,i,color='#75529b',marker='D',s=38,label='Matched controls' if i==0 else None,zorder=4)
    left.set(yticks=range(4),yticklabels=labels,ylim=(3.6,-.6),xlim=(-1,30),
             xlabel='Pairs with sustained opposing ranks (%)')
    left.set_title('How often did it occur?',loc='left',size=12)
    left.axhline(2.5,lw=.7,color='#c9ccce')
    left.spines[['top','right']].set_visible(False)
    left.legend(loc='lower left',bbox_to_anchor=(-.01,-.40),frameon=False,ncol=2,fontsize=8)
    colors=['#e1e4e5','#126e63','#bb5e2f']
    codes='.+-'
    rows=[]; mothers=[]
    for unit,paths in pairs.items():
        for mother,signs in paths['sister'].items():
            if succeeded(signs,False):
                rows.append([codes.index(s) for s in signs])
                mothers.append(f'{unit} · {mother}')
    if rows:
        right.imshow(rows,cmap=ListedColormap(colors),vmin=0,vmax=2,aspect='auto',interpolation='nearest')
    right.set(yticks=range(len(rows)),yticklabels=mothers,xticks=range(9),
              xlabel='Hours after first daughter reading')
    right.tick_params(axis='y',labelsize=8)
    right.set_title(f'Successful sister pairs ({len(rows)})',loc='left',size=12)
    handles=[Patch(facecolor=c,label=t) for c,t in zip(colors,['Other order or tie','Daughter A leads','Daughter B leads'])]
    right.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,-.40),frameon=False,ncol=3,fontsize=8)
    fig.suptitle('NANOG and GATA6 ordering after cell division',x=.085,ha='left',fontsize=17,fontweight='bold')
    fig.text(.085,.87,'One daughter must rank higher in NANOG and lower in GATA6 on five consecutive hourly readings.',fontsize=10)
    fig.savefig(REVIEW/'sister_order.png',dpi=170,bbox_inches='tight')
    plt.close(fig)


if __name__=='__main__':
    main()
