"""Compare the behavior of each tag across four double-positive starting states."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def main():
    folder=Path(__file__).resolve().parent
    groups=json.loads((folder/'recount.json').read_text())['cells']
    groups.sort(key=lambda g:(g['calls']['restored_12']['both'],g['earlier_post_pulse']['both'],g['tag']))
    labels=['Original','After ERK block','Settled in intact tissue','After 12-unit reduction']
    styles={'CGN':('#126653','o','Reached either missing state'),
            'CGC':('#A6502D','s','Reached GATA6-high only')}
    fig,ax=plt.subplots(figsize=(7.7,6.7),layout='constrained')
    for y,g in enumerate(groups):
        calls=g['calls']
        ax.hlines(y,-.1,3.1,color='#E0E1DE',lw=.7,zorder=0)
        for x,call in enumerate((calls['original'],g['earlier_post_pulse'],calls['intact_late'],calls['restored_12'])):
            key=call['triple']
            if key not in styles or not call['sham_stable']:
                raise ValueError('An additional outcome needs a legend entry.')
            color,marker,_=styles[key]
            ax.scatter(x,y,s=33,c=color,marker=marker)
    ax.set(xticks=range(4),xticklabels=labels,yticks=range(len(groups)),
           yticklabels=[f"{g['tag'][0]} / {g['tag'][2]}" for g in groups],
           ylabel='History / cell ID',xlim=(-.4,3.55),ylim=(-.6,len(groups)-.35))
    ax.tick_params(axis='x',labelsize=9)
    ax.tick_params(axis='y',labelsize=8)
    ax.spines[['top','right','bottom']].set_visible(False)
    ax.legend(handles=[Line2D([],[],ls='',marker=m,color=c,label=t) for c,m,t in styles.values()],
              frameon=False,ncol=2,loc='lower center',bbox_to_anchor=(.5,1.01))
    fig.savefig(folder/'paired_responses.png',dpi=160)
    plt.close(fig)


if __name__=='__main__':
    main()
