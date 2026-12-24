"""Show the intervention outcomes and the timing of marker changes for each tag."""
from pathlib import Path
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def main():
    folder=Path(__file__).resolve().parent
    report=json.loads((folder/'recount.json').read_text())
    cells=sorted(report['cells'],key=lambda c:(c['intervals'][0]['times'][0],c['tag']))
    fig,ax=plt.subplots(figsize=(9.2,7.0),layout='constrained')
    palette={'G':'#176C55','C':'#436CB0','N':'#AD4D30','O':'#74757A'}
    labels={'G':'GATA6-high','C':'Double-positive','N':'NANOG-high','O':'Outside marker classes'}
    present=set()
    for y,c in enumerate(cells):
        for label,color in palette.items():
            times=[int(t)/16 for t,v in c['outcomes'].items() if v['after']==label and int(t)/16<=24]
            if times:
                present.add(label)
                ax.scatter(times,[y]*len(times),s=13,c=color,linewidths=0)
        for name,symbol in [('G_exit','|'),('N_entry','x')]:
            ax.scatter([c['markers'][name][1]],[y],s=56,marker=symbol,c='#181818',linewidths=1.2)
    handles=[Line2D([],[],ls='',marker='o',color=palette[k],markersize=6,label=label+' after restoration')
             for k,label in labels.items() if k in present]
    handles.extend([Line2D([],[],ls='',marker=m,color='#181818',markersize=7,label=s)
                    for m,s in [('|','GATA6-high marker lost at 75%'),('x','NANOG-high marker appears at 75%')]])
    ax.legend(handles=handles,ncol=2,loc='lower left',bbox_to_anchor=(-.01,1.01),
              frameon=False,columnspacing=1.,fontsize=9)
    ax.set(yticks=range(len(cells)),yticklabels=[f"{c['tag'][0]} / {c['tag'][2]}" for c in cells],
           xlim=(-.4,24.4),ylim=(-.7,len(cells)-.3),xlabel='Time at 75% ligand before restoration (model units)',
           ylabel='History / cell ID')
    ax.set_xticks(range(0,25,2))
    ax.set_axisbelow(True)
    ax.grid(axis='x',alpha=.22)
    ax.spines[['top','right']].set_visible(False)
    fig.savefig(folder/'recovery_window.png',dpi=160)
    plt.close(fig)


if __name__=='__main__':
    main()
