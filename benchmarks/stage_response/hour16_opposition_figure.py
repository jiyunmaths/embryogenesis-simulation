"""Render the registered NG-1 calls and author labels, sharing the mother row before each division."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from collections import defaultdict

from benchmarks.stage_response import hour16_opposition as study


def figure():
    study.verify()
    scored = study.reader.read(study.REVIEW/'result.json')['movies']['NG-1']
    movie = study.reader.movie(study.reader.read(study.reader.CONFIG)['recordings']['NG-1'])
    colors = {'N':'#247897','G':'#c36926','both_high':'#a68ab9','both_low':'#52606a',
              'intermediate':'#e1e4e5','?':'#ffffff'}
    legend = ['NANOG-high / GATA6-low','GATA6-high / NANOG-low','Both high','Both low','Intermediate']
    groups = defaultdict(list)
    for r in scored['paths']:
        groups[r['direction'],r['cell']].append(r)
    fig,ax = plt.subplots(figsize=(12.1,5.6))
    fig.subplots_adjust(left=.22,right=.81,top=.79,bottom=.24)
    for group, ((direction,cell),rows) in enumerate(sorted(groups.items(),reverse=True)):
        paths = {movie['names'][p[-1]]:p for i,p,_ in study.lineage.descendants(movie,scored['entry_frame']+64)
                 if movie['names'][i]==cell}
        assert len(rows)==2
        pair = [paths[r['endpoint']] for r in rows]
        fork = next(i for i,(a,b) in enumerate(zip(*pair)) if a!=b)
        birth = 16+fork/4
        center = 2*group+.5
        ax.text(16.25,center,('NANOG' if direction=='N' else 'GATA6')+' bias  ·  '+cell,
                ha='right',va='center',fontsize=10)
        for r,y in zip(rows,[center-.31,center+.31]):
            ax.text(39.9,y,{'EPI-1':'Epiblast (EPI-1)','EPI-2':'Epiblast (EPI-2)','PE':'Primitive endoderm'}[r['terminal_label']],
                    ha='left',va='center',fontsize=9)
        for h in range(17,40):
            if h<birth:
                assert rows[0]['absolute_calls'][str(h)]==rows[1]['absolute_calls'][str(h)]
                states = [(center,rows[0])]
            else:
                states = [(center-.31,rows[0]),(center+.31,rows[1])]
            for y,r in states:
                ax.add_patch(Rectangle((h-.46,y-.245),.92,.49,
                             color=colors[r['absolute_calls'][str(h)]],lw=0))
    ax.set_xlim(16.5,39.51)
    ax.set_ylim(7.32,-.28)
    ax.set_xticks([17,20,23,26,29,32,35,39])
    ax.set_xlabel('Hours after the 32-cell landmark',fontsize=10)
    ax.set_yticks([])
    for spine in ['top','right','left']:
        ax.spines[spine].set_visible(False)
    ax.add_patch(Rectangle((34.5,-.19),4.99,7.48,fill=False,ec='#262b30',lw=1.2,clip_on=False))
    ax.text(37,-.43,'Persistence window',ha='center',va='bottom',fontsize=9)
    ax.text(39.9,-.43,'Label at hour 40',weight='bold',va='bottom',fontsize=10)
    fig.text(.04,.94,'What became of the four hour-16 cells in NG-1?',fontsize=20,weight='bold')
    fig.text(.04,.885,'Each row starts with one cell and splits into its two daughters at division. Each tile is one hourly reporter reading.',fontsize=11)
    handles = [Patch(color=colors[k],label=label) for k,label in zip(colors,legend)]
    fig.legend(handles=handles,ncol=5,loc='lower center',bbox_to_anchor=(.5,.045),frameon=False,
               fontsize=9,handlelength=1.1,columnspacing=1.7)
    fig.savefig(study.REVIEW/'ng1-lineages.png',dpi=160,bbox_inches='tight',pad_inches=.18)
    plt.close(fig)


if __name__=='__main__':
    figure()
