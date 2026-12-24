"""Paired outcome figure and per-history table from the independently checked long trajectories."""
import csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def report(S):
    with (S/'readouts.csv').open() as f:rows=list(csv.DictReader(f))
    scale=['primary','small_area','large_area'];rules=['I1','I2'];h=sorted({r['history'] for r in rows})
    pick=lambda t,r,a,k:[v for v in rows if v['scale']==k and v['arm']==t and v['rule']==r and v['angle']==str(a)]
    fig,axs=plt.subplots(1,2,figsize=(9.3,4.4),sharey=True,layout='constrained')
    for ax,rule,title in zip(axs,rules,['Uniform water supply','Variable water supply']):
        series=[pick('off',rule,60,'primary')]+[pick('on',rule,60,s) for s in scale]
        for hist in h:
            y=[100*float(next(v for v in rr if v['history']==hist)['share_90']) for rr in series]
            ax.plot(range(4),y,'o-',color='#117579',lw=.95,alpha=.58,ms=4)
        med=[np.median([float(v['share_90'])*100 for v in rr]) for rr in series]
        ax.scatter(range(4),med,s=52,c='#25212a',marker='_',zorder=4)
        ax.axhline(80,color='#9b4e25',ls='--',lw=1);ax.text(-.08,81.6,'80% dominance',fontsize=8,color='#834221')
        ax.set_xticks(range(4),['Merger\noff','1% starting\nwater','1.63 µm\nfootprint','2.36 µm\nfootprint'])
        ax.set_title(title);ax.set_ylim(-3,105);ax.spines[['top','right']].set_visible(False)
    axs[0].set_ylabel('Water in largest component at 10 hours (%)')
    fig.suptitle('The effect of merger depends on the starting pocket size',fontsize=14)
    fig.savefig(S/'pocket_merger.png',dpi=165);plt.close(fig)
    out=['# Results by tissue','','Each row compares merger on with its own merger-disabled control at 60°. Entries are fine-clock results that passed the paired qualification. The endpoint is ten hours, except where the first time of dominance is shown.','',
    '| History | Supply | Initial size rule | Initial joins | First new touch (min) | Components left | Leader off | Leader on | First sustained 80% (h) |','|---|---|---|---:|---:|---:|---:|---:|---:|']
    for hist in h:
        for rule in rules:
            for k in scale:
                on,off=[next(x for x in pick(i,rule,60,k) if x['history']==hist) for i in ('on','off')]
                when=f"{float(on['onset'])/9:.2f}" if on['onset'] else '—'
                out.append(f"| {hist} | { {'I1':'Uniform','I2':'Variable'}[rule]} | { {'primary':'1% envelope','small_area':'1.63 µm','large_area':'2.36 µm'}[k]} | {on['start_joins']} | {float(on['first_new'])*60/9:.2f} | {on['components_90']} | {100*float(off['share_90']):.2f}% | {100*float(on['share_90']):.2f}% | {when} |")
    (S/'tables.md').write_text('\n'.join(out)+'\n')
if __name__=='__main__':report(Path(sys.argv[1]))
