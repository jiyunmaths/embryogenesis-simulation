"""History-level outcomes. Draw no connecting lines between different embryos."""
from pathlib import Path
import sys,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(sys.argv[1]);hist=sorted(root.glob('h*_results.json'))
if len(hist)!=7:raise RuntimeError('Incomplete history set')
rows=[json.loads(p.read_text()) for p in hist]
fig,axs=plt.subplots(2,2,figsize=(9.2,6.6),layout='constrained')
colors=['#274d77','#a34818','#4d8068']; arms=['uniform','native','shuffled']; labels=['Feedback off','Native NANOG','Shuffled NANOG']
for h,x in enumerate(rows):
    for j,(arm,color) in enumerate(zip(arms,colors)):
        for k,t in enumerate(['36','90']):
            r=x['rows']['primary_'+arm][t];p=r['primary'];xx=k+(h-3)*.022+(j-1)*.006
            if r['hydraulic_pass']:
                for ax,y in [(axs[0,0],p['total_ratio']),(axs[0,1],100*p['share']),(axs[1,0],p['water_ecc'])]:
                    ax.plot(xx,y,'o',mfc=color,mec=color,alpha=.76,ms=4)
            if r['smallload_pass']:
                axs[1,1].plot(xx,r['shape2']['per_one_percent']['axis_change'],'o',color=color,alpha=.76,ms=4)
for ax,label in zip(axs.ravel(),['Water / starting water','Largest pocket (% of water)','Water centroid offset / tissue radius','Change in exterior axis ratio\nper 1% added tissue volume']):
    ax.set_ylabel(label);ax.set_xticks([0,1],['t = 36','t = 90']);ax.set_xlim(-.28,1.28);ax.spines[['top','right']].set_visible(False);ax.grid(axis='y',alpha=.2)
axs[0,0].set_ylim(bottom=0);axs[0,1].set_ylim(bottom=0);axs[1,0].set_ylim(bottom=0);axs[1,1].axhline(0,lw=.6,color='#777')
fig.suptitle('Seven 64-cell tissues at 0.003× reference conductance',fontsize=15)
fig.legend([Line2D([],[],marker='o',ls='none',color=c) for c in colors],labels,loc='outside lower center',ncol=3,frameon=False)
fig.savefig(root/'tissue_response.png',dpi=155);plt.close(fig)
