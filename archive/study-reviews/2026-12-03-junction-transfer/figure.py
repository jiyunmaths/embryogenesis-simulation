"""Forecasts and registered observations, with the gap in the movie left open."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
HERE=Path(__file__).resolve().parent
p=json.loads((HERE/'forecast.json').read_text()); s=json.loads((HERE/'scores.json').read_text())
c=p['cases']['1.8']; movie=s['observations']
fig,axes=plt.subplots(2,2,figsize=(8.5,5.6),layout='constrained',width_ratios=[1.35,1])
for i in range(2):
    for j,(lo,hi) in enumerate([(0,5),(30,35)]):
        ax=axes[i,j]
        for label,style,col,data in [('Junction','-','#b54c1b',c['junction']['192-BDF']),('Early rate','--','#34738a',c['linear']),('No change',':','#63666a',c['constant'])]:
            t=np.array(p['minute']);ix=(t>=lo)&(t<=hi)
            ax.plot(t[ix],np.array(data['volumes'])[ix,i],style,color=col,lw=2,label=label)
        for row in movie:
            t=row['index']
            if not lo<=t<=hi:continue
            group=row['groups']['tissue']; y=group['1.8']['volumes'][i]
            if y is None:continue
            new=t in [2.5,4.5,31,33,35]
            ax.scatter(t,y,s=32,facecolor='#202124' if new else 'white',edgecolor='#202124',zorder=4)
        ax.set(xlim=(lo-.25,hi+.25));ax.set_ylim(bottom=0);ax.spines[['right','top']].set_visible(False);ax.grid(axis='y',alpha=.15)
        if i==0:ax.set_ylim(0,5)
        if i==0:ax.set_title(['Early burst','Next burst'][j],loc='left',fontsize=12)
        if j==0:ax.set_ylabel('Pocket '+('A' if i==0 else 'B')+' (pL)')
        if i==1:ax.set_xlabel('Movie time (min)')
        if (i,j)==(0,1) and all(r['groups']['tissue']['1.8']['volumes'][0] is None for r in movie if r['index']>=30):
            ax.text(.04,.92,'A unmeasurable',transform=ax.transAxes,va='top',fontsize=10)
handles,labels=axes[0,0].get_legend_handles_labels()
for fc,text in [('black','New observation'),('white','Previously measured')]:
    handles.append(Line2D([],[],ls='',marker='o',mfc=fc,mec='black'));labels.append(text)
fig.legend(handles,labels,loc='outside lower center',ncol=3,frameon=False)
fig.suptitle('e4 pocket volumes after a forecast from minute 1',fontsize=14)
fig.savefig(HERE/'e4_transfer.png',dpi=150)
