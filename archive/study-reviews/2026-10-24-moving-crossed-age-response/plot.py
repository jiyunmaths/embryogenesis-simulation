"""Audited short-window state contrasts: every history and both pulse signs."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

O=Path(__file__).parent
r=json.loads((O/'review.json').read_text())
assert r['passed']
pairs=[(18,18),(18,78),(78,18),(78,78)]  # environment age, donor-state age
labels=['Early states\nearly env.','Late states\nearly env.',
        'Early states\nlate env.','Late states\nlate env.']
colors={-1:'#d97919',1:'#2166ac'}
fig,axes=plt.subplots(1,3,figsize=(14.4,5.4),sharey=True)
fig.subplots_adjust(left=.07,right=.99,bottom=.28,top=.86,wspace=.08)
for ax,seed in zip(axes,[1101,1102,1103]):
    ax.axvspan(.5,2.5,color='#f0f4f8',zorder=-2)
    ax.axhline(.01,color='#666666',linestyle='--',linewidth=1)
    ax.text(3.45,.0115,'threshold 0.01',ha='right',fontsize=8,color='#555555')
    for i,(env,age) in enumerate(pairs):
        for sign in [-1,1]:
            x=i+sign*.09
            z=next(x for x in r['outcomes'] if x['history']==seed and x['sign']==sign and
                x['effect']==f'state_separation_env{env}_state{age}')
            y=z['distances']['refined'];f=z['frozen_distance']
            ax.plot([x-.035,x+.035],[f,y],color=colors[sign],linewidth=1)
            ax.scatter(x-.035,f,facecolor='white',edgecolor=colors[sign],s=38,zorder=3)
            ax.scatter(x+.035,y,color=colors[sign],s=23,zorder=4)
    ax.set_yscale('log');ax.set_ylim(9e-5,.85)
    ax.set_xticks(range(4),labels,fontsize=8);ax.set_xlim(-.5,3.5)
    ax.set_title(f'History {seed}',fontsize=12)
    ax.grid(axis='y',which='major',alpha=.18)
    ax.spines[['top','right']].set_visible(False)
axes[0].set_ylabel('Dose-normalized state-response RMS\n(elapsed 0–6; logarithmic axis)')
legend=[Line2D([],[],marker='o',color='none',markeredgecolor='#444444',markerfacecolor='white',label='Frozen geometry'),
        Line2D([],[],marker='o',color='none',markeredgecolor='#444444',markerfacecolor='#444444',label='Moving geometry'),
        Line2D([],[],color=colors[-1],label='Negative pulse'),Line2D([],[],color=colors[1],label='Positive pulse')]
fig.legend(handles=legend,loc='lower center',bbox_to_anchor=(.5,.11),ncol=4,frameon=False)
fig.suptitle('Late-state response differences survive an early, changing environment',fontsize=14)
fig.text(.5,.025,'Early = t18; late = t78. Shaded columns: new cross-age tests. Same-age moving comparisons are reused.\n'
         'Three existing histories; selected high recipient; immediate challenge; no durable-identity claim.',
         ha='center',va='bottom',fontsize=9)
fig.savefig(O/'moving-crossed-age-responses.png',dpi=180)
fig.savefig(O/'moving-crossed-age-responses.svg')
