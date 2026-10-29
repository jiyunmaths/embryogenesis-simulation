from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
s=json.loads(Path('archive/study-runs/2026-10-14-fresh-cell-response/summary.json').read_text())
fig,axes=plt.subplots(1,2,figsize=(10,5),sharex=True,sharey=True)
colors={1101:'#2563eb',1102:'#d97706',1103:'#15803d'}
for ax,arm in zip(axes,['exact','conservative']):
 for h,color in colors.items():
  rows=[x for r in s['results'] if r['job']['level']=='fine' and r['job']['seed']==h for x in r['comparisons'] if x['window']==60 and x['arm']==arm]
  ax.scatter([x['recipient_distance']/x['reference_separation'] for x in rows],[x['donor_distance']/x['reference_separation'] for x in rows],c=color,label=f'History {h}',s=35,alpha=.7,edgecolors='white',linewidths=.3)
 ax.plot([0,1.6],[0,1.6],':',color='gray');ax.set_xlim(0,1.6);ax.set_ylim(0,1.6);ax.set_aspect('equal');ax.set_title(arm.capitalize()+' swap');ax.set_xlabel('Distance to recipient response / reference separation');ax.grid(alpha=.15)
axes[0].set_ylabel('Distance to donor response / reference separation');axes[1].legend(fontsize=9)
fig.suptitle('Exchanged-cell responses are donor-nearer, but not necessarily donor-equivalent')
fig.tight_layout(rect=[0,.1,1,.94]);fig.text(.5,.025,'Primary response window: 0–60. Below diagonal = donor-nearer. Fine endpoints only.\nEach panel: 3 histories × 4 contexts × 2 cells × 2 pulse directions; nested points overlap.',ha='center',fontsize=9)
fig.savefig(HERE/'response-distances.png',dpi=170);fig.savefig(HERE/'response-distances.svg')
