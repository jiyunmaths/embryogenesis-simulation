from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
ROOT=Path('archive/study-runs/2026-10-14-fresh-crossed-context');HERE=Path(__file__).resolve().parent
s=json.loads((ROOT/'summary.json').read_text());fig,axes=plt.subplots(1,3,figsize=(12,4.8))
for ax,h in zip(axes,[1101,1102,1103]):
 r=next(x for x in s['results'] if x['job']['seed']==h and x['job']['branch']=='polarity' and x['job']['level']=='fine');c=next(x for x in r['contexts'] if x['arm']=='untouched');j=r['job'];pos=j['selection']['ids'].index(c['context_id'])
 with np.load(ROOT/j['job_key']/'paths.npz') as z:
  for k,color in enumerate(['#2563eb','#d97706']):
   path=z[f'untouched_{pos}_{k}'];ax.plot(path[:,0],path[:,1],color=color,lw=2,label=f"Start: cell {j['selection']['ids'][k]}")
   ax.scatter(*path[0],marker='*',color=color,s=100,zorder=5)
 for eq in c['equilibria']['roots']:
  a,b=eq['state'];ax.scatter(a,b,c='black' if eq['stable'] else 'white',edgecolors='black',s=55,zorder=6,marker='o' if eq['stable'] else 'D')
 ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel('Activator concentration');ax.set_title(f"History {h}: fixed context {c['context_id']}");ax.legend(fontsize=8);ax.grid(alpha=.2,which='both')
axes[0].set_ylabel('Inhibitor concentration')
fig.suptitle('Two starting states reach different stable equilibria in the same fixed context')
fig.tight_layout(rect=[0,.15,1,.92]);fig.text(.5,.035,'Illustrations: polarity branch, untouched background, first registered context, fine timestep.\nStars: initial states. Filled circles: stable equilibria. Open diamonds: unstable equilibria. Neighbors remain clamped.',ha='center',fontsize=9)
fig.savefig(HERE/'crossed-context.png',dpi=170);fig.savefig(HERE/'crossed-context.svg')
