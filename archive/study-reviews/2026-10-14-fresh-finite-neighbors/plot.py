from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
ROOT=Path('archive/study-runs/2026-10-14-fresh-finite-neighbors');HERE=Path(__file__).resolve().parent
s=json.loads((ROOT/'summary.json').read_text());fig,axes=plt.subplots(1,3,figsize=(11,4.7),sharey=True)
for ax,h in zip(axes,[1101,1102,1103]):
 r=next(x for x in s['results'] if x['job']['seed']==h and x['job']['level']=='fine');data=[]
 for sf in [1.,.01,.001]:
  data.append([0 if next(c for c in r['comparisons'] if c['final_scale']==sf and c['duration']==dur)['classification']=='distinct-stable-target-states' else 1 for dur in [0.,10.,100.]])
 ax.imshow(data,cmap=ListedColormap(['#2563eb','#d97706']),vmin=0,vmax=1,aspect='auto')
 for i in range(3):
  for k in range(3):ax.text(k,i,'Distinct' if data[i][k]==0 else 'Converge',ha='center',va='center',color='white',fontsize=11)
 ax.set_xticks([0,1,2],['0','10','100']);ax.set_yticks([0,1,2],['100%','1%','0.1%']);ax.set_xlabel('Linear withdrawal duration');ax.set_title(f'History {h}')
axes[0].set_ylabel('Final target-contact coupling')
fig.suptitle('Different target preparations can sustain different states with evolving neighbors')
fig.tight_layout(rect=[0,.18,1,.93]);fig.text(.5,.035,'All 16 cells evolve; no clamped concentrations. Frozen geometry, conservative transport.\nFine source clock; both clocks agree. Distinct = two stable target outcomes; convergence does not mean uniform tissue.',ha='center',fontsize=9)
fig.savefig(HERE/'finite-neighbors.png',dpi=170);fig.savefig(HERE/'finite-neighbors.svg')
