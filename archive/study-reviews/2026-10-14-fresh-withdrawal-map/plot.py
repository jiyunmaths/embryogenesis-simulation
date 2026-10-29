from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
ROOT=Path('archive/study-runs/2026-10-14-fresh-withdrawal-map');HERE=Path(__file__).resolve().parent
s=json.loads((ROOT/'summary.json').read_text());p=json.loads((ROOT/'protocol.json').read_text());durations=p['durations'];strengths=p['strengths'][::-1]
fig,axes=plt.subplots(1,3,figsize=(12,5.5),sharey=True)
for ax,h in zip(axes,[1101,1102,1103]):
 r=next(x for x in s['results'] if x['job']['seed']==h and x['job']['level']=='fine');data=np.zeros((len(strengths),len(durations)),int)
 for i,sf in enumerate(strengths):
  for k,t in enumerate(durations):
   tr=next(x for x in r['trials'] if x['final_scale']==sf and x['duration']==t and x['start_branch']=='low');value={'low':0,'high':1,'unresolved':2}[tr['outcome']];data[i,k]=value
 ax.imshow(data,cmap=ListedColormap(['#2563eb','#d97706','#64748b']),vmin=0,vmax=2,aspect='auto')
 for i in range(len(strengths)):
  for k in range(len(durations)):ax.text(k,i,['L','H','?'][data[i,k]],ha='center',va='center',color='white',fontsize=11)
 ax.set_xticks(range(len(durations)),[str(int(t)) for t in durations]);ax.set_yticks(range(len(strengths)),[f'{100*x:g}%' for x in strengths]);ax.set_title(f'History {h}');ax.set_xlabel('Linear ramp duration (model units)')
axes[0].set_ylabel('Final coupling (% of original)')
fig.suptitle('Sampled retention map for low-state starts')
fig.tight_layout(rect=[0,.16,1,.94]);fig.text(.5,.035,'L: final low branch; H: switched to high; ?: unresolved. Duration 0 means abrupt withdrawal.\nEach square is a tested schedule, not an interpolated phase boundary. Preselected polarity contexts; fine source clock.',ha='center',fontsize=9)
fig.savefig(HERE/'withdrawal-map.png',dpi=170);fig.savefig(HERE/'withdrawal-map.svg')
