from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
R=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/crossed-age-response');O=Path(__file__).parent
summary=json.loads((R/'summary.json').read_text());fig,axes=plt.subplots(2,3,figsize=(9,6),layout='constrained')
for row,pos in enumerate(['low','high']):
 for col,seed in enumerate([1101,1102,1103]):
  ax=axes[row,col];a=np.zeros((2,2))
  for i,state in enumerate([18,78]):
   for j,env in enumerate([18,78]):
    xs=[x for x in summary['comparisons'] if x['history']==seed and x['position']==pos and x['window']==6 and x['effect']==f'state_separation_env{env}_state{state}'];a[i,j]=np.mean([x['distances']['dop'] for x in xs])
  im=ax.imshow(a,norm=LogNorm(vmin=.0001,vmax=1),cmap='Blues',aspect='auto')
  for i in range(2):
   for j in range(2):ax.text(j,i,f'{a[i,j]:.4f}',ha='center',va='center',color='white' if a[i,j]>.1 else 'black',fontsize=11)
  ax.set_xticks([0,1],['18','78']);ax.set_yticks([0,1],['18','78']);ax.set_title(f'History {seed} · {pos} recipient');ax.set_xlabel('Environment age')
  if col==0:ax.set_ylabel('Donor-state age')
fig.colorbar(im,ax=axes,label='State-effect RMS over first 6 units (log scale)',shrink=.8)
fig.suptitle('Late native states remain distinguishable in an early frozen environment\nMean of positive/negative equal-dose contrasts; detection floor = 0.01',fontsize=12)
fig.savefig(O/'crossed-age-responses.png',dpi=180)
