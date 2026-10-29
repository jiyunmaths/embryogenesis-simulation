from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path('output/studies/fresh-moving-neighbors-qualification')
out=Path('archive/study-reviews/2026-10-15-fresh-moving-neighbors-qualification')
p=json.load(open(root/'protocol.json'))
fig,axes=plt.subplots(3,3,figsize=(11,8),sharex=True,sharey=True)
for row,seed in enumerate([1101,1102,1103]):
 for col,schedule in enumerate(['intact','abrupt','ramp10']):
  ax=axes[row,col]
  for branch,color in [('low','#186eac'),('high','#bc4b23')]:
   key=f'h{seed}_{schedule}_{branch}_fine';j=next(x for x in p['jobs'] if x['key']==key)
   h=json.load(open(root/key/'history.json'));cell=h[0]['ids'].index(j['cell_id'])
   with np.load(root/key/'chemistry.npz') as z:
    ax.plot(z['times'],z['moving'][:,0,cell],color=color,lw=2)
    ax.plot(z['times'],z['frozen'][:,0,cell],color=color,lw=1.5,ls='--')
  ax.set_yscale('log');ax.set_xlim(0,6);ax.grid(alpha=.18)
  if row==0:ax.set_title(['Intact contacts','Abrupt: 1% coupling','10-unit ramp: incomplete'][col],fontsize=11)
  if col==0:ax.set_ylabel(f'History {seed}\nTarget activator activity')
  if row==2:ax.set_xlabel('Elapsed model time')
fig.suptitle('Moving contacts: short-window chemical response',fontsize=16,y=.98)
fig.legend(handles=[Line2D([],[],color='#186eac',lw=2,label='Low preparation'),Line2D([],[],color='#bc4b23',lw=2,label='High preparation'),Line2D([],[],color='black',lw=2,label='Moving geometry'),Line2D([],[],color='black',ls='--',label='Frozen geometry')],loc='lower center',ncol=4,bbox_to_anchor=(.5,.035),frameon=False)
fig.text(.5,.012,'Fine timestep; three independent histories. At t=6 the ramp retains 40.6% coupling. No endpoint-stability claim.',ha='center',fontsize=9)
fig.tight_layout(rect=[0,.085,1,.95])
fig.savefig(out/'moving-neighbors-short-window.png',dpi=160)
fig.savefig(out/'moving-neighbors-short-window.svg')
