"""Describe saved fine-clock trajectories without changing scientific outputs."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path('output/studies/fresh-zygote-maintenance');HERE=Path(__file__).resolve().parent
BRANCHES=['off','tension_adhesion','polarity','full']
LABELS=['Activity feedback off','Tension + adhesion','Polarity tension','Full coupling']
COLORS=['#2563eb','#555b66','#d97706','#15803d']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
fig,axes=plt.subplots(3,3,figsize=(13,9),sharex=True)
summary=[]
for col,seed in enumerate([1101,1102,1103]):
 for branch,label,color in zip(BRANCHES,LABELS,COLORS):
  rows=json.loads((ROOT/f'h{seed}_{branch}_fine/gpu-history.json').read_text())
  time=np.array([x['time'] for x in rows]);u=np.array([x['chemistry'] for x in rows]);v=np.array([x['volumes'] for x in rows]);delta=np.array([x['delta'] for x in rows]);sd=np.log(u[:,0]).std(axis=1)
  g=np.triu(v[:,:,None]*delta,1).sum(axis=(1,2));modes=np.array([x['frozen_uniform_unstable_modes'] for x in rows]);zeros=np.flatnonzero(modes==0)
  axes[0,col].plot(time,sd,color=color,label=label,lw=1.8)
  axes[1,col].step(time,modes,where='post',color=color,lw=1.5)
  axes[2,col].plot(time,g/g[0],color=color,lw=1.8)
  summary.append(dict(history=seed,branch=branch,minimum_contrast=float(sd.min()),final_contrast=float(sd[-1]),initial_contrast=float(sd[0]),late_min_contrast=float(sd[time>=234-1e-9].min()),conductance_decline_percent=float(100*(1-g[-1]/g[0])),initial_modes=int(modes[0]),final_modes=int(modes[-1]),first_zero_mode_time=float(time[zeros[0]]) if len(zeros) else None,zero_modes_through_end=bool((modes[zeros[0]:]==0).all()) if len(zeros) else False,final_uniform_growth=rows[-1]['frozen_uniform_max_growth'],initial_axis_ratio=rows[0]['axis_ratio'],final_axis_ratio=rows[-1]['axis_ratio'],axis_relative_change_percent=100*(rows[-1]['axis_ratio']/rows[0]['axis_ratio']-1)))
 axes[0,col].set_title(f'History {seed}',pad=10);axes[0,col].set_ylim(0,2);axes[0,col].axhline(.1,color='#64748b',ls=':',lw=1)
 axes[1,col].set_ylim(-.3,6.4);axes[1,col].set_yticks([0,2,4,6]);axes[1,col].axhline(0,color='#64748b',ls=':',lw=1)
 axes[2,col].set_ylim(.55,1.03);axes[2,col].set_xlabel('Model time')
 for ax in axes[:,col]:
  ax.set_xlim(78,258);ax.set_xticks([78,114,150,186,222,258]);ax.axvspan(234,258,color='#64748b',alpha=.07);ax.grid(axis='y',alpha=.18)
axes[0,0].set_ylabel('Chemical contrast: SD(ln activator)');axes[1,0].set_ylabel('Growing frozen-uniform modes');axes[2,0].set_ylabel('Conductance / value at t = 78')
fig.suptitle('Developed chemical differences persist as the contact network changes',fontsize=15,y=.99)
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',ncol=4,bbox_to_anchor=(.5,.955),frameon=False)
fig.subplots_adjust(top=.86,bottom=.12,left=.08,right=.98,hspace=.22,wspace=.25)
fig.text(.5,.025,'Three independent histories; four nested contexts; finer timestep 0.001875. Shading: final 24-unit window.\nMode counts concern small perturbations around uniform chemistry on frozen networks, not stability of the moving pattern.\nPersistent contrast does not establish stable cell identities or frozen-endpoint bistability.',ha='center',fontsize=9,color='#475569')
fig.savefig(HERE/'maintenance.png',dpi=180);fig.savefig(HERE/'maintenance.svg')
(HERE/'descriptive_fine_results.json').write_text(json.dumps(summary,indent=2)+'\n')
print('Saved maintenance plot and descriptive measurements')
