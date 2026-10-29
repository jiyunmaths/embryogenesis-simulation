from pathlib import Path
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path('archive/study-runs/2026-10-14-fresh-coupling-continuation');HERE=Path(__file__).resolve().parent
s=json.loads((ROOT/'summary.json').read_text());fig,axes=plt.subplots(1,3,figsize=(12,4.8),sharey=True)
for ax,h in zip(axes,[1101,1102,1103]):
 c=next(x for x in s['contexts'] if x['history']==h and x['branch']=='polarity' and x['level']=='fine' and x['arm']=='untouched' and x['key'].endswith('_0'));rows=[r for r in c['scan'] if r['scale']>0];scales=[r['scale'] for r in rows]
 for k in range(3):ax.plot(scales,[r['roots'][k]['state'][0] for r in rows],color='#2563eb' if k!=1 else '#64748b',ls='-' if k!=1 else '--',label='Stable equilibria' if k==0 else 'Unstable equilibrium' if k==1 else None)
 ts=[t for t in s['trials'] if t['context']==c['key'] and t['kind']=='withdraw-root0' and t['scale']>0]
 ax.scatter([t['scale'] for t in ts],[t['endpoint'][0] for t in ts],marker='v',s=65,color='#d97706',zorder=5,label='Endpoint after abrupt\nwithdrawal from original low state')
 ax.set_xscale('log');ax.set_yscale('log');ax.set_title(f'History {h}');ax.set_xlabel('Fraction of original transport coupling');ax.grid(alpha=.2);ax.set_xticks([1e-8,1e-6,1e-4,1e-2,1])
axes[0].set_ylabel('Equilibrium / final activator concentration');axes[0].legend(fontsize=7,loc='lower right')
fig.suptitle('A stable low branch can persist even when abrupt withdrawal loses the original state')
fig.tight_layout(rect=[0,.13,1,.92]);fig.text(.5,.025,'Preselected polarity/untouched contexts; fine endpoints. Neighbor concentrations remain clamped.\nAt exactly zero coupling (not on log axis), the only positive equilibrium is a=b=1; both sampled starts converge there.',ha='center',fontsize=9)
fig.savefig(HERE/'coupling-continuation.png',dpi=170);fig.savefig(HERE/'coupling-continuation.svg')
