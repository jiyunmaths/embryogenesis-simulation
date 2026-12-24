"""Provisional pilot measurements; never a qualification or identity claim."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/fresh-regulatory-pilot')
OUT=Path(__file__).resolve().parent
read=lambda p:json.loads(Path(p).read_text())
hist={clock:read(ROOT/f'h1201_control_{clock}'/'history.json') for clock in ('fine','refined')}
last=read(ROOT/'h1201_control_refined'/'mechanical-events.json')[-1]['time']
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
fig.suptitle('Fresh regulatory pilot: history 1201, feedback off\nProvisional observations — independent chemistry check FAILED',fontsize=15)
for clock,style,color in [('fine','--','#999999'),('refined','-','#176c8c')]:
 h=hist[clock];t=[x['time'] for x in h]
 ax[0,0].plot(t,[x['log_N_sd'] for x in h],style,color=color,label=clock)
ax[0,0].set(title='Chemical differences grow',ylabel='SD(log N)');ax[0,0].legend()
h=hist['refined'];t=[x['time'] for x in h]
for code,label,color in [(1,'N-high','#a6445e'),(-1,'G-high','#277d9b'),(0,'Intermediate','#999999')]:
 ax[0,1].plot(t,[x['profiles']['0.2/0.8'].count(code) for x in h],label=label,color=color)
ax[0,1].set(title='Resolved profiles appear after division ends',ylabel='Cells (primary 0.2 / 0.8 thresholds)')
ax[0,1].legend(loc='upper left',fontsize=9)
ax[1,0].plot(t,[x['moran'] for x in h],label='All contacts',color='#73528d')
ax[1,0].plot(t,[x['moran_without_sisters'] for x in h],label='Sister contacts excluded',color='#298371')
ax[1,0].axhline(0,color='#777777',lw=.8)
ax[1,0].set(title='Weak clustering depends on sister contacts',ylabel="Contact-weighted Moran's I")
ax[1,0].legend(fontsize=9)
for a in (ax[0,0],ax[0,1],ax[1,0]):
 a.axvspan(0,last,color='#dddddd',alpha=.28)
 a.axvline(last,color='#555555',ls=':',lw=1)
 a.set(xlabel='Model time',xlim=(0,24));a.grid(alpha=.18)
ax[0,0].text(last+.25,.12,'Last division\nt = 15.35',fontsize=9,transform=ax[0,0].get_xaxis_transform())
values=[];labels=[]
for clock in ('fine','refined'):
 for tol in ('original','tighter'):
  values.append(read(ROOT/f'h1201_control_{clock}'/'reference'/tol/'result.json')['solver_log'])
  labels.append(clock+'\n'+tol)
a=ax[1,1];a.bar(np.arange(4),values,color=['#a45b57','#ca918c']*2)
a.axhline(1e-5,color='#111111',ls='--',label='Registered limit: 1e-5')
a.set(yscale='log',title='Both reference tolerances miss the solver gate',ylabel='Maximum |log(Radau / BDF)|',xticks=np.arange(4),xticklabels=labels)
a.legend(fontsize=9);a.grid(axis='y',alpha=.18)
fig.savefig(OUT/'pilot-review.png',dpi=150)
