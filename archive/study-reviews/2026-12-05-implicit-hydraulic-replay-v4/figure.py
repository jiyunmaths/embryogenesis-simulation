"""Plot maintenance and full-state refinement without selecting only endpoint errors."""
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
p=Path(__file__).resolve().parent
fig,axes=plt.subplots(1,3,figsize=(13,3.7),layout='constrained')
branches=[p/f'BDF-{h:g}-{f:g}-48' for h,f in ((.01,1),(.005,1),(.0025,1),(.005,.1))]
for folder in branches:
 x=json.loads((folder/'summary.json').read_text())
 z={r['t']:r for r in x['samples']};t=sorted(z)
 axes[0].plot(t,[100*z[a]['share'] for a in t],label=f"h≤{x['max_step']:g}, tol×{x['factor']:g}")
axes[0].axhline(80,color='black',ls='--',lw=1)
axes[0].set(xlabel='Replay time',ylabel='Dominant cavity share (%)',title='Same cavity, all sampled times')
axes[0].legend(fontsize=7)
for k in range(10):
 with np.load(branches[1]/f'interval-{k:02d}.npz') as a,np.load(branches[3]/f'interval-{k:02d}.npz') as b:
  t=a['time'];d=abs(a['fluid']-b['fluid']).max(axis=1)
  for j,color in enumerate(('tab:blue','tab:orange')):
   axes[1].semilogy(t,np.maximum(d[:,j],1e-16),color=color,label=('Water','Salt')[j] if k==0 else None)
  axes[2].semilogy(t,np.maximum(abs(a['film']-b['film']).max(axis=(1,2),initial=0),1e-16),color='tab:green',label='Film amounts' if k==0 else None)
  axes[2].semilogy(t,np.maximum(abs(a['lifts']-b['lifts']).max(axis=1,initial=0),1e-16),color='tab:purple',label='Native lifts' if k==0 else None)
for ax in axes[1:]:
 ax.axhline(1e-6,color='black',ls='--',lw=1);ax.legend(fontsize=8);ax.set(xlabel='Replay time',ylabel='Maximum absolute difference')
axes[1].set_title('Tenfold tighter tolerances: owned amounts')
axes[2].set_title('Film and auxiliary lift comparison')
fig.savefig(p/'implicit-refinement.png',dpi=180)
fig.savefig(p/'implicit-refinement.svg')
