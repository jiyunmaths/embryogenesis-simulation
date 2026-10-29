import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/native-development-response');O=Path(__file__).parent
read=lambda p:json.loads(p.read_text())
fig,ax=plt.subplots(2,3,figsize=(14,7),constrained_layout=True)
for col,seed in enumerate([1101,1102,1103]):
 for context,ls in [('low','-'),('high','--')]:
  waves=[]
  for state,color in [('low','tab:blue'),('high','tab:orange')]:
   k=f'h{seed}_{context}_{state}_control_refined';h=read(R/k/'history.json');j=read(R/k/'result.json')['job'];c=j['cell'];t=np.array([x['elapsed'] for x in h]);cu=np.array([x['chemistry'] for x in h]);cv=np.array([x['volumes'] for x in h]);ax[0,col].plot(t,cu[:,0,c],ls=ls,color=color,label=f'{state} state / {context} position')
   k=f'h{seed}_{context}_{state}_plus_refined';h=read(R/k/'history.json');j=read(R/k/'result.json')['job'];u=np.array([x['chemistry'] for x in h]);v=np.array([x['volumes'] for x in h]);waves.append((u[:,:,c]*v[:,c,None]-cu[:,:,c]*cv[:,c,None])/abs(j['pulse_amount']))
  effect=waves[1]-waves[0];ax[1,col].plot(t,np.sqrt(np.mean(effect**2,axis=1)),ls=ls,label=f'{context} recipient position')
 ax[0,col].set(title=f'History {seed}: unpulsed states',yscale='log',ylabel='Target activator');ax[0,col].legend(fontsize=8)
 ax[1,col].set(title='State-response difference: positive pulse',xlabel='Elapsed model time',ylabel='Normalized difference magnitude');ax[1,col].legend(fontsize=8)
fig.savefig(O/'native-state-responses.png',dpi=170)
