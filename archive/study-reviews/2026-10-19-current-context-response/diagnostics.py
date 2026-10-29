"""Exploratory endpoint and late-window diagnostics; not preregistered endpoints."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
r=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/current-context-response');out=Path(__file__).parent
read=lambda p:json.loads(p.read_text())
p=read(r/'protocol.json');reports=[];fig,axes=plt.subplots(2,2,figsize=(10,6),constrained_layout=True)
for col,seed in enumerate([1101,1103]):
 for level in ['fine','refined']:
  controls={}
  for state in ['low','high']:
   key=f'h{seed}_low_{state}_control_{level}';j=next(j for j in p['jobs'] if j['key']==key);cell=j['cell'];h=read(r/key/'history.json');t=np.array([x['elapsed'] for x in h]);u=np.array([x['chemistry'] for x in h]);v=np.array([x['volumes'] for x in h]);controls[state]=(u,v)
   if level=='refined':axes[0,col].plot(t,u[:,0,cell],label=state)
  separation=np.log(controls['high'][0][-1,:,cell]/controls['low'][0][-1,:,cell])
  for label in ['minus','plus']:
   waves=[]
   for state in ['low','high']:
    key=f'h{seed}_low_{state}_{label}_{level}';j=next(j for j in p['jobs'] if j['key']==key);h=read(r/key/'history.json');u=np.array([x['chemistry'] for x in h]);v=np.array([x['volumes'] for x in h]);cu,cv=controls[state];waves.append((u[:,:,cell]*v[:,cell,None]-cu[:,:,cell]*cv[:,cell,None])/abs(j['pulse_amount']))
   effect=waves[1]-waves[0];mask=t>=6;late=float(np.sqrt(np.trapezoid(np.mean(effect[mask]**2,axis=1),t[mask])/18))
   reports.append(dict(history=seed,level=level,label=label,late_6_24_rms=late,final_response_difference=effect[-1].tolist(),control_endpoint_log_separation=separation.tolist()))
   if level=='refined':axes[1,col].plot(t,np.sqrt(np.mean(effect**2,axis=1)),label=label)
 axes[0,col].set(title=f'History {seed}: unpulsed states',ylabel='Target activator (log scale)',yscale='log');axes[0,col].legend()
 axes[1,col].set(title='Difference in dose response',xlabel='Elapsed simulation time',ylabel='Normalized difference magnitude');axes[1,col].legend()
fig.savefig(out/'response-and-retention.png',dpi=180)
(out/'diagnostics.json').write_text(json.dumps(dict(exploratory=True,records=reports),indent=2)+'\n')
