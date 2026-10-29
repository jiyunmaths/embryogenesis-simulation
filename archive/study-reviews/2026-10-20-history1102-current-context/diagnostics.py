"""Exploratory current-environment contrasts and baseline retention."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid
root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/history1102-current-context');out=Path(__file__).parent
read=lambda p:json.loads(p.read_text())
rms=lambda w,t:float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))

p=read(root/'protocol.json')
for f in root.glob('*-registered.json'):
 j=read(f)
 if j['stage']=='wait':
  assert j==next(x for x in p['jobs'] if x['key']==j['key'])
 else:
  expected=root/f"h1102_low_{j['state']}_wait_{j['level']}"/'final.npz'
  assert Path(j['donor'])==expected
  original=next(x for x in p['jobs'] if (x['state'],x['level'])==(j['state'],j['level']))
  assert j['cell_id']==original['cell_id'] and j['dose']==original['dose']

waves={};endpoints=[];records=[]
for context in ['low','high']:
 for level in ['fine','refined']:
  for state in ['low','high']:
   key=f'h1102_{context}_{state}_control_{level}';j=read(root/key/'result.json')['job'];c=j['cell'];h=read(root/key/'history.json');cu=np.array([x['chemistry'] for x in h]);cv=np.array([x['volumes'] for x in h]);t=np.array([x['elapsed'] for x in h])
   endpoints.append(dict(context=context,state=state,level=level,initial=cu[0,:,c].tolist(),final=cu[-1,:,c].tolist()))
   for label in ['minus','plus']:
    key=f'h1102_{context}_{state}_{label}_{level}';j=read(root/key/'result.json')['job'];h=read(root/key/'history.json');u=np.array([x['chemistry'] for x in h]);v=np.array([x['volumes'] for x in h]);waves[context,state,label,level]=(u[:,:,c]*v[:,c,None]-cu[:,:,c]*cv[:,c,None])/abs(j['pulse_amount'])
for label in ['minus','plus']:
 for effect in ['state_in_low','state_in_high','context_at_low','context_at_high','interaction']:
  e={}
  for level in ['fine','refined']:
   w=lambda c,s:waves[c,s,label,level]
   e[level]={'state_in_low':w('low','high')-w('low','low'),'state_in_high':w('high','high')-w('high','low'),'context_at_low':w('high','low')-w('low','low'),'context_at_high':w('high','high')-w('low','high'),'interaction':w('high','high')-w('high','low')-w('low','high')+w('low','low')}[effect]
  for lo,hi in [(0,6),(0,24),(6,24)]:
   k=(t>=lo)&(t<=hi);tt=t[k];d={l:rms(x[k],tt) for l,x in e.items()};threshold=max(.01,5*rms((e['fine']-e['refined'])[k],tt))
   records.append(dict(label=label,effect=effect,window=[lo,hi],distances=d,threshold=threshold,resolved=d['refined']>threshold,clocks_agree=(d['fine']>threshold)==(d['refined']>threshold)))
(out/'diagnostics.json').write_text(json.dumps(dict(exploratory=True,history=1102,contrasts=records,endpoints=endpoints),indent=2)+'\n')
for x in records:
 if x['label']=='plus' and (x['window']==[0,6] or x['window']==[6,24] and x['effect'].startswith('state')):print(x)
for x in endpoints:
 if x['level']=='refined':print(x)
