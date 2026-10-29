import json,hashlib
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid
base=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies');out=Path(__file__).parent
read=lambda p:json.loads(p.read_text())
rms=lambda w,t:float(np.sqrt(trapezoid(np.mean(w*w,axis=1),t)/(t[-1]-t[0])))

a=read(Path('docs/current_context_response_assessment.json'))
hashfile=lambda f:hashlib.sha256(Path(f).read_bytes()).hexdigest()
assert hashfile(a['review_path'])==a['review_sha256']
review=read(Path(a['review_path']))
oldp=read(base/'current-context-response'/'protocol.json');newp=read(base/'reciprocal-current-context-response'/'protocol.json')
for j in oldp['jobs']:
 for name in ['history.json','result.json']:
  f=base/'current-context-response'/j['key']/name
  assert hashfile(f)==review['evidence_sha256'][str(f.resolve())]
 other=next(k for k in newp['jobs'] if (k['seed'],k['state'],k['level'],k['sign'])==(j['seed'],j['state'],j['level'],j['sign']))
 assert j['donor_sha256']==other['donor_sha256'] and j['dose']==other['dose'] and j['cell_id']==other['cell_id']

records=[];endpoints=[];shams=[]
for seed in [1101,1103]:
 waves={}
 for context,folder in [('low','current-context-response'),('high','reciprocal-current-context-response')]:
  root=base/folder;p=read(root/'protocol.json')
  for level in ['fine','refined']:
   for state in ['low','high']:
    key=f'h{seed}_{context}_{state}_control_{level}';hc=read(root/key/'history.json');j=read(root/key/'result.json')['job'];cell=j['cell'];cu=np.array([h['chemistry'] for h in hc]);cv=np.array([h['volumes'] for h in hc]);t=np.array([h['elapsed'] for h in hc])
    endpoints.append(dict(history=seed,context=context,level=level,state=state,initial=cu[0,:,cell].tolist(),final=cu[-1,:,cell].tolist()))
    for label in ['minus','plus']:
     k=f'h{seed}_{context}_{state}_{label}_{level}';h=read(root/k/'history.json');job=read(root/k/'result.json')['job'];u=np.array([x['chemistry'] for x in h]);v=np.array([x['volumes'] for x in h]);waves[context,state,label,level]=(u[:,:,cell]*v[:,cell,None]-cu[:,:,cell]*cv[:,cell,None])/abs(job['pulse_amount'])
 for label in ['minus','plus']:
  for effect in ['state_in_low','state_in_high','context_at_low','context_at_high','interaction']:
   e={}
   for level in ['fine','refined']:
    w=lambda c,s:waves[c,s,label,level]
    e[level]={'state_in_low':w('low','high')-w('low','low'),'state_in_high':w('high','high')-w('high','low'),'context_at_low':w('high','low')-w('low','low'),'context_at_high':w('high','high')-w('low','high'),'interaction':w('high','high')-w('high','low')-w('low','high')+w('low','low')}[effect]
   for lo,hi in [(0,6),(0,24),(6,24)]:
    keep=(t>=lo)&(t<=hi);tt=t[keep];d={l:rms(x[keep],tt) for l,x in e.items()};threshold=max(.01,5*rms((e['fine']-e['refined'])[keep],tt));records.append(dict(history=seed,label=label,effect=effect,window=[lo,hi],distances=d,threshold=threshold,resolved=d['refined']>threshold,clocks_agree=(d['fine']>threshold)==(d['refined']>threshold)))
 root=base/'reciprocal-current-context-response';p=read(root/'protocol.json')
 for j in p['jobs']:
  if j['seed']!=seed or j['state']!='high':continue
  k=j['key'];oldkey=k.replace(f'h{seed}_high_',f'h{seed}_low_',1);old=Path(p['base'])/oldkey;new=root/k
  assert read(new/'history.json')==read(old/'history.json')
  with np.load(new/'chemistry.npz') as a,np.load(old/'chemistry.npz') as b:
   for field in a.files:np.testing.assert_array_equal(a[field],b[field])
  shams.append(dict(case=k,exact=True,new_seconds=read(new/'result.json')['seconds'],previous_seconds=read(old/'result.json')['seconds']))
(out/'diagnostics.json').write_text(json.dumps(dict(exploratory=True,contrasts=records,endpoints=endpoints,shams=shams),indent=2)+'\n')
for x in records:
 if x['window']==[0,6] and x['label']=='plus':print(x['history'],x['effect'],x['distances']['refined'],x['resolved'])
for x in endpoints:
 if x['context']=='high' and x['level']=='refined':print('endpoint',x)
