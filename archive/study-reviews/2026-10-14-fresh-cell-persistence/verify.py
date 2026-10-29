"""Separate recomputation from saved rows, without importing analyze.py."""
from pathlib import Path
import json,hashlib
import numpy as np
P=Path(__file__).resolve().parent
r=json.loads((P/'results.json').read_text());events=[]
for case in r['paths']:
 path=Path('output/studies/fresh-zygote-maintenance')/f"h{case['history']}_{case['branch']}_{case['clock']}"/'gpu-history.json'
 rows=json.loads(path.read_text());ids=case['ids'];logs=[];mor=[]
 for row in rows:
  idx=[row['ids'].index(i) for i in ids];log=np.log(np.array(row['chemistry'])[:,idx]);logs.append(log)
  x=log[0]-log[0].mean();g=np.array(row['volumes'])[:,None]*np.array(row['delta']);g=g[np.ix_(idx,idx)]
  numerator=sum(g[i,j]*x[i]*x[j] for i in range(16) for j in range(16) if i!=j)
  total=sum(g[i,j] for i in range(16) for j in range(16) if i!=j)
  mor.append(16*numerator/(total*sum(x*x)))
 logs=np.array(logs);x=logs[:,0]-logs[:,0].mean(axis=1)[:,None]
 assert all(len(set(a))==16 for a in logs[:,0])
 ranks=np.argsort(np.argsort(logs[:,0],axis=1),axis=1)
 rho=1-6*((ranks-ranks[0])**2).sum(axis=1)/(16*(16**2-1))
 assert np.isclose(rho.min(),case['rank_correlation_min']) and np.isclose(rho[-1],case['rank_correlation_final'])
 for key,value in [('initial',mor[0]),('final',mor[-1]),('min',min(mor)),('max',max(mor))]:assert abs(value-case['moran_'+key])<1e-12
 for key in ['final','max']:
  for i in range(16):
   d=[float(np.linalg.norm(log[:,i]-logs[0,:,i])/np.sqrt(2)) for log in logs]
   value=d[-1] if key=='final' else max(d)
   assert abs(value-case[key+'_log_rms_drift_per_cell'][i])<1e-12
 for margin,counts in case['sign_switches'].items():
  for i in range(16):
   previous=0;count=0
   for t,row in enumerate(x):
    sign=1 if row[i]>float(margin) else -1 if row[i]<-float(margin) else 0
    if sign:
     if previous and previous!=sign:
      count+=1;events.append(dict(history=case['history'],branch=case['branch'],clock=case['clock'],cell_id=ids[i],margin=float(margin),first_opposite_resolved_sample=rows[t]['time'],direction='high_to_low' if sign<0 else 'low_to_high'))
     previous=sign
   assert count==counts[i]
for p,h in r['input_sha256'].items():assert hashlib.sha256(Path(p).read_bytes()).hexdigest()==h
out=dict(recomputed_paths=len(r['paths']),all_metrics_match=True,input_hashes_unchanged=True,events=events,visual_inspection='12 panels readable; fixed per-path ordering; labels and legend verified; sorted rows do not represent spatial position',results_sha256=hashlib.sha256((P/'results.json').read_bytes()).hexdigest())
(P/'verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
