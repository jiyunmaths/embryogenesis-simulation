import importlib.util,json
from pathlib import Path
import numpy as np
repo=Path('/home/sji/Documents/Programming/Python/embryogenesis-simulation')
s=importlib.util.spec_from_file_location('recovery',repo/'archive/study-runs/2026-11-08-junction-defect-recovery/run.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
root=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/junction-defect-recovery-20261108')
out=repo/'archive/study-reviews/2026-11-08-junction-defect-recovery'
r=m.audit(root);old=m.read(root/'review.json')
assert {k:v for k,v in r.items() if k!='reviewed_utc'}=={k:v for k,v in old.items() if k!='reviewed_utc'}
m.write(out/'reproduced_review.json',r)
p=m.read(root/'protocol.json');c=p['config'];probes=[];regions=[];results=[]
for j in p['jobs']:
 d=root/'cases'/j['key'];result=m.read(d/'result.json');results.append(result)
 with np.load(d/'fields.npz') as f: u=f['p0020']
 probe=m.prior.prior.probe(u,dict(dx=result['dx'],dt=j['dt']),c);probes.append(dict(key=j['key'],**probe))
 assert max(probe['energy_error'],probe['force_error'],probe['field_error'])<=c['limits']['reference'] and probe['restart_error']==0
 if j['amplitude']==0:
  h=m.read(d/'history.json'); row=dict(job=j,regions={})
  for name in h[0]['map']['regions']:
   a=[x['map']['regions'][name] for x in h]
   row['regions'][name]=dict(minimum_slope=min(x['minimum_slope'] for x in a),maximum_growth=max(x['maximum_growth'] for x in a),initial=a[0],final=a[-1])
  regions.append(row)
summary=dict(status=m.read(root/'status.json'),audit_reproduced_exactly=True,pins=len(p['pins']),endpoint_probes=probes,sham_regions=regions,maximum_simplex_error=max(x['maximum_simplex_error'] for x in results),maximum_energy_increase=max(x['maximum_energy_increase'] for x in results))
m.write(out/'verification.json',summary)
print(json.dumps({k:v for k,v in summary.items() if k not in ['endpoint_probes','sham_regions','status']},indent=2))
for row in regions:
 print(row['job']['key'],json.dumps({n:{k:v for k,v in a.items() if k not in ['initial','final']} for n,a in row['regions'].items()}))
