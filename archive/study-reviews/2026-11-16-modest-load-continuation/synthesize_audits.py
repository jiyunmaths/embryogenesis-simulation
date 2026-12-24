"""Bind three watcher reports and the concurrent fine-loaded report to producer evidence."""
import hashlib,json,sys
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent;root=Path(sys.argv[1]);data=json.loads((root/'result.json').read_text()); sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest();checks={}; rows={}
checks['producer_pass']=bool(data['passed'] and len(data['cases'])==4)
checks['producer_sources_match']=bool(data['pins_before']==data['pins_after'] and all(Path(p).is_file() and sha(p)==h for p,h in data['pins_before'].items()))
for label,rec in sorted(data['cases'].items()):
 p=here/('case-'+label+'.json') if label!='load1_dt16384' else here/'parallel/load1_dt16384-audit.json';r=json.loads(p.read_text()); ar=root/(label+'.npz');rr=root/(label+'.json')
 if label=='load1_dt16384':
  auth=bool(r['pins_unchanged'] and all(Path(k).is_file() and sha(k)==v for k,v in r['source_hashes'].items()) and r['source_hashes'].get(str(ar))==sha(ar) and r['source_hashes'].get(str(rr))==sha(rr))
 else:
  auth=r['signature']=={'auditor':sha(here/'independent_audit.py'),'array':sha(ar),'record':sha(rr)}
 checks[label+'_audit_signature']=bool(auth and sha(ar)==rec['sha256']);checks[label+'_checks']=not r['errors'];rows[label]={k:v for k,v in r.items() if k not in ('signature','source_hashes')}
for load in (0,1):
 with np.load(root/f'load{load}_dt8192.npz') as a,np.load(root/f'load{load}_dt16384.npz') as b:
  d=float(np.max(abs(a['x'][-1]-b['x'][-1])));checks[f'load{load}_refinement']=bool(d<=1e-5 and abs(d-data['comparison'][str(load)]['endpoint_inf'])<=1e-12)
out={'passed':all(checks.values()),'checks':checks,'cases':rows,'producer_result_sha256':sha(root/'result.json'),'scope':'All saved clocks, energies, work, midpoint dissipation and reaction/multiplier equality; stored physical checks at all steps; independent forces, retractions and embedding sampled at stride 16, boundaries and any reaction <=2. No continuous-time event certificate, topology transition or equilibrium inference.'}
(here/'independent-audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':out['passed'],'checks':checks},indent=2));sys.exit(not out['passed'])
