"""Read saved completed intervals only; never label them full qualification."""
import json
from pathlib import Path
import numpy as np
P=Path(__file__).resolve().parent
folders=[P/f'BDF-{h:g}-{f:g}-48' for h,f in ((.01,1),(.005,1),(.0025,1),(.005,.1))]
branches=[]
for folder in folders:
 status=json.loads((folder/'progress.json').read_text()) if (folder/'progress.json').exists() else {'state':'not_started'}
 if (folder/'samples.json').exists():
  samples=json.loads((folder/'samples.json').read_text());status['minimum_share']=min(x['share'] for x in samples);status['last_share']=samples[-1]['share']
 status['branch']=folder.name;branches.append(status)
comparisons=[]
for i,j in ((0,1),(1,2),(1,3),(2,3)):
 a,b=folders[i],folders[j];files=sorted(set(x.name for x in a.glob('interval-*.npz'))&set(x.name for x in b.glob('interval-*.npz')))
 water=np.zeros(2);film=np.zeros(2);bulk=np.zeros(2);lift=0.;ledger=0.
 for file in files:
  with np.load(a/file) as x,np.load(b/file) as y:
   for key in ('time','pairs','film_keys','lift_keys'):np.testing.assert_array_equal(x[key],y[key])
   water=np.maximum(water,abs(x['fluid']-y['fluid']).max(axis=(0,1)));bulk=np.maximum(bulk,abs(x['bulk']-y['bulk']).max(axis=(0,1)))
   film=np.maximum(film,abs(x['film']-y['film']).max(axis=(0,1),initial=0))
   lift=max(lift,float(abs(x['lifts']-y['lifts']).max(initial=0)));ledger=max(ledger,float(abs(x['ledgers']-y['ledgers']).max(initial=0)))
 comparisons.append(dict(a=a.name,b=b.name,intervals=len(files),last_verified_time=43.+.5*len(files),owned=water.tolist(),bulk=bulk.tolist(),film=film.tolist(),lift=lift,ledger=ledger))
result=dict(state='partial',full_t48_qualification=False,branches=branches,comparisons=comparisons)
(P/'interim.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
