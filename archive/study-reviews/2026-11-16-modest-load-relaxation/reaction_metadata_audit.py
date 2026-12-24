"""Check recorded endpoint/stage reactions against saved KKT multipliers."""
import hashlib,json,sys
from pathlib import Path
import numpy as np
root=Path(sys.argv[1]);rows=[]
for p in sorted(root.glob('load*_dt*.npz')):
 with np.load(p) as z:
  a=float(np.max(abs(z['reaction']-z['multipliers'][:,-1])));b=float(np.max(abs(z['mid_reaction']-z['mid_multipliers'][:,-1])));minimum=float(min(z['reaction'].min(),z['mid_reaction'].min()))
  rows.append(dict(name=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),endpoint_difference=a,midpoint_difference=b,minimum_sampled_reaction=minimum))
out=dict(passed=len(rows)==4 and all(max(r['endpoint_difference'],r['midpoint_difference'])<=1e-12 for r in rows),cases=rows,scope='Equality to saved KKT multiplier only; no continuous-time event guarantee.')
Path(__file__).with_name('reaction-metadata-audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2));sys.exit(not out['passed'])
