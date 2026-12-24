"""Post-registration supplemental independent-clock no-load DOP853 check."""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_ivp
from benchmarks.deformable_gap_midpoint import make_model
import independent_audit as a
ROOT=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/deformable-gap-midpoint-v1')
HERE=Path(__file__).resolve().parent
rows={}
for n in (16,32):
 model,x,cells,patch,target=make_model(n);refs=[]
 for rtol,atol in ((1e-10,1e-12),(1e-11,1e-13)):
  def rhs(t,y):return model.solve(y.reshape(x.shape),0.,0.,True)['velocity'][:-1]
  sol=solve_ivp(rhs,(0,a.H),x.ravel(),method='DOP853',rtol=rtol,atol=atol)
  if not sol.success:raise RuntimeError(sol.message)
  end=sol.y[:,-1].reshape(x.shape);v=np.array([a.s.volume(end,c) for c in cells]);refs.append((end,int(sol.nfev),float(np.max(abs(v/target-1)))))
 with np.load(ROOT/f'load0_n{n}_dt32768.npz') as z:mid=z['x'][-1]
 rows[str(n)]={'tolerances':[[1e-10,1e-12],[1e-11,1e-13]],'nfev':[refs[0][1],refs[1][1]],'reference_pair_difference':float(np.max(abs(refs[0][0]-refs[1][0]))),'fine_midpoint_difference':float(np.max(abs(mid-refs[1][0]))),'relative_volume_errors':[refs[0][2],refs[1][2]],'array_sha256':a.sha(ROOT/f'load0_n{n}_dt32768.npz')}
out={'cases':rows,'diagnostic_sha256':a.sha(__file__),'auditor_sha256':a.sha(a.__file__),'scope':'post-registration supplemental DOP853, shared continuous RHS, no detachment'}
(HERE/'no-load-reference.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
