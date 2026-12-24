"""Gate the repair on the exact restart that defeated the predecessor."""
from argparse import ArgumentParser
from unittest.mock import patch
import numpy as np
import run as r

p=ArgumentParser();p.add_argument('--method',default='BDF');p.add_argument('--end',type=float,default=45.);p.add_argument('--factor',type=float,default=1.);p.add_argument('--checkpoint',default='restart-44.5.pkl');args=p.parse_args()
(r.HERE/f'local-{args.method}.json').unlink(missing_ok=True)
b,m,geo,f,s,g=r.setup(r.HERE/args.checkpoint)
x=r.System(m,g,f,s,b['frames'][0]);x.end=args.end
y=x.initial.copy();F=x.evaluate(x.start,y,False);J=x.jacobian(x.start,y)
for i in np.flatnonzero(x.dry):
 ix=2*x.n+2*i
 assert J[ix,ix]==0.,(i,J[ix,ix])
 for perturb in (1e-15,1e-13,1e-11):
  probe=y.copy();probe[ix]=perturb
  np.testing.assert_array_equal(x.evaluate(x.start,probe,False),F)
print('dry tangent gate passed',np.flatnonzero(x.dry).tolist(),flush=True)
with patch.object(r.law.persistent.moving.solver.base.EdgeNetwork,'solve_group',r.law.persistent.moving.volume_constraint):
 z=r.solve(x,args.method,.005,args.factor)
 print('local solve',args.method,z.success,z.message,'last',z.t[-1],flush=True)
 if not z.success:
  r.common.write(r.HERE/f'local-{args.method}.json',dict(complete=False,message=z.message,last=float(z.t[-1])))
  raise RuntimeError(z.message)
 observations=np.round(np.arange(44.5,args.end+.0001,.005),9)
 observed=z.sol(observations)
 times=np.r_[z.t,observations];states=np.column_stack((z.accepted_y,observed))
 order=np.argsort(times,kind='stable');times=times[order];states=states[:,order]
 minimum=np.inf;min_clear=np.inf;bulk_min=np.full(2,np.inf)
 for j,t in enumerate(times):
  state=states[:,j];x.evaluate(t,state);rec=x.validate_native(t,state)
  owned=state[:2*x.n].reshape(x.n,2)
  bank=state[2*x.n:x.core].reshape(x.mfilm,2)
  bulk=owned-r.law.engine.sparse.owners(g.edge[x.edges],bank,x.n)
  bulk_min=np.minimum(bulk_min,bulk.min(axis=0))
  row=m.record.individual(g,float(t),owned[:,0],rec[0],rec[2],rec[0]>=.001)
  minimum=min(minimum,row['share']);min_clear=min(min_clear,row['clearance'])
 last=z.y[:,-1];fluid=last[:2*x.n].reshape(x.n,2)
 ledgers=last[x.ledger_start:]
 budget=fluid.sum(axis=0)-f.sum(axis=0)-ledgers[:2]-ledgers[2:4]
 film=last[2*x.n:x.core].reshape(x.mfilm,2)
 bank_error=film[:,0].sum()-y[2*x.n:x.core:2].sum()-ledgers[4]+ledgers[5]
 assert abs(budget).max()<1e-9 and abs(bank_error)<1e-10
 assert bulk_min.min()>-1e-9*args.factor
 assert states[:2*x.n].min()>-1e-9*args.factor
 assert states[2*x.n:x.core].min(initial=0.)>=-1e-12*args.factor
 np.savez_compressed(r.HERE/f'local-{args.method}.npz',time=observations,state=observed,endpoint=last)
 assert minimum>=.8 and min_clear>=.01
 r.common.write(r.HERE/f'local-{args.method}.json',dict(complete=True,minimum_share=minimum,
  minimum_clearance=min_clear,budget=budget.tolist(),film_budget=float(bank_error),native_storage=x.max_storage,
  minimum_bulk=bulk_min.tolist(),nfev=z.nfev,njev=z.njev,accepted_steps=len(z.t)-1,
  closing_events=x.emptying_events,opening_events=x.opening_events,
  maximum_geometry_extension=x.max_geometry_extension,runner_sha256=r.RUN_SHA,factor=args.factor,checkpoint=args.checkpoint))
 print('local gates passed',minimum,budget,bank_error,flush=True)
