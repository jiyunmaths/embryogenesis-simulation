"""Bounded diagnostic: change Newton derivatives only, keep physical rates fixed."""
from argparse import ArgumentParser
import pickle,time
from unittest.mock import patch
import numpy as np
from scipy.sparse import csc_matrix
import run as r
from restart import reconstruct

parser=ArgumentParser();parser.add_argument('--method',default='BDF');parser.add_argument('--strategy',choices=['original','relative','tangent','scaled'],default='tangent');parser.add_argument('--end',type=float,default=44.51);parser.add_argument('--fix-endpoint',action='store_true')
args=parser.parse_args();p=r.HERE/'restart-tight-44.5.pkl'
if not p.exists():
 b,m,geo,f,s,g,checks=reconstruct(r.HERE/'BDF-0.005-0.1-48',3)
 cp=dict(t=44.5,g=r.common.graph_pack(g),fluid=f,stress=s,motion=r.common.motion_pack(m))
 with p.open('wb') as out:pickle.dump(dict(checkpoint=cp,frames=b['frames'][3:]),out,protocol=5)
 r.common.write(r.HERE/'tight-reconstruction.json',dict(initial_errors=checks))
b,m,geo,f,s,g=r.setup(p);x=r.System(m,g,f,s,b['frames'][0]);x.end=args.end
OriginalEvaluate=r.System.evaluate
def bounded(self,*a,**kw):
 if self.calls>60000:raise RuntimeError('Bounded diagnostic evaluation limit')
 return OriginalEvaluate(self,*a,**kw)
r.System.evaluate=bounded
original=r.solve_ivp;counts=dict(jacobians=0,skipped=0)
OriginalPiece=r.TriangularPiece
class CheckedPiece(OriginalPiece):
 number=0
 def __init__(self,*a,**kw):
  type(self).number+=1
  if type(self).number>20:raise RuntimeError('Bounded event-restart limit')
  print('BEGIN PIECE',self.number,'at',a[1],flush=True)
  super().__init__(*a,**kw)
  if self.success:
   exact=self.accepted_y[:,-1]
   difference=float(abs(self.y[:,-1]-exact).max())
   print('PIECE',self.number,'start',self.start,'end',self.t[-1],
      'local_end',self.core.t[-1],'status',self.status,'endpoint_roundtrip',difference,flush=True)
   if args.fix_endpoint:self.y=exact[:,None].copy()
r.TriangularPiece=CheckedPiece
def solve(fun,span,z0,**kw):
 if args.strategy=='original':return original(fun,span,z0,**kw)
 if kw.get('method') in ('BDF','Radau'):
  scale=np.ones_like(z0)
  if args.strategy=='scaled':
   scale[:x.core]=np.where(z0[:x.core]!=0.,abs(z0[:x.core]),1e-30)
   physical=fun
   def fun(t,z):return physical(t,z*scale)/scale
   z0=z0/scale;kw['atol']=kw['atol']/scale
   events=[]
   for event in kw.get('events',[]):
    def wrapped(t,z,event=event):return event(t,z*scale)
    wrapped.direction=event.direction;wrapped.terminal=event.terminal;events.append(wrapped)
   kw['events']=events
  tol=kw['atol']
  def jac(t,z):
   counts['jacobians']+=1
   if x.calls>60000:raise RuntimeError('Bounded diagnostic evaluation limit')
   base=fun(t,z);A=np.zeros((len(z),len(z)))
   for j in range(len(z)):
    if args.strategy in ('tangent','scaled') and j<2*x.n and z[2*(j//2)]<=0. and base[2*(j//2)]==0. and x.mechanical_override[j//2]==0.:
     counts['skipped']+=1;continue
    h=np.sqrt(np.finfo(float).eps)*(abs(z[j]) if z[j]!=0 else (1. if args.strategy=='scaled' else tol[j]))
    h=max(h,np.nextafter(z[j],np.inf)-z[j])
    probe=z.copy();probe[j]+=h
    A[:,j]=(fun(t,probe)-base)/h
   return csc_matrix(A)
  kw['jac']=jac
  answer=original(fun,span,z0,**kw)
  if args.strategy=='scaled':
   answer.y*=scale[:,None]
   if answer.sol is not None:
    class Dense:
     def __init__(self,dense):self.dense=dense
     def __getattr__(self,key):return getattr(self.dense,key)
     def __call__(self,t):return self.dense(t)*(scale if np.ndim(t)==0 else scale[:,None])
    answer.sol=Dense(answer.sol)
   answer.y_events=[v*scale[None,:] if v.size else v for v in answer.y_events]
  return answer
 return original(fun,span,z0,**kw)
r.solve_ivp=solve
begin=time.monotonic()
with patch.object(r.law.persistent.moving.solver.base.EdgeNetwork,'solve_group',r.law.persistent.moving.volume_constraint):
 z=r.solve(x,args.method,.005,.1)
 print('RESULT',z.success,z.message,'last',z.t[-1],x.calls,counts,'seconds',time.monotonic()-begin,flush=True)
 if z.success:
  times=np.round(np.arange(44.5,args.end+.0001,.005),9);states=z.sol(times)
  for t,y in zip(np.r_[z.t,times],np.column_stack((z.accepted_y,states)).T):x.evaluate(t,y);x.validate_native(t,y)
  np.savez_compressed(r.HERE/f'tight-{args.strategy}-{args.method}.npz',time=times,state=states,endpoint=z.y[:,-1])
 r.common.write(r.HERE/f'tight-{args.strategy}-{args.method}.json',dict(complete=bool(z.success),last=float(z.t[-1]),message=z.message,
  calls=x.calls,counts=counts,elapsed=time.monotonic()-begin,native_storage=x.max_storage,maximum_geometry_extension=x.max_geometry_extension))
