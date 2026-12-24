"""Registered single-shell specialization of the production vertex mechanics."""
from __future__ import annotations
import argparse, hashlib, json, math
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull
from benchmarks.rim_force_metric_diagnostic import icosahedron, refine, SCALE
from embryo import vertex_doublet as base
from embryo import vertex_mechanics_fast as fast

PROTOCOL=Path('docs/smooth_shell_dynamic_refinement_protocol.md')
MAX_MEMORY=256*1024*1024

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def plain(v):
 if isinstance(v,dict): return {k:plain(w) for k,w in v.items()}
 if isinstance(v,(list,tuple)): return [plain(w) for w in v]
 if isinstance(v,np.ndarray):return v.tolist()
 if isinstance(v,np.generic):return v.item()
 return v

def convex(x,faces):
 """A nondegenerate oriented closed face complex equals a strictly convex hull."""
 try:
  h=ConvexHull(x)
  same=set(map(tuple,np.sort(h.simplices,axis=1)))==set(map(tuple,np.sort(faces,axis=1)))
  return bool(same and len(h.vertices)==len(x) and base._closed_oriented(faces) and np.isfinite(h.volume) and h.volume>0)
 except Exception:
  return False

class Shell(base.VertexDoublet):
 """Restrict inherited production force, projection and retraction to one free shell.

 Compiled surface, volume, metric and quality are the same kernels used by
 vertex_mechanics_fast; velocity() and retract_volumes() are inherited unchanged.
 The original step hardcodes volume1, so the same guarded step is specialized below.
 """
 def __init__(self,x,faces):
  self.initial_vertices=np.asarray(x,float).copy(); n=len(x)
  self.cell_faces=[base._faces(faces,n,'faces')]; self.physical_faces=self.cell_faces[0]
  if not base._closed_oriented(self.physical_faces):raise ValueError('not a closed oriented shell')
  self.gamma_medium=1.; self.mobility=.05
  self.volume_tolerance=2e-13; self.minimum_triangle_quality=.05
  self.minimum_area_scaled=1e-10; self.minimum_edge_scaled=1e-8
  self.maximum_backtracks=12;self.maximum_newton_iterations=10;self.maximum_newton_backtracks=12;self.armijo=1e-4
  self.target_volumes=self.volumes_and_gradients(x)[0]
  self.reference_length=(3*self.target_volumes[0]/(4*math.pi))**(1/3)
  if not self.quality(x)['passed']:raise ValueError('bad initial quality')
 def energy_gradient(self,x): return fast._surface(self._vertices(x),self.physical_faces,len(self.physical_faces),1.,1.)
 def volumes_and_gradients(self,x):
  v,g=fast._volume(self._vertices(x),self.physical_faces);return np.array([v]),np.array([g])
 def metric_weights(self,x):
  v=fast._weights(self._vertices(x),self.physical_faces)
  if np.any(v<=0) or not np.all(np.isfinite(v)):raise FloatingPointError('invalid friction')
  return v
 def quality(self,x):
  x=self._vertices(x);q,a,e=fast._quality(x,self.physical_faces);v,_=self.volumes_and_gradients(x)
  return dict(minimum_triangle_quality=float(q), minimum_area_scaled=float(a/self.reference_length**2),minimum_edge_scaled=float(e/self.reference_length), positive_signed_volumes=bool(np.all(v>0)), passed=bool(np.isfinite([q,a,e]).all() and q>=self.minimum_triangle_quality and a/self.reference_length**2>=self.minimum_area_scaled and e/self.reference_length>=self.minimum_edge_scaled and np.all(v>0)))
 def step(self,x,dt):
  if not self.quality(x)['passed']:raise FloatingPointError('bad start')
  vel,before=self.velocity(x); old=x[self.physical_faces];oldcross=np.cross(old[:,1]-old[:,0],old[:,2]-old[:,0]); attempts=[]
  for j in range(13):
   h=dt/2**j; attempt=dict(dt=h,accepted=False,reason='pending')
   try:
    pred=x+h*vel
    if not self.quality(pred)['passed']: raise FloatingPointError('predictor quality')
    y,projection=self.retract_volumes(pred)
    tri=y[self.physical_faces];cr=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
    if np.any(np.einsum('ij,ij->i',oldcross,cr)<=0):raise FloatingPointError('face rotation')
    energy,_=self.energy_gradient(y); tol=128*np.finfo(float).eps*max(1.,abs(before['energy']))
    if energy>before['energy']-self.armijo*h*before['dissipation_rate']+tol:raise FloatingPointError('armijo')
    loss=before['energy']-energy;predicted=h*before['dissipation_rate'];defect=abs(loss-predicted)
    budget=.01*max(abs(loss),abs(predicted))+tol
    if defect>budget:raise FloatingPointError('energy budget')
    if not convex(y,self.physical_faces):raise FloatingPointError('convex hull audit')
    attempt.update(accepted=True,reason='accepted');attempts.append(attempt)
    vol,_=self.volumes_and_gradients(y); quality=self.quality(y)
    return y,dict(requested_dt=float(dt),accepted_dt=float(h),backtracks=j,energy_before=before['energy'],energy_after=energy,dissipation_rate=before['dissipation_rate'],energy_budget_defect=defect,energy_budget_tolerance=budget,maximum_volume_rate=before['maximum_volume_rate'],maximum_speed=before['maximum_speed'],maximum_vertex_displacement=float(np.max(np.linalg.norm(y-x,axis=1))),maximum_volume_relative_error=float(np.max(np.abs(vol-self.target_volumes)/self.target_volumes)),projection=projection,quality=quality,attempts=attempts)
   except (FloatingPointError,ValueError,np.linalg.LinAlgError) as e:
    attempt['reason']=str(e);attempts.append(attempt)
  e=FloatingPointError('guarded shell step exhausted halvings');e.attempts=attempts;raise e

def metrics(x,faces):
 tri=x[faces];a=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)/2
 # Exact barycentric second moment: E[lambda_i^2]=1/6, E[lambda_i lambda_j]=1/12.
 sums=tri.sum(axis=1);mat=(np.einsum('f,fi,fj->ij',a,sums,sums)+np.einsum('f,fvi,fvj->ij',a,tri,tri))/12
 mat/=np.trace(mat)
 return dict(area=float(a.sum()),quadrupole=mat.tolist(),quadrupole_eigenvalues=np.linalg.eigvalsh(mat).tolist())

def mesh(level):
 x,c,i=icosahedron()
 for _ in range(level):x,c,i,_=refine(x,c,i,projected=True)
 faces=c[0];prevolume=base.signed_volume_gradient(x,faces)[0];scale=((4*math.pi/3)/prevolume)**(1/3);x=x*scale
 radial=np.linalg.norm(x/SCALE,axis=1);center=np.mean(x[faces],axis=1);center_radial=np.linalg.norm(center/SCALE,axis=1)
 return x,faces,dict(scale=scale,unscaled_polyhedral_volume=prevolume,max_vertex_radial_deviation=float(np.max(np.abs(radial-1))),max_centroid_radial_deviation=float(np.max(np.abs(center_radial-1))))

def path(x,f,dt,path):
 m=Shell(x,f);states=[x.copy()];records=[];clock=Fraction(0);issue=None;rejected=[];horizon=Fraction(1,128)
 if not convex(x,f):issue='initial convex hull audit failed'
 while clock<horizon and issue is None:
  if len(records)>=2048:issue='step cap';break
  if (len(states)+1)*x.nbytes>MAX_MEMORY:issue='frame memory cap';break
  req=min(dt,horizon-clock);request=float(req)
  if Fraction.from_float(request)>req:request=np.nextafter(request,0.)
  try:y,rec=m.step(states[-1],request)
  except (FloatingPointError,ValueError,np.linalg.LinAlgError) as e:issue=str(e);rejected=plain(getattr(e,'attempts',[]));break
  inc=Fraction.from_float(rec['accepted_dt'])
  if not 0<inc<=req:issue='invalid clock';break
  clock+=inc;records.append(plain(rec));states.append(y)
  if rec['accepted_dt']<1e-8:issue='minimum accepted dt';break
 with path.open('xb') as q:np.savez_compressed(q,states=np.asarray(states),faces=f,target_volumes=m.target_volumes,dt=np.array([r['accepted_dt'] for r in records]))
 e0=m.energy_gradient(x)[0]; e1=m.energy_gradient(states[-1])[0]
 gates=dict(completed=clock==horizon and issue is None,finite=all(np.isfinite(s).all() for s in states),volume=all(r['maximum_volume_relative_error']<=1e-10 for r in records),quality=all(r['quality']['passed'] for r in records),energy=all(r['energy_after']-r['energy_before']<=1e-11 for r in records),dissipation=all(r['energy_budget_defect']<=r['energy_budget_tolerance'] for r in records),convex_states=convex(x,f) and all(r['attempts'][-1]['accepted'] for r in records))
 return dict(issue=issue,rejected_attempts=rejected,clock=str(clock),records=records,gates=gates,frames_sha256=sha(path),initial=metrics(x,f),end=metrics(states[-1],f),energy0=e0,energy1=e1,loss_fraction=(e0-e1)/e0,initial_dissipation=m.velocity(x)[1]['dissipation_rate'],target_volume=float(m.target_volumes[0]),maximum_displacement=float(max((np.max(np.linalg.norm(s-x,axis=1)) for s in states),default=0)),minimum_quality=float(min([m.quality(s)['minimum_triangle_quality'] for s in states])))

def run(out):
 out=Path(out);out.mkdir(parents=True,exist_ok=False)
 files=[PROTOCOL,Path(__file__),Path('benchmarks/rim_force_metric_diagnostic.py'),Path('benchmarks/rim_uniform_refinement.py'),Path('embryo/vertex_doublet.py'),Path('embryo/vertex_mechanics_fast.py'),Path('tests/test_smooth_shell_dynamic_refinement.py')]
 pins={str(p):sha(p) for p in files}; report=dict(protocol=str(PROTOCOL),pins_before=pins,meshes={},paths={})
 for level in (2,3,4):
  x,f,meta=mesh(level);label=str(len(x));report['meshes'][label]=meta
  for denom in (4096,8192):
   key=f'{label}_{denom}';row=path(x,f,Fraction(1,denom),out/(key+'.npz'));report['paths'][key]=row
   print(key, len(row['records']),row['issue'],row['gates'],flush=True)
 def compare(a,b):
  x,y=report['paths'][a],report['paths'][b]
  if not all(x['gates'].values()) or not all(y['gates'].values()):return dict(evaluable=False)
  return dict(evaluable=True,energy_loss_abs_difference=abs(x['loss_fraction']-y['loss_fraction']),quadrupole_eigenvalue_max_difference=float(np.max(np.abs(np.array(x['end']['quadrupole_eigenvalues'])-np.array(y['end']['quadrupole_eigenvalues'])))))
 report['time_comparisons']={s:compare(s+'_4096',s+'_8192') for s in ('162','642','2562')}
 report['space_comparisons']=[compare('162_8192','642_8192'),compare('642_8192','2562_8192')]
 t=report['time_comparisons'];sp=report['space_comparisons'];all_ok=all(v['evaluable'] for v in t.values()) and all(v['evaluable'] for v in sp)
 report['comparison_gates']=dict(evaluable=all_ok,temporal_energy=all_ok and all(v['energy_loss_abs_difference']<=1e-5 for v in t.values()),temporal_quadrupole=all_ok and all(v['quadrupole_eigenvalue_max_difference']<=1e-4 for v in t.values()),spatial_energy=all_ok and sp[1]['energy_loss_abs_difference']<sp[0]['energy_loss_abs_difference'] and sp[1]['energy_loss_abs_difference']<=1e-4,spatial_quadrupole=all_ok and sp[1]['quadrupole_eigenvalue_max_difference']<sp[0]['quadrupole_eigenvalue_max_difference'] and sp[1]['quadrupole_eigenvalue_max_difference']<=1e-3)
 report['pins_after']={str(p):sha(p) for p in files};report['pins_unchanged']=pins==report['pins_after']
 with (out/'result.json').open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
 print(report['comparison_gates'],flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();run(a.output)
