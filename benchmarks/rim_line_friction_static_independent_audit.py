"""Independently reconstruct unique-rim metric and static constrained flow."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from benchmarks.rim_young_independent_audit import calc
from embryo.vertex_doublet import signed_volume_gradient
from embryo.rim_line_friction import LineFrictionDoublet

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def boundary(f):
 edges=np.sort(np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),axis=1);u,c=np.unique(edges,axis=0,return_counts=True)
 if np.any(c>2):raise ValueError('nonmanifold')
 return u[c==1]
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();src=json.loads((a.root/'result.json').read_text());checks={'pins':src['pins_before']==src['pins_after'] and all(sha(p)==h for p,h in src['pins_before'].items())};rows={};retraction={}
 for name,entry in src['cases'].items():
  path=a.root/(name+'.npz')
  with np.load(path,allow_pickle=False) as z:v={k:z[k] for k in z.files}
  x=v['vertices'];cells=[v['cell_faces_0'],v['cell_faces_1']];ii=v['interface_faces'];ell=float(v['friction_length']); ref=calc(x,cells,ii,1.2,.05)
  ikeys={tuple(sorted(map(int,f))) for f in ii};free=[np.asarray([f for f in c if tuple(sorted(map(int,f))) not in ikeys],int) for c in cells];edges=boundary(ii)
  shared=all(np.array_equal(edges,boundary(f)) for f in free);weights=np.zeros(len(x));physical=np.vstack((*free,ii));t=x[physical];areas=np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1)/2;np.add.at(weights,physical.ravel(),np.repeat(areas/3,3))
  lengths=np.linalg.norm(x[edges[:,0]]-x[edges[:,1]],axis=1);line=np.zeros(len(x));np.add.at(line,edges.ravel(),np.repeat(lengths/2,2));metric=weights+ell*line
  vg=np.array([signed_volume_gradient(x,f)[1] for f in cells]);g=ref['gradient'];inv=1/metric[:,None];gram=np.einsum('kij,lij->kl',vg,vg*inv[None,:,:]);pvec=np.linalg.solve(gram,np.einsum('kij,ij->k',vg,g*inv));force=-g+np.einsum('k,kij->ij',pvec,vg);vel=.05*force*inv;diss=metric*np.sum(vel**2,axis=1)/.05
  expected={'energy':ref['energy'],'gradient':g,'volumes':ref['volumes'],'volume_gradients':vg,'velocity':vel,'area_weights':weights,'line_weights':line,'metric_weights':metric,'multipliers':pvec,'constrained_force':force,'nodal_dissipation':diss}
  errors={k:float(np.max(np.abs(v[k]-z))) for k,z in expected.items()};rim=set(map(tuple,edges));saved=set(map(tuple,np.sort(v['rim_edges'],axis=1)));q=np.unique(ii);off=np.setdiff1d(np.arange(len(x)),np.unique(edges));tangent=float(np.max(abs(np.einsum('kij,ij->k',vg,vel))));balance=float(abs(np.sum(g*vel)+diss.sum()));perimeter_error=float(abs(line.sum()-lengths.sum()))
  baseline=bool(ell!=0 or (abs(diss.sum()-ref['dissipation'])<=1e-10 and np.array_equal(metric,weights)))
  area0=areas[-len(ii):].sum();h=__import__('embryo.vertex_doublet',fromlist=['triangle_areas_gradients']).triangle_areas_gradients(x,ii)[1];rate=float(np.sum(h*vel)/area0)
  valid=(sha(path)==entry['arrays_sha'] and shared and rim==saved and ref['closed'] and np.all(metric>0) and np.all(line[off]==0) and perimeter_error<=1e-12*lengths.sum() and tangent<=1e-10 and balance<=1e-10 and max(errors.values())<=1e-9 and baseline and abs(rate-entry['initial_area_rate'])<=1e-10)
  rows[name]=dict(passed=bool(valid),ell=ell,perimeter=float(lengths.sum()),perimeter_error=perimeter_error,velocity_max=float(np.linalg.norm(vel,axis=1).max()),dissipation=float(diss.sum()),area_rate=rate,tangency=tangent,energy_balance=balance,max_errors=errors)
  if name=='shape_n16_ell020':
   # Independently reconstruct a no-backtracking Newton volume retraction
   # from a small off-volume displacement, using the line metric at each
   # iterate. Compare with the inherited production retraction.
   candidate=x.copy();candidate[:,2]*=1.000001
   model=LineFrictionDoublet(x,cells,ii,gamma_medium=1.,gamma_contact=1.2,mobility=.05,target_volumes=v['target_volumes'],minimum_triangle_quality=.15,friction_length=ell)
   actual,info=model.retract_volumes(candidate);trial=candidate.copy();iterations=0
   while iterations<10:
    vv=[signed_volume_gradient(trial,f) for f in cells];res=np.array([z[0] for z in vv])-v['target_volumes'];
    if np.max(np.abs(res)/v['target_volumes'])<=2e-13:break
    vg2=np.array([z[1] for z in vv]);tt=trial[physical];areas2=np.linalg.norm(np.cross(tt[:,1]-tt[:,0],tt[:,2]-tt[:,0]),axis=1)/2;mw=np.zeros(len(x));np.add.at(mw,physical.ravel(),np.repeat(areas2/3,3));lm=np.zeros(len(x));le=np.linalg.norm(trial[edges[:,0]]-trial[edges[:,1]],axis=1);np.add.at(lm,edges.ravel(),np.repeat(le/2,2));inv2=1/(mw+ell*lm)[:,None];gram2=np.einsum('kij,lij->kl',vg2,vg2*inv2[None,:,:]);trial-=inv2*np.einsum('k,kij->ij',np.linalg.solve(gram2,res),vg2);iterations+=1
   err=float(np.max(np.abs(trial-actual)));retraction=dict(iterations=iterations,producer_iterations=info['newton_iterations'],producer_backtracks=info['newton_backtracks'],max_coordinate_error=err,passed=bool(err<=1e-10 and info['newton_backtracks']==0 and iterations==info['newton_iterations']))
  print(name,'audit',valid,flush=True)
 checks['all_18_static_cases']=len(rows)==18 and all(r['passed'] for r in rows.values());checks['producer_static_gate']=bool(src['static_passed']);checks['line_metric_retraction']=bool(retraction.get('passed',False))
 out=dict(passed=bool(all(checks.values())),producer_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),checks=checks,cases=rows,retraction=retraction)
 with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
