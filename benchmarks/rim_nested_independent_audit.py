"""Independent reconstruction of the post-result nested-polyhedron diagnostic.

Uses its own global midpoint mapping, triangle forces, volume projection and
edge conormals; does not import the producer or its geometric functions.
"""
import argparse,hashlib,json
from pathlib import Path
import numpy as np

PARENT=Path('archive/study-launches/2026-11-15-rim-strip-retriangulation-v1/high_dt010_candidate.npz')
PRODUCER=Path('archive/study-reviews/2026-11-15-rim-refinement/exploratory-nested-analytic.json')

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def areas(x,f):
 a,b,c=x[f[:,0]],x[f[:,1]],x[f[:,2]]
 cross=np.cross(b-a,c-a); n=cross/np.linalg.norm(cross,axis=1)[:,None]
 out=np.zeros_like(x)
 for j,g in enumerate((np.cross(b-c,n)/2,np.cross(c-a,n)/2,np.cross(a-b,n)/2)):np.add.at(out,f[:,j],g)
 return np.linalg.norm(cross,axis=1)/2,out

def volume(x,f):
 a,b,c=x[f[:,0]],x[f[:,1]],x[f[:,2]]; out=np.zeros_like(x)
 for j,g in enumerate((np.cross(b,c)/6,np.cross(c,a)/6,np.cross(a,b)/6)):np.add.at(out,f[:,j],g)
 return np.einsum('ij,ij->',a,np.cross(b,c))/6,out

def build(x,c,inter):
 keys={tuple(sorted(t)) for t in inter.tolist()}
 free=[f[np.array([tuple(sorted(t)) not in keys for t in f.tolist()])] for f in c]
 patch=[*free,inter]; m=np.zeros(len(x));g=np.zeros_like(x); E=0
 for f,tension in zip(patch,[1.,1.,2.4]):
  a,gg=areas(x,f); E+=tension*a.sum();g+=tension*gg;np.add.at(m,f.ravel(),np.repeat(a/3,3))
 vols,vg=zip(*(volume(x,f) for f in c));vg=np.asarray(vg)
 inv=1/m; gram=np.einsum('kij,lij,i->kl',vg,vg,inv);b=np.einsum('kij,ij,i->k',vg,g,inv);p=np.linalg.solve(gram,b)
 residual=g-np.einsum('k,kij->ij',p,vg); vel=-.05*residual*inv[:,None]
 return dict(E=E,V=np.asarray(vols),g=g,vg=vg,m=m,p=p,v=vel,rate=float(np.sum(m[:,None]*vel*vel)/.05),patch=patch)

def refine(x,c,inter):
 edges=np.unique(np.sort(np.concatenate([f[:,[0,1]] for f in c]+[f[:,[1,2]] for f in c]+[f[:,[2,0]] for f in c]),axis=1),axis=0)
 indices={tuple(edge):len(x)+i for i,edge in enumerate(edges.tolist())}; y=np.concatenate((x,(x[edges[:,0]]+x[edges[:,1]])/2))
 def make(f):
  mids=np.array([[indices[tuple(sorted((int(a),int(b))))],indices[tuple(sorted((int(b),int(d))))],indices[tuple(sorted((int(d),int(a))))]] for a,b,d in f])
  a,b,d=f.T;ab,bd,da=mids.T
  return np.stack((np.stack((a,ab,da),1),np.stack((ab,b,bd),1),np.stack((da,bd,d),1),np.stack((ab,bd,da),1)),axis=1).reshape(-1,3)
 return y,[make(f) for f in c],make(inter),edges

def pull(a,edges,n):
 out=a[:n].copy();np.add.at(out,edges[:,0],a[n:]/2);np.add.at(out,edges[:,1],a[n:]/2);return out

def conormals(x,patch,edges):
 idx={tuple(e):j for j,e in enumerate(edges.tolist())}; g=np.zeros((len(edges),3))
 for f,tension in zip(patch,[1.,1.,2.4]):
  for k in range(3):
   i,j,opp=f[:,k],f[:,(k+1)%3],f[:,(k+2)%3];edge=x[j]-x[i];length=np.linalg.norm(edge,axis=1);t=edge/length[:,None]
   inward=x[opp]-x[i];inward-=np.sum(inward*t,axis=1)[:,None]*t;inward/=np.linalg.norm(inward,axis=1)[:,None]
   ids=np.array([idx[tuple(sorted((int(a),int(b))))] for a,b in zip(i,j)]);np.add.at(g,ids,-.5*tension*length[:,None]*inward)
 return g

def run():
 report=json.loads(PRODUCER.read_text()); pins={p:sha(p)==s for p,s in report['inputs_sha256'].items()}
 with np.load(PARENT,allow_pickle=False) as z:x=z['vertices'].copy();c=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];inter=z['interface_faces'].copy()
 results=[]; pullbacks=None; e0=v0=None
 for lev in range(4):
  a=build(x,c,inter); old=report['levels'][lev]
  if e0 is None:e0=a['E'];v0=a['V'].copy()
  row=dict(level=lev,n=len(x),rate=a['rate'],energy=a['E'],volumes=a['V'].tolist(),maximum_speed=float(np.linalg.norm(a['v'],axis=1).max()),multipliers=a['p'].tolist(),constraint_max=float(np.abs(np.einsum('kij,ij->k',a['vg'],a['v'])).max()),energy_drift=float(a['E']-e0),volume_drift=(a['V']-v0).tolist(),reported_dissipation_abs_error=float(abs(a['rate']-old['dissipation'])),reported_energy_abs_error=float(abs(a['E']-old['energy'])),reported_volumes_max_abs_error=float(np.max(abs(a['V']-old['volumes']))),reported_speed_abs_error=float(abs(np.linalg.norm(a['v'],axis=1).max()-old['maximum_speed'])),reported_multipliers_max_abs_error=float(np.max(abs(a['p']-old['multipliers']))))
  results.append(row)
  if lev<3:
   y,cc,ii,edges=refine(x,c,inter)
   if lev==0:
    f=build(y,cc,ii); edge_g=conormals(x,a['patch'],edges); pullbacks=dict(energy_max_error=float(abs(pull(f['g'],edges,len(x))-a['g']).max()),volume_max_error=max(float(abs(pull(f['vg'][k],edges,len(x))-a['vg'][k]).max()) for k in range(2)),mass_max_error=float(abs(pull(f['m'],edges,len(x))-a['m']).max()),conormal_max_error=float(abs(edge_g-f['g'][len(x):]).max()),edge_count=len(edges),nonzero_edge_force_count=int(np.sum(np.linalg.norm(f['g'][len(x):],axis=1)>1e-10)))
   x,c,inter=y,cc,ii
 ok=all(pins.values()) and max(max(r['reported_dissipation_abs_error'],r['reported_energy_abs_error'],r['reported_volumes_max_abs_error'],r['reported_speed_abs_error'],r['reported_multipliers_max_abs_error'],r['constraint_max']) for r in results)<1e-9 and max(pullbacks[k] for k in ['energy_max_error','volume_max_error','mass_max_error','conormal_max_error'])<1e-11
 return dict(scope='post-result independent reconstruction of one fixed polyhedron, static only; not continuum convergence',producer_sha256=sha(PRODUCER),self_sha256=sha(__file__),source_pins_pass=pins,independent_levels=results,independent_first_pullbacks=pullbacks,passed=bool(ok))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);args=p.parse_args();r=run()
 with open(args.output,'x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
 print(json.dumps(r,indent=2,allow_nan=False))
