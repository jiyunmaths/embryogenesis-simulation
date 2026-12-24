"""Independent edge-conormal and projected-force audit of static intervention."""
import argparse, hashlib, json
from collections import Counter
from pathlib import Path
import numpy as np
from embryo.vertex_doublet import triangle_areas_gradients, signed_volume_gradient

OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def partition(x,faces):
 edges=np.sort(np.concatenate([faces[:,[0,1]],faces[:,[1,2]],faces[:,[2,0]]]),axis=1);unique,counts=np.unique(edges,axis=0,return_counts=True);freq=dict(zip(map(tuple,unique),counts));boundary=np.zeros_like(x);interior=np.zeros_like(x);rim=set()
 for f in faces:
  for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
   u,v,t=map(int,(f[i],f[j],f[k]));edge=tuple(sorted((u,v)));p,q=x[u],x[v];direction=q-p;length=np.linalg.norm(direction);tangent=direction/length;out=(p+q)/2-x[t];out-=np.dot(out,tangent)*tangent;out/=np.linalg.norm(out)
   target=boundary if freq[edge]==1 else interior;np.add.at(target,[u,v],np.tile(length*out/2,(2,1)))
   if freq[edge]==1:rim.add(edge)
 return boundary,interior,rim
def project(g,vg,m):
 inv=1/m[:,None];pressure=np.linalg.solve(np.einsum('kij,lij->kl',vg,vg*inv[None,:,:]),np.einsum('kij,ij->k',vg,g*inv));residual=g-np.einsum('k,kij->ij',pressure,vg);return pressure,residual,-.05*residual*inv
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();src=json.loads((a.root/'result.json').read_text());checks={'pins':all(sha(p)==h for p,h in src['pins'].items())};rows={}
 for name,entry in src['cases'].items():
  source=OLD/(name+'.npz');path=a.root/(name+'.npz')
  with np.load(path,allow_pickle=False) as z:v={k:z[k] for k in z.files}
  with np.load(source,allow_pickle=False) as z:w={k:z[k] for k in z.files}
  x=w['states'][0];cells=[w['cell_faces_0'],w['cell_faces_1']];ii=w['interface_faces'];ikeys={tuple(sorted(map(int,f))) for f in ii};free=[np.asarray([f for f in c if tuple(sorted(map(int,f))) not in ikeys],int) for c in cells];faces=free+[ii]
  b=[];inte=[];rims=[];mass=np.zeros(len(x));g=np.zeros_like(x);patch_err=[];fd=[];d=np.random.default_rng(20261115).normal(size=x.shape);d/=np.linalg.norm(d)
  for f,gamma in zip(faces,[1.,1.,1.2]):
   bb,jj,rim=partition(x,f);ar,gradient=triangle_areas_gradients(x,f);b.append(gamma*bb);inte.append(gamma*jj);rims.append(rim);g+=gamma*gradient;np.add.at(mass,f.ravel(),np.repeat(ar/3,3));patch_err.append(float(np.max(abs(bb+jj-gradient))))
   plus=triangle_areas_gradients(x+1e-5*d,f)[0].sum();minus=triangle_areas_gradients(x-1e-5*d,f)[0].sum();observed=(plus-minus)/(2e-5);pred=np.sum(gradient*d);fd.append(float(abs(observed-pred)/max(1,abs(observed),abs(pred))))
  b=np.array(b);inte=np.array(inte);vg=np.array([signed_volume_gradient(x,f)[1] for f in cells]);pressure,residual,velocity=project(g,vg,mass);cp,cr,cv=project(g-b.sum(axis=0),vg,mass);ia,ig=triangle_areas_gradients(x,ii);raw=float(np.sum(ig*velocity)/ia.sum());cnt=float(np.sum(ig*cv)/ia.sum())
  expected={'boundary':b,'interior':inte,'gradient':g,'vg':vg,'friction':mass,'pressure':pressure,'projected':residual,'velocity':velocity,'counter_pressure':cp,'counter_projected':cr,'counter_velocity':cv,'area_gradient':ig};err=max(float(np.max(abs(v[k]-q))) for k,q in expected.items())
  valid=sha(path)==entry['arrays_sha'] and sha(source)==entry['input_sha'] and rims[0]==rims[1]==rims[2] and max(fd)<=1e-8 and max(patch_err)<=1e-10 and err<=1e-10 and abs(raw-entry['raw_area_rate'])<=1e-12 and abs(cnt-entry['counter_area_rate'])<=1e-12 and max(abs(np.einsum('kij,ij->k',vg,velocity)))<=1e-10 and max(abs(np.einsum('kij,ij->k',vg,cv)))<=1e-10
  rows[name]=dict(passed=bool(valid),raw=raw,counter=cnt,max_field_error=err,max_fd_error=max(fd),max_patch_error=max(patch_err));print(name,'audit',valid,flush=True)
 checks['all_12_cases']=len(rows)==12 and all(r['passed'] for r in rows.values());pairs={}
 for label,entry in src['pairs'].items():
  cond,n=label.split('_');base=rows[f'control_{n}_dt1024'];t=rows[f'{cond}_{n}_dt1024'];raw=t['raw']-base['raw'];counter=t['counter']-base['counter'];removed=raw-counter;ratio=removed/raw if abs(raw)>1e-8 else None
  ok=abs(raw-entry['raw'])<=1e-12 and abs(counter-entry['counter'])<=1e-12 and (ratio is None and entry['ratio_to_raw'] is None or ratio is not None and np.isclose(ratio,entry['ratio_to_raw'],rtol=1e-9,atol=1e-9))
  pairs[label]=dict(passed=bool(ok),raw=raw,counter=counter,ratio=ratio)
 checks['all_9_pairs']=len(pairs)==9 and all(v['passed'] for v in pairs.values())
 out=dict(producer_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),checks=checks,cases=rows,pairs=pairs)
 with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
