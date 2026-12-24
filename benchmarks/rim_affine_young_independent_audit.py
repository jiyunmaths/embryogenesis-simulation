"""Independently audit exploratory Young residuals using saved cell triangles."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from benchmarks.rim_young_independent_audit import calc

OLD=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-cap-shape-volume-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 src=json.loads((a.root/'result.json').read_text());checks={'pins':all(sha(p)==h for p,h in src['pins'].items())};rows={}
 for name,entry in src['cases'].items():
  path=a.root/(name+'.npz');source=OLD/(name+'.npz')
  with np.load(path,allow_pickle=False) as z:v={k:z[k] for k in z.files}
  with np.load(source,allow_pickle=False) as z:w={k:z[k] for k in z.files}
  x=w['states'][0];cells=[w['cell_faces_0'],w['cell_faces_1']];ii=w['interface_faces'];u=calc(x,cells,ii,1.2,.05)
  mid=(x[u['edges'][:,0]]+x[u['edges'][:,1]])/2;rad=np.c_[mid[:,:2],np.zeros(len(mid))];rad/=np.linalg.norm(rad,axis=1)[:,None];tan=np.c_[-rad[:,1],rad[:,0],np.zeros(len(rad))]
  fr=np.einsum('ij,ij->i',u['vectors'],rad);ft=np.einsum('ij,ij->i',u['vectors'],tan);fz=u['vectors'][:,2];mean=np.average(fr,weights=u['lengths'])
  # Slope of transformed ellipse at its rim: outward meridional conormal
  # proportional to (-a*c,-b*r); balance sums both free sheets and disk.
  aa,bb=w['factors'][0],w['factors'][2];radial_unit=-.6*aa/np.hypot(.6*aa,.8*bb);analytic=1.2+2*radial_unit
  errors={'force':float(np.max(np.abs(u['vectors']-v['force']))),'radial':float(np.max(np.abs(fr-v['radial_force']))),'tangent':float(np.max(np.abs(ft-v['tangential_force']))),'axial':float(np.max(np.abs(fz-v['axial_force']))),'length':float(np.max(np.abs(u['lengths']-v['lengths']))),'analytic':abs(analytic-entry['analytic_radial']),'mean':abs(mean-entry['mean_radial'])}
  passed=bool(sha(path)==entry['npz_sha'] and sha(source)==entry['input_sha'] and np.array_equal(u['edges'],v['edges']) and max(errors.values())<=1e-12)
  rows[name]=dict(passed=passed,analytic_residual=analytic,facet_radial_mean=float(mean),facet_error=float(mean-analytic),max_errors=errors)
 checks['all_12_cases']=len(rows)==12 and all(v['passed'] for v in rows.values())
 out=dict(producer_sha256=sha(a.root/'result.json'),audit_sha256=sha(__file__),checks=checks,cases=rows)
 with a.output.open('x') as f:json.dump(out,f,indent=2,allow_nan=False);f.write('\n')
 print(json.dumps(checks),flush=True)
if __name__=='__main__':main()
