"""Post-result nodal decomposition of initial discrete dissipation."""
from collections import Counter
import argparse,json
from pathlib import Path
import numpy as np
from benchmarks.rim_uniform_refinement import PARENT,uniform_refine
from benchmarks.rim_graded_subdivision import sha
from embryo.vertex_doublet import signed_volume_gradient
from embryo.vertex_mechanics_budgeted import VertexDoublet


def rim_sets(cells,interface):
 counts=Counter(tuple(sorted((int(f[k]),int(f[(k+1)%3])))) for f in interface for k in range(3))
 rim={i for e,n in counts.items() if n==1 for i in e}; near=set(rim)
 for cell in cells:
  for face in cell:
   if set(map(int,face))&rim:near.update(map(int,face))
 return rim,near


def main():
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args()
 with np.load(PARENT,allow_pickle=False) as z:
  x=z['vertices'].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];interface=z['interface_faces'].copy()
 y,cc,ii,edges=uniform_refine(x,cells,interface);targets=np.array([signed_volume_gradient(x,f)[0] for f in cells])
 out={'scope':'post-result additive nodal decomposition; no causal or continuum-convergence claim','source_sha256':sha(__file__),'parent_sha256':sha(PARENT),'meshes':{}}
 for name,v,c,i in [('coarse',x,cells,interface),('fine',y,cc,ii)]:
  m=VertexDoublet(v,c,i,gamma_medium=1.,gamma_contact=2.4,mobility=.05,target_volumes=targets,minimum_triangle_quality=.05,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
  vel,info=m.velocity(v); masses=m.metric_weights(v); nodal=np.sum(vel**2,axis=1)*masses/m.mobility
  rim,near=rim_sets(c,i); categories={}
  for material,ix in [('inherited',set(range(min(len(x),len(v))))),('new',set(range(len(x),len(v))))]:
   for label,region in [('rim',rim),('neighbor_of_rim',near-rim),('remaining',set(range(len(v)))-near)]:
    idx=np.asarray(sorted(ix&region),dtype=int)
    categories[material+'_'+label]=dict(count=len(idx),rate=float(nodal[idx].sum()))
  out['meshes'][name]=dict(total_rate=info['dissipation_rate'],reconstructed_rate=float(nodal.sum()),rim_count=len(rim),near_rim_count=len(near),categories=categories)
 with Path(a.output).open('x') as f:json.dump(out,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
