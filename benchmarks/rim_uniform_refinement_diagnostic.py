"""Post-result, descriptive velocity and energy trace comparison; no new gate."""
import argparse,json
from fractions import Fraction
from pathlib import Path
import numpy as np
from embryo.vertex_doublet import signed_volume_gradient
from embryo.vertex_mechanics_budgeted import VertexDoublet
from benchmarks.rim_uniform_refinement import PARENT,uniform_refine
from benchmarks.rim_graded_subdivision import sha


def main():
 p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--output',required=True);a=p.parse_args()
 root=Path(a.root);result=json.loads((root/'result.json').read_text())
 with np.load(PARENT,allow_pickle=False) as z:
  x=z['vertices'].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];inter=z['interface_faces'].copy()
 y,cc,ii,edges=uniform_refine(x,cells,inter)
 target=np.array([signed_volume_gradient(x,f)[0] for f in cells])
 def velocity(v,c,i):
  m=VertexDoublet(v,c,i,gamma_medium=1.,gamma_contact=2.4,mobility=.05,target_volumes=target,minimum_triangle_quality=.05,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
  return m.velocity(v)
 vc,rc=velocity(x,cells,inter);vf,rf=velocity(y,cc,ii)
 def rms(v):return float(np.sqrt(np.mean(np.sum(v*v,axis=1))))
 def trace(k):
  rows=result['paths'][k]['records'];return np.array([0.]+[float(Fraction(int(r['clock_numerator']),int(r['clock_denominator']))) for r in rows]),np.array([rows[0]['energy_before']]+[r['energy_after'] for r in rows])
 tc,ec=trace('coarse');tf,ef=trace('fine')
 trace_rows=[dict(t=float(t),coarse=float(e),fine_linear_interpolation=float(np.interp(t,tf,ef)),coarse_minus_fine=float(e-np.interp(t,tf,ef)),fine_has_exact_sample=bool(np.any(tf==t))) for t,e in zip(tc,ec)]
 out=dict(scope='post-result descriptive diagnostic; rates and interpolated traces are not a new acceptance gate',
   input_result_sha256=sha(root/'result.json'),source_sha256=sha(__file__),
   dissipation_rate_coarse=rc['dissipation_rate'],dissipation_rate_fine=rf['dissipation_rate'],
   maximum_speed_coarse=float(np.max(np.linalg.norm(vc,axis=1))),maximum_speed_fine=float(np.max(np.linalg.norm(vf,axis=1))),
   fine_inherited_vs_coarse_velocity_difference_rms=rms(vf[:len(x)]-vc),fine_inherited_speed_rms=rms(vf[:len(x)]),fine_new_speed_rms=rms(vf[len(x):]),
   coarse_speed_rms=rms(vc),coarse_first_dt=result['paths']['coarse']['records'][0]['accepted_dt'],fine_first_dt=result['paths']['fine']['records'][0]['accepted_dt'],
   coarse_sample_times=tc.tolist(),fine_sample_times=tf.tolist(),coarse_grid_energy_comparison=trace_rows)
 with Path(a.output).open('x') as f:json.dump(out,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
