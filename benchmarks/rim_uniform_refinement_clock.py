"""Post-result two-clock, two-mesh continuation from the same saved geometry."""
from fractions import Fraction
import argparse,json
from pathlib import Path
import numpy as np
from benchmarks.rim_graded_subdivision import audit,sha
from benchmarks.rim_uniform_refinement import PARENT,plain,energy
from embryo.vertex_doublet import signed_volume_gradient
from embryo.vertex_mechanics_budgeted import VertexDoublet

PRIOR=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/rim-uniform-refinement-v1')
PROTOCOL=Path('docs/rim_uniform_refinement_clock_protocol.md')


def path_run(x,cells,interface,target,dt,out):
 model=VertexDoublet(x,cells,interface,gamma_medium=1.,gamma_contact=2.4,mobility=.05,target_volumes=target,minimum_triangle_quality=.05,minimum_area_scaled=1e-10,minimum_edge_scaled=1e-8)
 states=[x.copy()];audits=[audit(x,cells,interface)];records=[];clock=Fraction(0);issue=None;rejected=[];horizon=Fraction(1,128)
 while clock<horizon:
  if len(records)>=2048:issue='accepted step budget exhausted';break
  request=min(dt,horizon-clock);request_float=float(request)
  if Fraction.from_float(request_float)>request:request_float=np.nextafter(request_float,0.)
  try:y,record=model.step(states[-1],request_float)
  except Exception as exc:issue=type(exc).__name__+': '+str(exc);rejected=plain(getattr(exc,'attempts',[]));break
  inc=Fraction.from_float(float(record['accepted_dt']))
  if inc<=0 or inc>request:raise ValueError('invalid accepted timestep')
  clock+=inc;record=plain(record);record.update(clock_numerator=str(clock.numerator),clock_denominator=str(clock.denominator))
  records.append(record);states.append(y.copy());audits.append(audit(y,cells,interface))
  if not audits[-1]['passed']:issue='accepted mesh audit failed';break
  if record['accepted_dt']<1e-8:issue='accepted step below 1e-8';break
 checks=dict(completed=clock==horizon and issue is None,embedded=all(a['passed'] for a in audits),
  finite=all(np.isfinite(s).all() for s in states),quality=all(r['minimum_triangle_quality']>=.05 for r in records),
  volume=all(r['maximum_volume_relative_error']<=1e-10 for r in records),energy=all(r['energy_change']<=1e-11 for r in records),
  dissipation=all(abs((r['energy_before']-r['energy_after'])-r['accepted_dt']*r['dissipation_rate'])<=r['energy_accounting_tolerance'] for r in records))
 with out.open('xb') as f:np.savez_compressed(f,states=np.asarray(states),cell_faces_0=cells[0],cell_faces_1=cells[1],interface_faces=interface)
 return dict(clock=str(clock),issue=issue,rejected_attempts=rejected,records=records,audits=audits,gates={k:bool(v) for k,v in checks.items()},states_sha256=sha(out))


def run(out):
 out=Path(out);out.mkdir(parents=True,exist_ok=False)
 parents=[PRIOR/'result.json',PRIOR/'refined.npz',PRIOR/'coarse.npz',PARENT,
  Path('archive/study-reviews/2026-11-15-rim-refinement/mesh-independent-audit.json')]
 sources=[Path(__file__),PROTOCOL,Path('benchmarks/rim_uniform_refinement.py'),Path('benchmarks/rim_graded_subdivision.py'),
  Path('embryo/vertex_doublet.py'),Path('embryo/vertex_mechanics_budgeted.py'),Path('embryo/vertex_mechanics_fast.py'),
  Path('embryo/curved_contact_mesh_audit.py'),Path('embryo/vertex_intersection.py')]
 prior=json.loads(parents[0].read_text());review=json.loads(parents[-1].read_text())
 if (not prior['pins_unchanged'] or any(sha(p)!=h for p,h in prior['pins_before'].items()) or
     any(not v for v in prior['static']['gates'].values()) or sha(parents[1])!=prior['static']['refined_sha256'] or
     sha(parents[2])!=prior['paths']['coarse']['states_sha256'] or not review['audit_integrity_passed'] or review['producer_result_sha256']!=sha(parents[0])):
  raise ValueError('prior nested mesh or independent audit integrity check failed')
 pins={str(p.resolve()):sha(p) for p in parents+sources}
 with np.load(PARENT,allow_pickle=False) as z:
  x=z['vertices'].copy();cells=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];iface=z['interface_faces'].copy()
 with np.load(parents[1],allow_pickle=False) as z:
  y=z['vertices'].copy();refined=[z['cell_faces_0'].copy(),z['cell_faces_1'].copy()];reface=z['interface_faces'].copy()
 with np.load(parents[2],allow_pickle=False) as z:
  if not np.array_equal(x,z['states'][0]):raise ValueError('parent start mismatch')
 target=np.array([signed_volume_gradient(x,f)[0] for f in cells]);a=audit(x,cells,iface);b=audit(y,refined,reface)
 if not a['passed'] or not b['passed']:raise ValueError('initial mesh audits failed')
 e0=energy(a);area0=list(a['interface_areas'].values())[0]
 report=dict(scope='post-result two-mesh two-clock fixed-bond screen',pins_before=pins,initial_energy=e0,initial_contact_area=area0,paths={})
 for label,v,c,i in [('coarse',x,cells,iface),('fine',y,refined,reface)]:
  for denominator in (2048,4096):
   key=f'{label}_{denominator}';row=path_run(v,c,i,target,Fraction(1,denominator),out/(key+'.npz'));report['paths'][key]=row
   print(key,'clock',row['clock'],'steps',len(row['records']),'gates',row['gates'],flush=True)
 def comp(k1,k2,area_limit,energy_limit):
  left,right=report['paths'][k1],report['paths'][k2]
  if not (all(left['gates'].values()) and all(right['gates'].values())):return dict(evaluable=False)
  aa=left['audits'][-1];bb=right['audits'][-1];da=list(aa['interface_areas'].values())[0]-list(bb['interface_areas'].values())[0];de=energy(aa)-energy(bb)
  return dict(evaluable=True,signed_contact_difference_over_initial=da/area0,signed_energy_difference_over_initial=de/e0,
   contact_agrees=abs(da)/area0<=area_limit,energy_agrees=abs(de)/e0<=energy_limit)
 report['within_mesh']={mesh:comp(f'{mesh}_2048',f'{mesh}_4096',.005,1e-5) for mesh in ('coarse','fine')}
 report['between_mesh']={str(d):comp(f'coarse_{d}',f'fine_{d}',.05,1e-4) for d in (2048,4096)}
 report['pins_after']={p:sha(p) for p in pins};report['pins_unchanged']=report['pins_after']==pins
 with (out/'result.json').open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
 print('within',report['within_mesh'],'between',report['between_mesh'],flush=True)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();run(a.output)
