"""Full-path numerical qualification against completed unchanged-worker artifacts."""
import argparse,hashlib,json,sys,time
from pathlib import Path
import numpy as np
from numba import set_num_threads
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
sys.path.insert(0,str(HERE.parents[1]/'study-runs/2026-11-07-contact-calibration'))
from embryo.contact_calibration_setup import make_case,advance
from passive_numba import PassiveNumbaStepper
import run as original

def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--key',required=True);p.add_argument('--threads',type=int,default=2);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
 start=time.monotonic();executed_pins={str(q.resolve()):original.sha(q) for q in (Path(__file__),HERE/'passive_numba.py')};protocol=original.read(a.root/'protocol.json');original.verify(protocol)
 job=next(j for j in protocol['jobs'] if j['key']==a.key);saved=a.root/'cases'/a.key
 result=original.read(saved/'result.json');assert result['complete'] and result['passed']
 for n,d in result['saved_sha256'].items():assert original.sha(saved/n)==d
 spec=original.read(a.root/job['spec']);sim=make_case(spec);set_num_threads(a.threads)
 with np.load(saved/'initial.npz',allow_pickle=False) as z:
  for n in ('phi','phase_carry','target'):np.testing.assert_array_equal(getattr(sim,n),z[n])
 expected=original.read(saved/'history.json');sim.mechanical_step=PassiveNumbaStepper(sim).step
 observed=original.observe(sim);assert observed==expected[0], 'Initial diagnostics differ'
 steps=round(spec['end']/spec['dt']);stride=round(spec['interval']/spec['dt']);rows=1
 maximum=observed['max_volume_error'];minimum=observed['min_radius_voxels'];clipped=0.;boundary=observed['boundary_occupancy']
 for step in range(1,steps+1):
  advance(sim);volume=sim.volumes();maximum=max(maximum,float(np.max(abs(volume/sim.target-1))))
  minimum=min(minimum,float(np.min((3*volume/(4*np.pi))**(1/3)/sim.dx)));clipped=max(clipped,sim.clipped_fraction)
  if step%stride==0 or step==steps:
   row=original.observe(sim)
   if row!=expected[rows]:
    differing=[k for k in row if row[k]!=expected[rows].get(k)]
    raise AssertionError('Diagnostics differ at '+str(sim.time)+': '+str(differing))
   rows+=1;maximum=max(maximum,row['max_volume_error']);boundary=max(boundary,row['boundary_occupancy'])
   original.write(a.output.with_suffix('.progress.json'),dict(key=a.key,step=step,steps=steps,time=sim.time,seconds=time.monotonic()-start,all_observations_exact=True))
 with np.load(saved/'endpoint.npz',allow_pickle=False) as z:
  for n in ('phi','phase_carry','target'):np.testing.assert_array_equal(getattr(sim,n),z[n])
 assert maximum==result['maxima']['volume'] and boundary==result['maxima']['boundary'] and clipped==result['maxima']['clipping'] and minimum==result['min_radius']
 original.verify(protocol)
 assert all(original.sha(q)==d for q,d in executed_pins.items())
 report=dict(passed=True,executed_pinned_sha256=executed_pins,key=a.key,grid=spec['grid'],steps=steps,threads=a.threads,observations=rows,bitwise_endpoint=True,exact_observations=True,exact_per_step_maxima=True,seconds=time.monotonic()-start,reference_seconds=result['seconds'],observed_speedup=result['seconds']/(time.monotonic()-start),protocol_sha256=original.sha(a.root/'protocol.json'),source_result_sha256=original.sha(saved/'result.json'),source_endpoint_sha256=original.sha(saved/'endpoint.npz'))
 original.write(a.output,report);print(json.dumps(report),flush=True)
if __name__=='__main__':main()
