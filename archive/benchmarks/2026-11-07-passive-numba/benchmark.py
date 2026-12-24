"""Bounded actual-grid mechanics timings; no live job mutation."""
import argparse,copy,gc,hashlib,json,sys,time
from pathlib import Path
import numpy as np
from numba import set_num_threads
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]))
from embryo.contact_calibration_setup import make_case,advance
from passive_numba import PassiveNumbaStepper

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True)
    p.add_argument('--steps',type=int,default=8);args=p.parse_args()
    executed_pins={str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),HERE/"passive_numba.py")}
    results=[]
    # Compilation is separate and uses the actual stepper/type signatures.
    small=make_case(dict(kind='doublet',preparation='overlap',grid=24,extent=.56,radius=.2,dt=.0002,adhesion=32.,repulsion=3.))
    set_num_threads(1);t=time.perf_counter();PassiveNumbaStepper(small).step()
    compilation=time.perf_counter()-t;del small;gc.collect()
    for grid in (120,160):
        spec=dict(kind='doublet',preparation='overlap',grid=grid,extent=1.12,radius=.2,dt=.0009375,adhesion=32.,repulsion=3.)
        base=make_case(spec)
        original=base.phi.copy();carry=base.phase_carry.copy()
        timings={};gold_phi=gold_carry=None
        # Per-step volume/finite checks are included in checked timing.
        for mode in ('reference',1,2,4):
            base.phi=original.copy();base.phase_carry=carry.copy();base.time=0.;base.step=0
            if mode=='reference': step=base.mechanical_step
            else:
                set_num_threads(mode);step=PassiveNumbaStepper(base).step
            elapsed=[];checks=[]
            for _ in range(args.steps):
                t=time.perf_counter();step();elapsed.append(time.perf_counter()-t)
                t=time.perf_counter()
                assert np.isfinite(base.phi).all() and np.isfinite(base.phase_carry).all()
                volume=base.volumes();assert np.max(abs(volume/base.target-1))<.05
                checks.append(time.perf_counter()-t)
            if mode=='reference': gold_phi=base.phi.copy();gold_carry=base.phase_carry.copy()
            else:
                np.testing.assert_array_equal(base.phi,gold_phi)
                np.testing.assert_array_equal(base.phase_carry,gold_carry)
            timings[str(mode)]=dict(step_seconds=float(np.median(elapsed)),checked_seconds=float(np.mean(elapsed)+np.mean(checks)),all_step_seconds=elapsed,checks_seconds=float(np.mean(checks)),bitwise=True)
            print(json.dumps(dict(grid=grid,mode=mode,**timings[str(mode)])),flush=True)
        for mode in ('1','2','4'):
            timings[mode]['mechanics_speedup']=timings['reference']['step_seconds']/timings[mode]['step_seconds']
            timings[mode]['checked_speedup']=timings['reference']['checked_seconds']/timings[mode]['checked_seconds']
        results.append(dict(grid=grid,spec=spec,steps=args.steps,timings=timings));del base;gc.collect()
        if any(hashlib.sha256(Path(p).read_bytes()).hexdigest()!=digest for p,digest in executed_pins.items()):raise RuntimeError('Benchmark sources changed during execution')
        args.output.write_text(json.dumps(dict(compilation_seconds=compilation,executed_pinned_sha256=executed_pins,results=results),indent=2)+'\n')
if __name__=='__main__':main()
