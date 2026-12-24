"""Focused physics tests, full-size capacity and actual-entry continuation."""
import gc
import os
from pathlib import Path
import subprocess
import sys
import time

from run import R,HERE,REPO,SOURCE,ENTRY,ORIGIN,DUE,source_inputs,write,save_probe


def main():
    begin=time.monotonic();selected,inputs=source_inputs()
    config=R.read(SOURCE/'protocol.json')['config']
    assert os.environ.get('CUDA_VISIBLE_DEVICES')==config['gpu_uuid']
    files=[REPO/'tests'/n for n in ('test_proliferation.py','test_formation_division.py',
        'test_post_pattern_division.py','test_post_pattern_reference.py','test_reference_streaming.py')]
    command=[sys.executable,'-m','pytest','-q',*map(str,files)]
    result=subprocess.run(command,cwd=REPO,env=dict(os.environ,EMBRYO_CUDA_TESTS='1'),
        text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (HERE/'tests.log').write_text(result.stdout);print(result.stdout,flush=True)
    if result.returncode:raise SystemExit(result.returncode)
    subprocess.run([sys.executable,str(HERE/'memory_probe.py')],cwd=REPO,check=True)
    memory=R.read(HERE/'memory-probe.json');assert memory['passed'] and memory['scientific_evidence'] is False
    import numpy as np
    import torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.proliferation_gpu import ProliferationGpu
    from embryo.proliferation_validation import validate_checkpoint
    from embryo.fresh_regulatory_assays import exact_state,observe
    torch.set_num_threads(1);output=HERE/'validation';output.mkdir(exist_ok=False)
    probes=[];source_checks=[]
    for clock in ('fine','refined'):
        path=ENTRY/clock/'final.npz';a=FreshRegulatoryGpu.restore(path)
        assert observe(a,config['chemistry'])==R.read(ENTRY/clock/'history.json')[-1]
        a.host.due[:]=np.inf
        b=ProliferationGpu.from_fresh(path,'no_division',[s['address'] for s in selected],origin=ORIGIN,due=DUE)
        exact_state(a,b,full_native=True)
        for _ in range(8):a.step();b.step();exact_state(a,b)
        source_checks.append(dict(clock=clock,complete_entry_exact=True,eight_step_original_exact=True))
        del a,b;gc.collect();torch.cuda.empty_cache()
    sim=ProliferationGpu.from_fresh(ENTRY/'fine/final.npz','division',[s['address'] for s in selected],origin=ORIGIN,due=DUE)
    probe_path=output/'entry.npz';save_probe(sim,probe_path)
    del sim;gc.collect();torch.cuda.empty_cache()
    probes.append(validate_checkpoint(probe_path,config['limits']))
    imported={Path(m.__file__).resolve() for m in tuple(sys.modules.values()) if getattr(m,'__file__',None)
        and Path(m.__file__).is_file() and Path(m.__file__).resolve().is_relative_to(REPO)}
    validation_dependencies={REPO/'embryo'/n for n in ('post_pattern_gpu.py','formation_division_gpu.py','formation_schedule_gpu.py')}
    sources=imported|set(REPO.joinpath('embryo').glob('*.cu'))|set(inputs)|set(files)|validation_dependencies|{HERE/'experiment.json',HERE/'memory-probe.json',HERE/'memory_probe.py'}
    write(HERE/'preflight.json',dict(passed=True,selection=selected,source_checks=source_checks,
        actual_entry_checkpoint_probes=probes,memory_capacity=memory,command=command,
        seconds=time.monotonic()-begin,checked_utc=R.now(),
        source_hashes={str(f):R.sha(f) for f in sorted(sources)},tests_sha256=R.sha(HERE/'tests.log')))
    print(dict(passed=True,starting_cells=32,target_cells=64,original_entry_checks=2),flush=True)


if __name__=='__main__':main()
