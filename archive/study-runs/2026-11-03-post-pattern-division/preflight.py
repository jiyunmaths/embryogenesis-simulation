"""Qualify actual source restarts without altering accepted source checkpoints."""
import gc
import os
import subprocess
import sys
import time
from pathlib import Path
from run import R,HERE,REPO,SOURCE,inventory,source_inputs,signature,initial_state,probe,write


def main():
    started=time.monotonic();selected,inputs=source_inputs()
    config=R.read(SOURCE/'protocol.json')['config']
    assert os.environ.get('CUDA_VISIBLE_DEVICES')==config['gpu_uuid']
    files=[REPO/'tests/test_post_pattern_division.py',REPO/'tests/test_reference_streaming.py']
    command=[sys.executable,'-m','pytest','-q',*map(str,files)]
    result=subprocess.run(command,cwd=REPO,env=dict(os.environ,EMBRYO_CUDA_TESTS='1'),text=True,
        stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (HERE/'tests.log').write_text(result.stdout);print(result.stdout,flush=True)
    if result.returncode:raise SystemExit(result.returncode)
    import numpy as np
    import torch
    from embryo.post_pattern_gpu import PostPatternGpu
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import exact_state
    torch.set_num_threads(1);torch.cuda.reset_peak_memory_stats()
    jobs,_=inventory();signatures={};probes=[]
    output=HERE/'validation';output.mkdir(exist_ok=False)
    for clock in ('fine','refined'):
        source=SOURCE/f'h1203_material_{clock}/final.npz'
        a=FreshRegulatoryGpu.restore(source);a.host.due[:]=np.inf
        b=PostPatternGpu.from_fresh(source,'no_division',[s['address'] for s in selected])
        exact_state(a,b,full_native=True)
        for _ in range(8):a.step();b.step();exact_state(a,b)
        del a,b;gc.collect();torch.cuda.empty_cache()
        for branch in ('no_division','division'):
            sim=PostPatternGpu.from_fresh(source,branch,[s['address'] for s in selected])
            key=f'h1203_{branch}_{clock}';signatures[key]=signature(sim)
            if branch=='division':assert initial_state(signatures[key])==initial_state(signatures[f'h1203_no_division_{clock}'])
            else:probes.append(probe(sim,output/(clock+'.npz'),config['limits']))
            del sim;gc.collect();torch.cuda.empty_cache()
    # Pin only imported repository code and the sources of compiled kernels,
    # rather than recursively rehashing unrelated historical data.
    imported={Path(m.__file__).resolve() for m in tuple(sys.modules.values()) if getattr(m,'__file__',None)
        and Path(m.__file__).is_file() and Path(m.__file__).resolve().is_relative_to(REPO)}
    sources=imported|set(REPO.joinpath('embryo').glob('*.cu'))|set(inputs)|set(files)
    write(HERE/'preflight.json',dict(passed=True,checked_utc=R.now(),selection=selected,signatures=signatures,
        actual_source_steps_equal=16,checkpoint_and_force_probes=probes,
        peak_gpu_allocated_bytes=torch.cuda.max_memory_allocated(),seconds=time.monotonic()-started,
        source_hashes={str(f):R.sha(f) for f in sorted(sources)},tests_sha256=R.sha(HERE/'tests.log'),command=command))
    print(dict(passed=True,selection=selected,seconds=time.monotonic()-started),flush=True)


if __name__=='__main__':main()
