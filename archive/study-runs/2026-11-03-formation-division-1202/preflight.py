"""Scope tests and actual intact source-checkpoint probes before replay."""
import gc
import os
from pathlib import Path
import subprocess
import sys
import time
from run import R,HERE,REPO,SOURCE,source_inputs,write


def main():
    begin=time.monotonic();selected,inputs=source_inputs();config=R.read(SOURCE/'protocol.json')['config']
    assert os.environ.get('CUDA_VISIBLE_DEVICES')==config['gpu_uuid']
    files=[REPO/'tests'/n for n in ('test_formation_division_replication.py','test_formation_division.py','test_post_pattern_division.py','test_post_pattern_reference.py','test_reference_streaming.py')]
    command=[sys.executable,'-m','pytest','-q',*map(str,files)]
    result=subprocess.run(command,cwd=REPO,env=dict(os.environ,EMBRYO_CUDA_TESTS='1'),text=True,
        stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    (HERE/'tests.log').write_text(result.stdout);print(result.stdout,flush=True)
    if result.returncode:raise SystemExit(result.returncode)
    import torch
    from embryo.fresh_regulatory_gpu import FreshRegulatoryGpu
    from embryo.fresh_regulatory_assays import probe,observe
    torch.set_num_threads(1);torch.cuda.reset_peak_memory_stats();probes=[]
    output=HERE/'validation';output.mkdir(exist_ok=False)
    for clock in ('fine','refined'):
        folder=SOURCE/f'h1202_material_{clock}';sim=FreshRegulatoryGpu.restore(folder/'active-generation-4.npz')
        expected=next(r for r in R.read(folder/'history.json') if r['time']==sim.time)
        assert observe(sim,config['chemistry'])==expected
        probes.append(probe(sim,output/(clock+'.npz'),config['limits']))
        del sim;gc.collect();torch.cuda.empty_cache()
    imported={Path(m.__file__).resolve() for m in tuple(sys.modules.values()) if getattr(m,'__file__',None)
        and Path(m.__file__).is_file() and Path(m.__file__).resolve().is_relative_to(REPO)}
    template=Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies/formation-during-division/sources/fine/final.npz')
    sources=imported|set(REPO.joinpath('embryo').glob('*.cu'))|set(inputs)|set(files)|{template,HERE/'experiment.json'}
    write(HERE/'preflight.json',dict(passed=True,selection=selected,source_checkpoint_probes=probes,
        actual_16_2_entry_validation_queued=True,source_reconstruction_required=True,
        new_adapter_timestep_inherited=True,checked_utc=R.now(),seconds=time.monotonic()-begin,
        command=command,peak_gpu_allocated_bytes=torch.cuda.max_memory_allocated(),
        source_hashes={str(f):R.sha(f) for f in sorted(sources)},tests_sha256=R.sha(HERE/'tests.log')))
    print(dict(passed=True,selection=selected,source_preparations_queued=2),flush=True)


if __name__=='__main__':main()
