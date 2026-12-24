"""Short whole-step controls for the interrupted feedback-OFF regime."""
import gc
import json
import os
from pathlib import Path
import time

import numpy as np
import torch
from benchmark import ROOT,GPU,checked_step,store_snapshot,compare,write,now
from candidate import Candidate,sha
from embryo.proliferation_memory_gpu import MemoryProliferationGpu

def run():
    assert os.environ.get('CUDA_VISIBLE_DEVICES')==GPU
    assert json.loads((ROOT/'status.json').read_text())['state']=='complete'
    folder=ROOT/'feedback-off';folder.mkdir()
    studies=ROOT.parents[1]/'studies'
    sources=[studies/'whole-generation-feedback-h1203-launch-recovery/no_division/h1203_no_division_refined/latest.npz',
             studies/'whole-generation-feedback-h1202/division/h1202_division_fine/count64.npz']
    protocol=dict(scope='Two 64-step numerical control windows, not a timing replication or scientific cohort',
        steps=64,sources=[dict(path=str(p),sha256=sha(p)) for p in sources],
        adapter_sha256=sha(__file__),created_utc=now())
    write(folder/'protocol.json',protocol);write(folder/'status.json',dict(state='running'))
    torch.set_num_threads(1);results=[]
    for index,path in enumerate(sources):
        target=folder/str(index);snapshot=target/'reference'
        for variant in ('baseline','combined'):
            sim=MemoryProliferationGpu.restore(path) if variant=='baseline' else Candidate.from_source(path,'combined')
            assert all(sim.feedback_spec[k]==0 for k in ('cg','ca','chi'))
            initial=dict(time=sim.time,cells=len(sim.ids),history=sim.config.seed,dt=sim.config.dt)
            torch.cuda.synchronize();start=time.perf_counter()
            for _ in range(protocol['steps']):checked_step(sim)
            torch.cuda.synchronize();seconds=time.perf_counter()-start
            if variant=='baseline':
                baseline_seconds=seconds;store_snapshot(sim,snapshot)
            else:
                error=compare(sim,snapshot)
                results.append(dict(source=str(path),initial=initial,errors=error,passed=True,
                    baseline_seconds=baseline_seconds,combined_seconds=seconds,
                    single_pair_speedup=baseline_seconds/seconds))
                write(target/'result.json',results[-1])
            del sim;gc.collect();torch.cuda.empty_cache()
        import shutil
        shutil.rmtree(snapshot)
    for source in protocol['sources']:assert sha(source['path'])==source['sha256']
    result=dict(passed=True,scope=protocol['scope'],results=results,completed_utc=now())
    write(folder/'report.json',result);write(folder/'status.json',dict(state='complete',passed=True))
    print(json.dumps(result,indent=2))

if __name__=='__main__':run()
