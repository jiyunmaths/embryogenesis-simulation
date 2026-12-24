"""Bounded, lower-resolution GPU screen of the registered Part B intervention."""
from pathlib import Path
import os
import traceback
import fcntl
import gc
import torch
from embryo.reporting import write_json
from . import entry_cue_part_b as B

REG = B.REPO/'docs/entry_cue_part_b_screen.json'


def main():
    spec=B.read(REG)
    primary=B.read(B.REG)
    if B.sha(B.REG)!=spec['primary_registration'] or any(
            B.sha(B.REPO/k)!=v for k,v in primary['sources'].items()):
        raise RuntimeError('Primary registration mismatch')
    if os.environ.get('CUDA_VISIBLE_DEVICES')!=spec['gpu_uuid'] or not torch.cuda.is_available():
        raise RuntimeError('Screen GPU unavailable')
    out=Path(spec['output'])
    out.mkdir(exist_ok=True)
    lock=(out/'coordinator.lock').open('a')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    copy=out/'registration.json'
    if copy.exists() and B.sha(copy)!=B.sha(REG):
        raise RuntimeError('Screen registration changed')
    if not copy.exists():
        copy.write_bytes(REG.read_bytes())
    cfg=dict(primary['baseline_config'],grid=spec['grid'],dt=spec['dt'],
             steps=round(24/spec['dt']),save_every=round(.15/spec['dt']))
    outcomes={}
    for ori in spec['orientations']:
        folder=out/ori
        if (folder/'result.json').exists():
            outcomes[ori]=B.read(folder/'result.json')
            continue
        task=dict(name=ori,orientation=ori,clock='screen')
        write_json(out/'status.json',dict(active=ori,state='running',completed=list(outcomes),updated_utc=B.now()))
        try:
            case=B.case(folder,task,cfg,primary)
            gc.collect();torch.cuda.empty_cache()
            case['independent']=B.native_check(folder,primary['chemistry'])
            write_json(folder/'result.json',case)
            outcomes[ori]=case
        except Exception:
            write_json(out/'failure.json',dict(orientation=ori,error=traceback.format_exc(),updated_utc=B.now()))
            write_json(out/'status.json',dict(active=ori,state='failed',completed=list(outcomes),updated_utc=B.now()))
            raise
    write_json(out/'result.json',outcomes)
    write_json(out/'status.json',dict(state='complete',completed=list(outcomes),updated_utc=B.now()))

if __name__=='__main__':
    main()
