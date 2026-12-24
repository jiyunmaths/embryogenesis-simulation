"""Serial checkpoint/force probes without multiple resident 64-cell copies.

Identical physical updates; only validation storage/execution is serialized.
Full visible fields and carry snapshots are temporary, lossless NPY files.
Failed probes preserve them; successful probes remove only their own scratch.
"""
from dataclasses import asdict
import gc
import hashlib
import json
from pathlib import Path
import shutil
import time

import numpy as np
import torch

from .proliferation_memory_gpu import MemoryProliferationGpu as ProliferationGpu
from .regulatory_checkpoint import ARRAYS,PATH_ARRAYS,STATS,digest


def fingerprint(sim):
    arrays={k:getattr(sim,k).cpu().numpy() for k in ('phi','phase_carry','target','activator',
        'inhibitor','polarity','chemical_correction','rounding','quality')}
    arrays.update({k:getattr(sim.host,k) for k in ('ids','parents','due','fate')})
    arrays.update({k:getattr(sim.regulatory,k).cpu().numpy() for k in ARRAYS})
    for name in PATH_ARRAYS:
        for parts,value in getattr(sim.regulatory,name).items():arrays[f'{name}_{parts}']=value.cpu().numpy()
    hashes={k:dict(shape=list(v.shape),dtype=str(v.dtype),sha256=hashlib.sha256(v.tobytes()).hexdigest()) for k,v in arrays.items()}
    native=[]
    for epoch in sim.native_epochs:
        h=hashlib.sha256()
        for t,ids,v,g in epoch:
            h.update(np.float64(t).tobytes());h.update(np.asarray(ids,dtype=np.int64).tobytes())
            h.update(v.tobytes());h.update(g.tobytes())
        native.append(dict(length=len(epoch),sha256=h.hexdigest()))
    value=dict(time=sim.time,step_number=sim.step_number,config=asdict(sim.config),arrays=hashes,native=native,
        addresses=sim.addresses,fresh_spec=sim.fresh_spec,feedback_spec=sim.feedback_spec,
        post_spec=sim.post_spec,recorded_divisions=sim.recorded_divisions,event_audits=sim.event_audits,
        host={k:getattr(sim.host,k) for k in ('lineage','divisions','next_id','initial_volume')},
        random_states={k:getattr(sim.host,k).bit_generator.state for k in ('rng','fate_rng','signal_rng')},
        regulation=dict(time=sim.regulatory.time,ids=sim.regulatory.ids,c=sim.regulatory.c,
            events=sim.regulatory.events,statistics={k:getattr(sim.regulatory,k) for k in STATS}),
        tensor_dilution_error=float(getattr(sim,'_dilution_error',0.)),
        diagnostics={k:getattr(sim,k) for k in ('dilution_amount_error','volume_projection_max','clipped_fraction')})
    return json.loads(json.dumps(value))


def compare_snapshot(sim,folder):
    with (folder/'small.json').open() as f:small=json.load(f)
    assert sim.ids.tolist()==small['ids'],'Force prefix changed division correspondence'
    phase=np.load(folder/'phi.npy',mmap_mode='r');carry=np.load(folder/'carry.npy',mmap_mode='r')
    errors=dict(phase=0.,effective_phase=0.,
        polarity=float(np.max(abs(sim.polarity.cpu().numpy()-small['polarity']))),
        regulation=float(np.max(abs(np.log(sim.regulatory.concentrations(2).cpu().numpy()/np.array(small['regulation']))))))
    for i in range(len(sim.ids)):
        p=sim.phi[i].cpu().numpy();e=sim.phase_carry[i].cpu().numpy()
        errors['phase']=max(errors['phase'],float(np.max(abs(phase[i]-p))))
        errors['effective_phase']=max(errors['effective_phase'],float(np.max(abs(phase[i].astype(float)+carry[i]-p.astype(float)-e))))
    return errors


def validate_checkpoint(path,limits,steps=8):
    path=Path(path);begin=time.monotonic();scratch=path.with_name(path.stem+'-prefix-scratch');scratch.mkdir()
    expected=json.loads(path.with_suffix('.live.json').read_text())
    sim=ProliferationGpu.restore(path)
    assert fingerprint(sim)==expected,'Full live/checkpoint state mismatch'
    metadata=dict(time=sim.time,cells=len(sim.ids),active=len(sim.host.divisions))
    signatures=[];torch.cuda.reset_peak_memory_stats()
    for k in range(steps+1):
        if k:sim.step()
        folder=scratch/str(k);folder.mkdir();signatures.append(fingerprint(sim))
        np.save(folder/'phi.npy',sim.phi.cpu().numpy());np.save(folder/'carry.npy',sim.phase_carry.cpu().numpy())
        (folder/'small.json').write_text(json.dumps(dict(ids=sim.ids.tolist(),polarity=sim.polarity.cpu().tolist(),
            regulation=sim.regulatory.concentrations(2).cpu().tolist())))
    del sim;gc.collect();torch.cuda.empty_cache()
    # Independent restore of the same full state must reproduce every step.
    sim=ProliferationGpu.restore(path)
    for k in range(steps+1):
        if k:sim.step()
        assert fingerprint(sim)==signatures[k],'Restored/uninterrupted step differs'
    del sim;gc.collect();torch.cuda.empty_cache()
    sim=ProliferationGpu.restore(path);sim.original_spatial=True
    errors=dict.fromkeys(('phase','effective_phase','polarity','regulation'),0.)
    for k in range(steps+1):
        if k:sim.step()
        for name,value in compare_snapshot(sim,scratch/str(k)).items():errors[name]=max(errors[name],value)
    peak=torch.cuda.max_memory_allocated();del sim;gc.collect();torch.cuda.empty_cache()
    result=dict(**metadata,restart_exact=True,serial_validation=True,original_force_errors=errors,
        passed=max(errors.values())<limits['prefix'],steps=steps,seconds=time.monotonic()-begin,
        checkpoint=str(path),checkpoint_sha256=digest(path),peak_gpu_allocated_bytes=peak,
        live_signature_sha256=digest(path.with_suffix('.live.json')))
    path.with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    if not result['passed']:raise FloatingPointError('Original force prefix failed')
    shutil.rmtree(scratch)
    return result
