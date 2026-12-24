"""Repeat the fresh cue histories with an earlier 32-to-64 division wave."""
import argparse
from dataclasses import asdict, replace
from functools import lru_cache
from pathlib import Path
import time
import traceback
from types import FunctionType

import numpy as np
import torch

from embryo import proliferation_memory_gpu as memory
from embryo.fresh_regulatory_assays import event_gate, save_native
from embryo.proliferation_assays import schedule
from embryo.reporting import write_json
from . import fresh_spatial_cue_inheritance as original


E = original.E
ROOT = original.ROOT.with_name('fresh-division-during-formation-v1')
PROTOCOL = E.REPO/'docs/fresh_division_during_formation_protocol.md'
BACKEND = 'fresh-cue-overlapping-wave-v1'
ENTRY, FIRST_DUE, END = 16.2, 16.5, 23.85


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND,parent=original.provenance(),code_sha256=E.sha(Path(__file__)),
                protocol_sha256=E.sha(PROTOCOL))


class EarlyWave(original.FreshWave):
    numerical_backend = BACKEND

    def checkpoint(self,path):
        fn = memory.MemoryProliferationGpu.checkpoint
        FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance))(self,path)

    @classmethod
    def restore(cls,path):
        fn = memory.MemoryProliferationGpu.restore.__func__
        restore = FunctionType(fn.__code__,dict(fn.__globals__,BACKEND=BACKEND,provenance=provenance))
        return restore(cls,path,'cuda:0')


def change_schedule(sim,folder):
    seed = sim.config.seed
    prior = original.ROOT/f'h{seed}'
    first = E.R.read(prior/'mechanical-events.json')[:31]
    original_entry = E.R.read(prior/'observations'/f'{sim.step_number:06d}.json')
    new_entry = E.R.read(folder/'observations'/f'{sim.step_number:06d}.json')
    original_cue = E.R.read(prior/'cue.json')
    if (len(sim.event_audits)!=31 or sim.host.divisions
            or original_entry['addresses']!=new_entry['addresses']
            or any(any(e[k]!=old[k] for k in ('time','parent_address','child_addresses'))
                   for e,old in zip(sim.event_audits,first,strict=True))):
        raise ValueError('Observed prefix fails to reproduce the original lineage')
    amount_error = float(abs(np.log(np.asarray(new_entry['concentrations'])/
                                    original_entry['concentrations'])).max())
    volume_error = float(abs(np.asarray(new_entry['volumes'])/original_entry['volumes']-1).max())
    cue_error = float(abs(np.asarray(sim.fresh_spec['cue']['inherited_dose'])-
                           original_cue['inherited_dose']).max())
    if amount_error>=1e-5 or volume_error>=1e-8 or cue_error>=1e-10:
        raise ValueError(f'Entry concentrations, volumes or cue changed: {amount_error}, {volume_error}, {cue_error}')
    selected = [f'{j:05b}' for j in range(32)]
    if set(sim.addresses.values())!=set(selected):
        raise ValueError('Scheduled wave lacks all 32 maternal addresses')
    due = schedule(selected,first=FIRST_DUE,spacing=.1,seed=1301064)
    sim.config = sim.host.config = replace(sim.config,max_cells=64)
    sim.post_spec = dict(condition='division',selected=selected,origin=ENTRY,
                         starting_addresses=selected,division_due=due)
    sim.host.due[:] = [due[sim.addresses[int(cell)]] for cell in sim.ids]
    sim.validate_capabilities()
    write_json(folder/'matched-entry.json',dict(time=sim.time,births=31,volume_error=volume_error,
               marker_log_error=amount_error,cue_error=cue_error,due=due))


@torch.inference_mode()
def run(seed):
    folder = ROOT/f'h{seed}'
    folder.mkdir(parents=True,exist_ok=True)
    (folder/'observations').mkdir(exist_ok=True)
    if (folder/'complete.json').exists():
        return
    dt = original.DT
    checkpoint = folder/'latest.npz'
    if checkpoint.exists():
        sim = EarlyWave.restore(checkpoint)
    else:
        sim = original.start(seed)
        sim.__class__ = EarlyWave
    if sim.config.seed!=seed or sim.config.dt!=dt:
        raise ValueError('Wrong source seed or clock')
    if sim.step_number==0:
        original.save_labels(sim,folder)
        write_json(folder/'entry.json',dict(seed=seed,config=asdict(sim.config),backend=provenance(),
                   time=0.,device=torch.cuda.get_device_name()))
    checked = len(sim.event_audits)
    every = round(original.SAMPLE/dt)
    start_wave = round(ENTRY/dt)
    last = 0.
    for k in range(sim.step_number+1,round(END/dt)+1):
        sim.step()
        new = sim.event_audits[checked:]
        for event in new:
            event_gate(event)
        checked = len(sim.event_audits)
        if checked==1 and new:
            write_json(folder/'cue.json',sim.fresh_spec['cue'])
        if k%every==0 or new:
            original.save_labels(sim,folder)
        if k==start_wave:
            change_schedule(sim,folder)
            sim.checkpoint(checkpoint)
        elif k%round(3/dt)==0 and sim.fresh_spec['cue'] is not None:
            sim.checkpoint(checkpoint)
        if time.monotonic()-last>=30 or k==round(END/dt):
            write_json(folder/'progress.json',dict(time=sim.time,cells=len(sim.ids),births=checked,
                       rings=len(sim.host.divisions),step=k))
            print(seed,round(sim.time,6),len(sim.ids),flush=True)
            last = time.monotonic()
    if checked!=63 or len(sim.ids)!=64 or sim.host.divisions or set(sim.addresses.values())!={f'{i:06b}' for i in range(64)}:
        raise ValueError('Incomplete early division wave')
    if abs(sim.time-END)>1e-10 or sim.time-sim.event_audits[-1]['time']<3.:
        raise ValueError('Insufficient final observation')
    save_native(folder,sim)
    write_json(folder/'events.json',sim.regulatory.events)
    write_json(folder/'mechanical-events.json',sim.event_audits)
    write_json(folder/'lineage.json',sim.host.lineage)
    write_json(folder/'complete.json',dict(seed=seed,time=sim.time,cells=len(sim.ids),births=checked,
               cue=sim.fresh_spec['cue'],budget=sim.regulatory.max_budget_error,backend=provenance()))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('seeds',nargs='+',type=int,choices=original.HISTORIES)
    args=parser.parse_args()
    torch.set_num_threads(1)
    for seed in args.seeds:
        try:
            run(seed)
        except Exception:
            write_json(ROOT/f'h{seed}'/'failure.json',dict(traceback=traceback.format_exc()))
            raise
