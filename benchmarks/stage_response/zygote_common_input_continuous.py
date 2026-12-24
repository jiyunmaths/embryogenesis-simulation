"""Generate a delayed but continuously evolving 3D division wave."""
import argparse
from functools import lru_cache
import json
import math
import time
import traceback
from pathlib import Path
from types import FunctionType

import numpy as np
import torch

from embryo import proliferation_memory_gpu as memory
from embryo.fresh_regulatory_assays import event_gate, observe, save_native
from embryo.moving_cue_gpu import Candidate, speed
from embryo.proliferation_gpu import validate_schedule
from embryo.reporting import write_json
from . import zygote_common_input_memory as assay
from . import zygote_wave_workspace as workspace


BACKEND = 'continuous-common-input-wave-v1'
START, END, DELAY = assay.START, assay.CONTINUOUS.end, 2.5
SAMPLE = .009375
CHECK = .075
ROOT = assay.CONTINUOUS.output/'geometry'
LEGACY_ENDPOINT_SOURCE = '49b2a6692bc4876165b88352d1214eea44ce0fff7e3787da31b1e29302ce8619'


@lru_cache(maxsize=1)
def provenance():
    source = Path(__file__)
    return dict(backend=BACKEND, parent=speed.provenance(),
                workspace=workspace.provenance(), source=assay.E.sha(source),
                protocol=assay.E.sha(assay.CONTINUOUS.protocol))


class DelayedWave(Candidate):
    numerical_backend = BACKEND
    speed_variant = 'combined'
    step = workspace.CompactWave.step
    _allocate = workspace.CompactWave._allocate
    refresh = workspace.CompactWave.refresh
    capture_event = False

    def matrices(self):
        if self._transport is None:
            self._transport = super().matrices()
        return self._transport

    def _complete_division(self, *args, **kwargs):
        self.capture_event = True
        try:
            self.matrices()
            # Cache the pre-birth transport, then release replaceable dense arrays.
            for name in ('h','shell','shell2','gamma','updated','partial','excluded'):
                delattr(self,name)
            super()._complete_division(*args, **kwargs)
        finally:
            self.capture_event = False

    def _record_native(self):
        epoch = self.native_epochs[-1]
        stride = round(SAMPLE/self.config.dt)
        brackets_endpoint = self.step_number >= math.ceil(END/self.config.dt)-1
        if self.capture_event or not epoch or not self.step_number % stride or brackets_endpoint:
            if not epoch or epoch[-1][0] != self.regulatory.time:
                super()._record_native()

    def checkpoint(self, path):
        fn = memory.MemoryProliferationGpu.checkpoint
        FunctionType(fn.__code__, dict(fn.__globals__, BACKEND=BACKEND, provenance=provenance))(self,path)

    @classmethod
    def restore(cls, path, device='cuda:0'):
        fn = memory.MemoryProliferationGpu.restore.__func__
        with np.load(path) as data:
            declared = json.loads(str(data['backend_provenance']))
            saved = json.loads(str(data['metadata']))
        expected = provenance()
        legacy = dict(expected, source=LEGACY_ENDPOINT_SOURCE)
        if declared == legacy and saved['time'] < END-.075:
            # All saved steps precede the changed endpoint handling.
            expected = legacy
        return FunctionType(fn.__code__, dict(fn.__globals__, BACKEND=BACKEND,
                            provenance=lambda: expected))(cls,path,device)


class SeedMemory(DelayedWave):
    numerical_backend = memory.BACKEND


class SeedCandidate(DelayedWave):
    numerical_backend = Candidate.numerical_backend


def starting_wave(original, history):
    source = original/'initial.npz'
    signature = assay.E.R.read(original/'initial.json')
    if not signature['passed'] or signature['checkpoint_sha256'] != assay.E.sha(source):
        raise ValueError('Source validation or checkpoint fingerprint failed')
    with np.load(source) as data:
        tag = str(data['numerical_backend'])
        metadata = json.loads(str(data['metadata']))
    if tag == memory.BACKEND:
        sim = memory.MemoryProliferationGpu.restore.__func__(SeedMemory,source)
    elif tag == Candidate.numerical_backend:
        sim = Candidate.restore.__func__(SeedCandidate,source)
    else:
        raise ValueError('Unrecognized source backend')
    sim.__class__ = DelayedWave
    if (sim.time != START or metadata['config']['seed'] != history or len(sim.ids)!=32
            or any(sim.feedback_spec[key] for key in ('cg','ca','chi'))
            or sim.host.divisions or sim.speed_variant != 'combined'):
        raise ValueError('Wrong continuously evolving entry')
    selected = sim.post_spec['selected']
    due = {address:t+DELAY for address,t in sim.post_spec['division_due'].items()}
    validate_schedule(selected,START,due)
    sim.post_spec = dict(sim.post_spec, division_due=due)
    sim.host.due[:] = [due[sim.addresses[int(cell)]] for cell in sim.ids]
    return sim, signature['checkpoint_sha256']


@torch.inference_mode()
def run(history, clock):
    folder = ROOT/f'h{history}-{clock}'
    folder.mkdir(parents=True,exist_ok=True)
    if (folder/'complete.json').exists():
        return
    original = assay.archived_folder(history,clock)
    c = assay.E.chemistry()
    checkpoint = folder/'latest.npz'
    if checkpoint.exists():
        sim = DelayedWave.restore(checkpoint)
        entry = assay.E.R.read(folder/'entry.json')
        failure = folder/'failure.json'
        if failure.exists():
            failure.rename(folder/'previous-failure.json')
        write_json(folder/'restart.json',dict(time=sim.time,checkpoint_sha256=assay.E.sha(checkpoint),
                   exact_endpoint=END,method='Bracket t=26.5 with adjacent mechanics steps'))
    else:
        sim, digest = starting_wave(original,history)
        source = next(row for row in assay.E.R.read(original/'history.json') if row['time']==START)
        first = observe(sim,c)
        for key in ('ids','addresses','volumes','conductance','q','u','paths'):
            if first[key] != source[key]:
                raise ValueError('Continuous wave changed the starting '+key)
        entry = dict(source=str(original/'initial.npz'), source_sha256=digest, time=START,
                     due=sim.post_spec['division_due'], gpu=torch.cuda.get_device_name(),
                     numerical_backend=provenance())
        write_json(folder/'entry.json',entry)
        checkpoint_state = dict(time=sim.time,births=0,cells=32)
        write_json(folder/'progress.json',checkpoint_state)
    dt = sim.config.dt
    first_step = round(START/dt)
    final_step = math.ceil(END/dt)
    every = round(CHECK/dt)
    milestone = round(1.5/dt)
    checked = len(sim.event_audits)
    last_progress = time.monotonic()
    for step in range(sim.step_number+1,final_step+1):
        sim.step()
        for e in sim.event_audits[checked:]:
            event_gate(e)
        checked = len(sim.event_audits)
        if (step-first_step)%every==0 or step==final_step:
            quality = sim.audit()
            if (quality['max_volume_error']>=.05 or quality['min_radius']<4
                    or quality['dilution_amount_error']>2e-14):
                raise FloatingPointError(f'Mechanical quality failed at {sim.time}: {quality}')
            sample = observe(sim,c)
            write_json(folder/'sample-last.json',dict(time=sim.time,quality=quality,
                       boundary=sample['boundary_occupancy'],transport=sample['transport_residual']))
        if time.monotonic()-last_progress>=30 or step==final_step:
            status = dict(time=sim.time,cells=len(sim.ids),births=checked-31,
                          active_rings=len(sim.host.divisions),steps_completed=step-first_step,
                          gpu_peak_bytes=torch.cuda.max_memory_allocated())
            write_json(folder/'progress.json',status)
            print(history,clock,round(sim.time,6),len(sim.ids),flush=True)
            last_progress = time.monotonic()
        if (step-first_step)%milestone==0:
            sim.checkpoint(checkpoint)
    if checked!=63 or len(sim.ids)!=64 or sim.host.divisions or sim.step_number!=final_step:
        raise ValueError('Incomplete continuous division wave')
    if any(e['time']<=assay.CONTINUOUS.withdrawal for e in sim.event_audits[31:]):
        raise ValueError('Unexpected division during pulse')
    if any(not epoch or i and epoch[0][0]!=sim.regulatory.events[i-1]['time']
           or i<63 and epoch[-1][0]!=sim.regulatory.events[i]['time']
           for i,epoch in enumerate(sim.native_epochs)):
        raise ValueError('Geometry archive is missing a division boundary')
    if len(sim.native_epochs)!=64 or not sim.native_epochs[-1][-2][0] <= END <= sim.native_epochs[-1][-1][0]:
        raise ValueError('Final mechanics steps do not bracket the scoring time')
    save_native(folder,sim)
    history_rows = [row for row in assay.E.R.read(original/'history.json') if row['time']<=START]
    write_json(folder/'history.json',history_rows)
    write_json(folder/'events.json',sim.regulatory.events)
    write_json(folder/'mechanical-events.json',sim.event_audits)
    write_json(folder/'complete.json',dict(time=END,mechanical_final_time=sim.time,
               endpoint_bracket=[r[0] for r in sim.native_epochs[-1][-2:]],
               cells=len(sim.ids),births=checked-31,
               first_birth=sim.event_audits[31]['time'],last_birth=sim.event_audits[-1]['time'],
               total_mechanical_steps=final_step-first_step,geometry_sample_interval=SAMPLE,
               dt=dt, provenance=provenance(), entry=entry))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('history',type=int,choices=assay.STUDIES)
    p.add_argument('--clocks',nargs='+',choices=assay.E.CLOCKS,default=assay.E.CLOCKS)
    args = p.parse_args()
    torch.set_num_threads(1)
    for clock in args.clocks:
        try:
            run(args.history,clock)
        except Exception:
            write_json(ROOT/f'h{args.history}-{clock}'/'failure.json',dict(traceback=traceback.format_exc()))
            raise
