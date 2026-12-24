"""GPU engineering probe on the smaller historical grid; output contains no fate scores."""
from dataclasses import replace
import gc
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import torch

from embryo.entry_cue_gpu import EntryCueGpu, cleavage_frame
from embryo.proliferation_assays import schedule
from embryo.reporting import write_json
from . import entry_cue_part_b as B
from .zygote_profile_persistence import source
from .zygote_persistence_moving import PersistenceGpu, PulseState, birth_record, provenance
from .zygote_persistence_seed import ROOT


@torch.inference_mode()
def run():
    path = B.ROOT / 'benchmarks/entry-cue-part-b-screen-v1/oblique/latest.npz'
    sim = EntryCueGpu.restore(path)
    row, chemistry, initial, _, levels = source('oblique_fine')
    if len(sim.ids) != 32 or row['addresses'] != [sim.addresses[i] for i in sim.ids]:
        raise ValueError('Incorrect engineering source')
    sim.__class__ = PersistenceGpu
    sim.frame = cleavage_frame('oblique')
    sim.config = replace(sim.config, max_cells=64)
    sim.host.config = sim.config
    # Move a disposable engineering clock to one step before withdrawal. Its
    # synthetic pulse history is never admitted to the two scientific paths.
    sim.step_number = round(27/sim.config.dt)-1
    sim.time = sim.step_number*sim.config.dt
    sim.host.time, sim.host.step_number = sim.time, sim.step_number
    selected = sorted(sim.addresses.values())
    due = schedule(selected, first=27.01, spacing=.1)
    sim.post_spec = dict(condition='division', selected=selected, starting_addresses=selected,
                         origin=24., division_due=due, case='engineering')
    sim.host.due[:] = [due[sim.addresses[i]] for i in sim.ids]
    old = sim.regulatory
    r = PulseState.__new__(PulseState)
    r.levels = torch.as_tensor(levels, device=sim.device)
    r.__init__(sim.time, sim.ids.tolist(), old.v, old.g, torch.as_tensor(initial, device=sim.device), chemistry)
    r.q, r.u = old.q.clone(), old.u.clone()
    sim.regulatory = r
    sim.recorded_divisions = []
    sim.native_epochs = [[]]
    sim._record_native()
    sim.step()
    assert sim.time == 27
    with TemporaryDirectory(prefix='zygote-pulse-restart-') as directory:
        snapshot = Path(directory)/'temporary.npz'
        sim.checkpoint(snapshot)
        sim.step()
        expected = [v.cpu().numpy().copy() for v in
                    (sim.phi, sim.phase_carry, sim.regulatory.amounts[1], sim.regulatory.amounts[2])]
        del sim, old, r
        gc.collect()
        torch.cuda.empty_cache()
        sim = PersistenceGpu.resume(snapshot, 'engineering')
        sim.step()
        for a, b in zip((sim.phi, sim.phase_carry, sim.regulatory.amounts[1], sim.regulatory.amounts[2]), expected):
            np.testing.assert_array_equal(a.cpu().numpy(), b)
        while not sim.regulatory.events and sim.time < 29:
            sim.step()
        if not sim.regulatory.events:
            raise RuntimeError('No completed engineering division')
        event = sim.event_audits[-1]
        audit = birth_record(sim, event, chemistry)
        if audit['children'] != [audit['mother']+'0', audit['mother']+'1']:
            raise ValueError('Engineering daughter tracking failed')
        max_error = sim.regulatory.max_birth_log
    write_json(ROOT/'gpu-engineering.json', dict(grid=80, restart_exact=True, reached_division=True,
               max_birth_log=max_error, pulse_end=27., sample_birth=event['time'], scope='engineering only',
               provenance=provenance(), checked=B.now()))


if __name__ == '__main__':
    run()
