"""One moving 32-to-64 tissue per clock, carrying all pulse and sham preparations."""
import argparse
from dataclasses import replace
import fcntl
from functools import lru_cache
import gc
import os
from pathlib import Path
import time
import traceback
from types import FunctionType

import numpy as np
import torch

from embryo import proliferation_memory_gpu as memory
from embryo.entry_cue_gpu import EntryCueGpu, cleavage_frame
from embryo.fresh_regulatory_assays import event_gate, observe
from embryo.moving_cue_gpu import Candidate, speed
from embryo.proliferation_assays import schedule
from embryo.regulatory_torch import OnlineRegulatoryState, TorchAmountNetwork
from embryo.reporting import write_json
from . import entry_cue_part_b as B
from .zygote_cue_mixing_fields import OUTPUT as MIXING
from .zygote_profile_persistence import ARMS, END, START, WITHDRAW, categories, source
from .zygote_persistence_scores import trace, compare
from .zygote_persistence_seed import CASES, PROTOCOL, ROOT, prepare


BACKEND = 'entry-cue-reciprocal-pulse-division-v1'


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND, parent=speed.provenance(), protocol=B.sha(PROTOCOL),
                sources={p:B.sha(Path(__file__).with_name(p)) for p in
                         ('zygote_profile_persistence.py', 'zygote_persistence_moving.py',
                          'zygote_persistence_scores.py', 'zygote_persistence_seed.py')})


class PulseNetwork(TorchAmountNetwork):
    def rhs_and_budget(self, amounts):
        derivative, ledger = super().rhs_and_budget(amounts)
        N, G, F = (amounts / self.scale).unbind(-2)
        sensed = torch.where(self.levels > 0, self.levels, F)
        c = self.c
        derivative[..., 0, :] = self.v * (c['alpha'] / (1 + (sensed*G/c['K']**2).square()) - N)
        derivative[..., 1, :] = self.v * (sensed / (1 + N.square()) - G) / c['tau_g']
        return derivative, ledger


class PulseState(OnlineRegulatoryState):
    def model(self, volumes, conductance):
        if self.time >= WITHDRAW - 1e-12:
            return super().model(volumes, conductance)
        model = PulseNetwork(volumes, conductance, self.q, self.u, self.c)
        model.levels = self.levels
        return model

    def advance_to(self, timepoint, volumes, conductance):
        if self.time < WITHDRAW - 1e-12 and timepoint > WITHDRAW + 1e-12:
            raise ValueError('A regulatory step crossed the withdrawal boundary')
        super().advance_to(timepoint, volumes, conductance)


class PersistenceGpu(Candidate):
    numerical_backend = BACKEND

    def divide(self, index, direction=None):
        if self.addresses[int(self.ids[index])] not in self.post_spec['selected']:
            raise ValueError('Only starting mothers may divide')
        return EntryCueGpu.divide(self, index, direction)

    def _record_native(self):
        # The online solver has already consumed each native step. Preserve both
        # ends of each event interval in restart files and the separate sampled trace.
        epoch = self.native_epochs[-1]
        r = self.regulatory
        knot = (r.time, r.ids.copy(), r.v.cpu().numpy(), r.g.cpu().numpy())
        if len(epoch) < 2:
            epoch.append(knot)
        else:
            epoch[-1] = knot

    def checkpoint(self, path):
        writer = memory.MemoryProliferationGpu.checkpoint
        namespace = dict(writer.__globals__, BACKEND=BACKEND, provenance=provenance)
        FunctionType(writer.__code__, namespace)(self, path)

    @classmethod
    def resume(cls, path, case):
        loader = memory.MemoryProliferationGpu.restore.__func__
        namespace = dict(loader.__globals__, BACKEND=BACKEND, provenance=provenance)
        sim = FunctionType(loader.__code__, namespace)(cls, path, 'cuda:0')
        if sim.time < WITHDRAW or sim.post_spec['case'] != case:
            raise ValueError('Incorrect pulse checkpoint')
        sim.frame = cleavage_frame('oblique')
        # Only post-withdrawal checkpoints are written. All sensing is native.
        return sim


def attach(case, folder):
    seed = B.read(folder / 'seed.json')
    checkpoint = folder / 't24.npz'
    if B.sha(checkpoint) != seed['checkpoint_sha256'] or seed['protocol_sha256'] != B.sha(PROTOCOL):
        raise ValueError('Changed t=24 reconstruction')
    orig, chemistry, initial, _, levels = source(case)
    sim = EntryCueGpu.restore(checkpoint)
    if (sim.time != START or sim.ids.tolist() != orig['ids'] or sim.host.divisions
            or any(sim.feedback_spec[key] for key in ('cg', 'ca', 'chi'))):
        raise ValueError('An intact feedback-off starting geometry is required')
    old = sim.regulatory
    sim.__class__ = PersistenceGpu
    sim.frame = cleavage_frame('oblique')
    sim.config = replace(sim.config, max_cells=64)
    sim.host.config = sim.config
    selected = sorted(sim.addresses.values())
    due = schedule(selected, first=28., spacing=.1, seed=1203064)
    sim.post_spec = dict(condition='division', selected=selected, origin=START, starting_addresses=selected,
                         source=str(checkpoint), source_sha256=seed['checkpoint_sha256'], division_due=due, case=case)
    sim.host.due[:] = [due[sim.addresses[int(i)]] for i in sim.ids]
    r = PulseState.__new__(PulseState)
    r.levels = torch.as_tensor(levels, device=sim.device)
    r.__init__(START, orig['ids'], old.v, old.g, torch.as_tensor(initial, device=sim.device), chemistry)
    r.q, r.u = old.q.clone(), old.u.clone()
    sim.regulatory = r
    sim.native_epochs = [[]]
    sim._record_native()
    sim.recorded_divisions = []
    sim.validate_capabilities()
    return sim


def observation(sim, chemistry, folder, index):
    # Reuse the parent study's checks on field connectivity, boundary, polarity and conservative flux.
    physical = observe(sim, chemistry)
    row = dict(time=sim.time, addresses=physical['addresses'], ids=physical['ids'],
               volumes=physical['volumes'], conductance=physical['conductance'], q=physical['q'], u=physical['u'],
               boundary_occupancy=physical['boundary_occupancy'], transport_residual=physical['transport_residual'],
               quality=sim.audit(), rings=len(sim.host.divisions))
    for parts in (1, 2):
        row[f'y{parts}'] = physical['paths'][str(parts)]['concentrations']
    write_json(folder / f'sample-{index:03}.json', row)


def birth_record(sim, mechanical, chemistry):
    event_gate(mechanical)
    r = sim.regulatory.events[-1]
    # Several simultaneous abscissions can occur within one step.
    if r['parent'] != mechanical['parent']:
        r = next(e for e in reversed(sim.regulatory.events) if e['parent'] == mechanical['parent'])
    parent_index = r['ids_before'].index(mechanical['parent'])
    row = dict(time=mechanical['time'], mother=mechanical['parent_address'], children=mechanical['child_addresses'],
               fraction=mechanical['actual_fraction'], neck=mechanical['neck'], overlap=mechanical['overlap'])
    for k in (1, 2):
        concentrations = (np.array(r['paths'][str(k)]['before']) /
                          (np.array([1., 1., chemistry['eta']])[:, None] * r['volumes_before']))
        row[f'y{k}'] = concentrations[:, :, parent_index]
        row[f'labels{k}'] = categories(concentrations, chemistry)[:, parent_index]
        row[f'daughter_y{k}'] = (np.array(r['paths'][str(k)]['after']) /
            (np.array([1., 1., chemistry['eta']])[:, None] * r['volumes_after']))[
                :, :, [r['ids_after'].index(child) for child in mechanical['children']]]
    return row


def run_case(case):
    folder = ROOT / case
    reg = B.read(B.REG)
    chemistry = reg['chemistry']
    while not (folder/'seed.json').is_file():
        if (folder/'prepare-failure.json').exists():
            raise RuntimeError(f'{case}: source reconstruction failed')
        try:
            # A live preparer owns its own lock. If its process was interrupted
            # without an error report, this coordinator can resume from the original.
            prepare(case)
        except BlockingIOError:
            time.sleep(15)
    if (folder/'moving.json').exists():
        result = B.read(folder/'moving.json')
        if result['provenance'] != provenance():
            raise ValueError('Changed completed run provenance')
        return
    restart = folder / 'moving-latest.npz'
    sim = PersistenceGpu.resume(restart, case) if restart.exists() else attach(case, folder)
    every = round(.075 / sim.config.dt)
    start = round(START / sim.config.dt)
    stop = round(END / sim.config.dt)
    samples = folder / 'samples'
    samples.mkdir(exist_ok=True)
    if sim.step_number == start:
        observation(sim, chemistry, samples, 0)
    last_update = 0.
    previous = len(sim.event_audits)
    for step in range(sim.step_number+1, stop+1):
        sim.step()
        if len(sim.event_audits) > previous:
            for e in sim.event_audits[previous:]:
                row = birth_record(sim, e, chemistry)
                write_json(folder / f"birth-{row['mother']}.json", row)
            previous = len(sim.event_audits)
        if (step-start) % every == 0:
            observation(sim, chemistry, samples, (step-start)//every)
        if step in [round(t / sim.config.dt) for t in (27., 30., 33.)]:
            sim.checkpoint(restart)
        if time.monotonic() - last_update >= 30 or step == stop:
            write_json(folder/'moving-progress.json', dict(time=sim.time, cells=len(sim.ids),
                       rings=len(sim.host.divisions), post_withdrawal_births=len(sim.regulatory.events), updated=B.now()))
            last_update = time.monotonic()
    if sim.host.divisions or len(sim.ids) != 64 or len(sim.regulatory.events) != 32:
        raise ValueError('Incomplete 32-to-64 wave at t=36')
    records = [B.read(samples/f'sample-{j:03}.json') for j in range(161)]
    births = {r['mother']: r for r in (B.read(p) for p in sorted(folder.glob('birth-*.json')))}
    primary = trace(case, records, births, chemistry)
    difference = max(float(np.max(abs(np.log(np.array(r['y1'])/r['y2'])))) for r in records)
    primary.update(substep_max_log=difference, substep_family_comparison=compare(primary, trace(
        case, records, births, chemistry, parts=1)), max_ligand_budget=sim.regulatory.max_budget_error,
        max_birth_log=sim.regulatory.max_birth_log, max_event_error=sim.regulatory.max_event_error,
        max_volume_adjustment=sim.regulatory.max_volume_adjustment,
        inputs=dict(source=B.sha(MIXING/case/'result.json'), seed=B.read(folder/'seed.json')),
        arms=ARMS, provenance=provenance(), completed=B.now())
    write_json(folder/'moving.json', primary)


def cross_clock():
    files = [ROOT/case/'moving.json' for case in CASES]
    if not all(path.is_file() for path in files):
        return
    fine, refined = [B.read(p) for p in files]
    paired = compare(fine, refined)
    maximum, unmatched, discrepancies = 0., 0, 0
    chemistry = B.read(B.REG)['chemistry']
    for j in range(161):
        a, b = [B.read(ROOT/case/'samples'/f'sample-{j:03}.json') for case in CASES]
        common = sorted(set(a['addresses']) & set(b['addresses']))
        unmatched += len(set(a['addresses']) ^ set(b['addresses']))
        if common:
            av, bv = [np.array(r['y2'])[:, :, [r['addresses'].index(s) for s in common]] for r in (a,b)]
            maximum = max(maximum, float(np.max(abs(np.log(av/bv)))))
            discrepancies += int(np.count_nonzero(categories(av, chemistry) != categories(bv, chemistry)))
    paired.update(max_common_log=maximum, unmatched_addresses=unmatched, discordant_common_labels=discrepancies,
                  substep_max_log=[r['substep_max_log'] for r in (fine, refined)], finished=B.now())
    write_json(ROOT/'clock-comparison.json', paired)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cases', nargs='+', choices=CASES, default=list(CASES))
    args = parser.parse_args()
    if os.environ.get('CUDA_VISIBLE_DEVICES') != B.read(B.REG)['gpu_uuid']:
        raise RuntimeError('The 64-cell continuation requires the 1080 Ti')
    with (ROOT/'moving.lock').open('a') as lock, torch.inference_mode():
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        for case in args.cases:
            try:
                write_json(ROOT/'moving-status.json', dict(case=case, status='awaiting seed or continuing',
                           source=case, started=B.now()))
                run_case(case)
            except Exception:
                write_json(ROOT/case/'moving-failure.json', dict(time=B.now(), error=traceback.format_exc()))
                write_json(ROOT/'moving-status.json', dict(case=case, status='failed', time=B.now()))
                raise
            gc.collect()
            torch.cuda.empty_cache()
        cross_clock()
        write_json(ROOT/'moving-status.json', dict(status='complete', cases=args.cases, time=B.now()))
