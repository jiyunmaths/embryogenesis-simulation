"""Run the registered zygote-to-tissue mechanochemical pilot."""
import argparse
from dataclasses import asdict, replace
import fcntl
from functools import lru_cache
from pathlib import Path
import time
import traceback
from types import FunctionType

import numpy as np
import torch

from embryo import proliferation_memory_gpu as memory
from embryo.fresh_regulatory_assays import event_gate, observe, save_native
from embryo.proliferation_assays import schedule
from embryo.reporting import write_json
from embryo.shape import axial_angle
from . import fresh_spatial_cue_inheritance as original
from .fresh_division_control_shape_replay import endpoint_metrics
from .fresh_division_tension_feedback import select_preparation
from . import zygote_to_tissue_workspace as workspace


E = original.E
ROOT = original.ROOT.with_name('zygote-to-tissue-v2')
PROTOCOL = E.REPO/'docs/zygote_to_tissue_protocol.md'
BACKEND = 'zygote-to-tissue-v2'
SEED = 1307
WAVE, FIRST_DUE, LATE, END = 16.8, 17.1, 24., 27.
BRANCHES = ('control', 'plus', 'minus', 'zero')
GAIN = dict(cg=.25, ca=.35, chi=0.)


@lru_cache(maxsize=1)
def provenance():
    return dict(backend=BACKEND, parent=original.provenance(),
                protocol_sha256=E.sha(PROTOCOL), code_sha256=E.sha(Path(__file__)),
                shape_sha256=E.sha(Path(endpoint_metrics.__code__.co_filename)),
                preparation_sha256=E.sha(Path(select_preparation.__code__.co_filename)),
                workspace={p.name:E.sha(p) for p in (Path(workspace.__file__),
                                                    Path(workspace.__file__).with_suffix('.cu'))})


class TissueWave(original.FreshWave):
    numerical_backend = BACKEND
    step = workspace.step

    def checkpoint(self, path):
        fn = memory.MemoryProliferationGpu.checkpoint
        FunctionType(fn.__code__, dict(fn.__globals__, BACKEND=BACKEND, provenance=provenance))(self, path)

    @classmethod
    def restore(cls, path):
        fn = memory.MemoryProliferationGpu.restore.__func__
        restore = FunctionType(fn.__code__, dict(fn.__globals__, BACKEND=BACKEND, provenance=provenance))
        return restore(cls, path, 'cuda:0')


def schedule_wave(sim):
    selected = [f'{j:05b}' for j in range(32)]
    if (set(sim.addresses.values())!=set(selected) or sim.host.divisions
            or len(sim.event_audits)!=31):
        raise ValueError('The registered wave entry requires a finished 32-cell tree')
    due = schedule(selected, first=FIRST_DUE, spacing=.1, seed=1301064)
    sim.config = sim.host.config = replace(sim.config, max_cells=64)
    sim.post_spec.update(condition='division', selected=selected, origin=WAVE,
                         starting_addresses=selected, division_due=due)
    sim.host.due[:] = [due[sim.addresses[int(cell)]] for cell in sim.ids]
    sim.validate_capabilities()


def save_row(sim, folder, coordinates, *, shape, include_cells=False):
    row = observe(sim, E.chemistry())
    quality = sim.audit()
    coarse, fine = [np.asarray(row['paths'][str(j)]['concentrations']) for j in (1, 2)]
    log_error = float(np.max(abs(np.log(coarse/fine))))
    if (quality['max_volume_error']>=.05 or quality['min_radius']<4
            or log_error>=.001 or sim.regulatory.max_budget_error>=1e-8):
        raise FloatingPointError(f'Invalid sampled geometry or chemistry at {sim.time}: {quality}, {log_error}')
    tissue, cells = endpoint_metrics(sim, coordinates, include_cells) if shape else (None, [])
    if tissue is not None:
        cue = sim.fresh_spec['cue']
        tissue['angle_to_first_cleavage'] = axial_angle(
            tissue['principal_axis'], None if cue is None else cue['axis'])
    write_json(folder/'observations'/f'{sim.step_number:06d}.json', dict(
        time=sim.time, addresses=row['addresses'], ids=row['ids'], volumes=row['volumes'],
        concentrations=fine, log_concentration_sd=np.log(fine).std(axis=2),
        dividing_ids=row['dividing_ids'], max_online_log=log_error,
        quality=quality, transport_residual=row['transport_residual'],
        conductance=row['conductance'], boundary=row['boundary_occupancy'],
        tissue=tissue, cells=cells))


def report(sim, folder):
    write_json(folder/'progress.json', dict(time=sim.time, end=END, cells=len(sim.ids),
        births=len(sim.event_audits), rings=len(sim.host.divisions), step=sim.step_number))
    print(folder.name, f't={sim.time:.6f}', len(sim.ids), 'cells', flush=True)


def make_prefix():
    folder = ROOT/'prefix'
    checkpoint = folder/'first-cleavage.npz'
    if checkpoint.is_file():
        return
    (folder/'observations').mkdir(parents=True, exist_ok=True)
    sim = original.start(SEED)
    sim.__class__ = TissueWave
    coordinates = sim.xyz.cpu().numpy()
    dt = sim.config.dt
    write_json(folder/'entry.json', dict(config=asdict(sim.config), device=torch.cuda.get_device_name(),
                                       time=sim.time, cells=len(sim.ids), backend=provenance()))
    save_row(sim, folder, coordinates, shape=True)
    cadence = round(original.SAMPLE/dt)
    last = 0.
    while not sim.event_audits:
        if sim.time>=WAVE:
            raise RuntimeError('First cleavage did not finish before the registered wave')
        sim.step()
        for birth in sim.event_audits:
            event_gate(birth)
        if sim.step_number%cadence==0 or sim.event_audits:
            save_row(sim, folder, coordinates, shape=True)
        if time.monotonic()-last>=30 or sim.event_audits:
            report(sim, folder)
            last = time.monotonic()
    write_json(ROOT/'cue.json', sim.fresh_spec['cue'])
    sim.checkpoint(checkpoint)
    write_json(folder/'complete.json', dict(time=sim.time, cells=len(sim.ids),
                                          births=len(sim.event_audits)))


def run_branch(branch):
    folder = ROOT/branch
    (folder/'observations').mkdir(parents=True, exist_ok=True)
    if (folder/'complete.json').exists():
        return
    checkpoint = folder/'latest.npz'
    if checkpoint.is_file():
        sim = TissueWave.restore(checkpoint)
    else:
        sim = TissueWave.restore(ROOT/'prefix'/'first-cleavage.npz')
        if branch!='control':
            select_preparation(sim.regulatory, original.ARMS.index(branch))
            n_star = sim.feedback_spec['n_star']
            del sim.feedback_spec
            sim.attach_feedback(dict(**GAIN, n_star=n_star, origin=sim.time, ramp_duration=.3))
        sim.post_spec['study_branch'] = branch
        write_json(folder/'entry.json', dict(time=sim.time, cells=len(sim.ids),
                   feedback=sim.feedback_spec, preparations=list(original.ARMS) if branch=='control' else [branch],
                   device=torch.cuda.get_device_name(), backend=provenance()))
        sim.checkpoint(checkpoint)
    if sim.config.seed!=SEED or sim.post_spec['study_branch']!=branch:
        raise ValueError('Checkpoint is from a different pilot branch')
    coordinates = sim.xyz.cpu().numpy()
    dt = sim.config.dt
    cadence, checkpoint_cadence = (round(t/dt) for t in (original.SAMPLE, 3.))
    wave, late, end = (round(t/dt) for t in (WAVE, LATE, END))
    checked = len(sim.event_audits)
    last = 0.
    for tick in range(sim.step_number+1, end+1):
        sim.step()
        births = sim.event_audits[checked:]
        for birth in births:
            event_gate(birth)
        checked = len(sim.event_audits)
        if tick%cadence==0 or births:
            save_row(sim, folder, coordinates, shape=tick%cadence==0, include_cells=tick==end)
        if tick==wave:
            schedule_wave(sim)
        if tick==late and (checked!=63 or sim.host.divisions):
            raise ValueError('Division did not finish before the registered late window')
        if tick%checkpoint_cadence==0 or tick==wave or tick==end:
            sim.checkpoint(checkpoint)
        if time.monotonic()-last>=30 or tick==end:
            report(sim, folder)
            last = time.monotonic()
    if (checked!=63 or sim.host.divisions or abs(sim.time-END)>1e-10
            or set(sim.addresses.values())!={f'{i:06b}' for i in range(64)}):
        raise ValueError('Incomplete zygote-to-tissue trajectory')
    save_native(folder, sim)
    write_json(folder/'events.json', sim.regulatory.events)
    write_json(folder/'mechanical-events.json', sim.event_audits)
    write_json(folder/'complete.json', dict(seed=SEED, time=sim.time, cells=len(sim.ids),
               births=checked, budget=sim.regulatory.max_budget_error, backend=provenance()))


@torch.inference_mode()
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prefix-only', action='store_true')
    args = parser.parse_args()
    if not torch.cuda.is_available():
        raise SystemExit('A CUDA device is required for the coupled pilot')
    torch.set_num_threads(1)
    ROOT.mkdir(parents=True, exist_ok=True)
    with (ROOT/'runner.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        registration = dict(seed=SEED, branches=list(BRANCHES), gains=GAIN, wave=WAVE, end=END,
                            device=torch.cuda.get_device_name(), backend=provenance())
        record = ROOT/'registration.json'
        if record.exists() and E.R.read(record)!=registration:
            raise ValueError('The saved pilot registration differs from this run')
        write_json(record, registration)
        for branch in ('prefix', *(() if args.prefix_only else BRANCHES)):
            try:
                write_json(ROOT/'status.json', dict(active=branch, stage='mechanics'))
                if branch=='prefix':
                    make_prefix()
                else:
                    run_branch(branch)
                (ROOT/branch/'failure.json').unlink(missing_ok=True)
            except Exception:
                write_json(ROOT/branch/'failure.json', dict(traceback=traceback.format_exc()))
                write_json(ROOT/'status.json', dict(active=branch, stage='failed'))
                raise
        write_json(ROOT/'status.json', dict(active=None, stage='prefix_complete' if args.prefix_only
                                          else 'mechanics_complete'))


if __name__=='__main__':
    main()
