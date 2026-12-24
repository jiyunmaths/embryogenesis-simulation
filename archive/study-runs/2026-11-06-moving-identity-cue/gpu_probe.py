"""Serial actual-state probes for finite-cue mechanics and lossless restarts.

This helper launches no full trajectory. All large temporary snapshots remain
under the caller's study root, and successful probes remove only their own
scratch directory. Failed snapshots and evidence are retained.
"""
import argparse
import copy
from datetime import datetime, timezone
import gc
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
import time
import traceback

import numpy as np
import torch

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO))
from embryo.moving_cue_gpu import MovingCueGpu, fingerprint, provenance, _source
from embryo.moving_cue_state import CUE_ARRAYS
from embryo.proliferation_memory_validation import fingerprint as parent_fingerprint


TOLERANCE = 1e-5


def now():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix+'.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def release():
    gc.collect()
    torch.cuda.empty_cache()


def _small(sim):
    r = sim.regulatory
    return dict(time=sim.time, ids=sim.ids.tolist(), polarity=sim.polarity.cpu().tolist(),
        concentrations={str(p): r.concentrations(p).cpu().tolist() for p in (1, 2)},
        amounts={str(p): r.amounts[p].cpu().tolist() for p in (1, 2)},
        corrections={str(p): r.corrections[p].cpu().tolist() for p in (1, 2)},
        budgets={str(p): r.budgets[p].cpu().tolist() for p in (1, 2)},
        budget_corrections={str(p): r.budget_corrections[p].cpu().tolist() for p in (1, 2)},
        cue={key: {str(p): value.cpu().tolist() for p, value in getattr(r, key).items()}
             for key in CUE_ARRAYS},
        cue_event_count=len(sim.cue_events), withdrawal=r.cue_spec['withdrawal'])


def _compare(sim, folder):
    reference = read(folder/'small.json')
    actual = _small(sim)
    if actual['ids'] != reference['ids'] or actual['time'] != reference['time']:
        raise FloatingPointError('Original arithmetic changed birth correspondence or clock')
    errors = dict(phase=0., phase_carry=0., effective_phase=0., polarity=float(np.max(
        abs(np.asarray(actual['polarity'])-reference['polarity']))), regulation=0.,
        amounts=0., corrections=0., budgets=0., budget_corrections=0.,
        reservoir=0., reservoir_corrections=0., transfers=0., transfer_corrections=0., initial_reservoir=0.)
    phase = np.load(folder/'phi.npy', mmap_mode='r')
    carry = np.load(folder/'carry.npy', mmap_mode='r')
    if phase.shape != tuple(sim.phi.shape) or carry.shape != tuple(sim.phase_carry.shape):
        raise FloatingPointError('Original arithmetic changed phase/carry correspondence')
    for i in range(len(sim.ids)):
        p, e = sim.phi[i].cpu().numpy(), sim.phase_carry[i].cpu().numpy()
        errors['phase'] = max(errors['phase'], float(np.max(abs(phase[i]-p))))
        errors['phase_carry'] = max(errors['phase_carry'], float(np.max(abs(carry[i]-e))))
        errors['effective_phase'] = max(errors['effective_phase'], float(np.max(
            abs(phase[i].astype(float)+carry[i]-p.astype(float)-e))))
    for parts in ('1', '2'):
        errors['regulation'] = max(errors['regulation'], float(np.max(abs(np.log(
            np.asarray(actual['concentrations'][parts])/reference['concentrations'][parts])))))
        for key in ('amounts', 'corrections', 'budgets', 'budget_corrections'):
            a, b = np.asarray(actual[key][parts]), np.asarray(reference[key][parts])
            errors[key] = max(errors[key], float(np.max(abs(a-b)/np.maximum(1., abs(b)))))
        for key in CUE_ARRAYS:
            a, b = np.asarray(actual['cue'][key][parts]), np.asarray(reference['cue'][key][parts])
            errors[key] = max(errors[key], float(np.max(abs(a-b)/np.maximum(1., abs(b)))))
    if actual['cue_event_count'] != reference['cue_event_count']:
        raise FloatingPointError('Original arithmetic changed cue birth evidence')
    return errors


def _withdrawal_evidence(samples):
    start, end = samples[0]['time'], samples[-1]['time']
    withdrawal = samples[0]['withdrawal']
    crossed = start < withdrawal-1e-12 and end > withdrawal+1e-12
    at = [sample for sample in samples if abs(sample['time']-withdrawal) <= 1e-12]
    after = [sample for sample in samples if sample['time'] > withdrawal+1e-12]
    stable = bool(at and after)
    if stable:
        for sample in after:
            for key in CUE_ARRAYS:
                if sample['cue'][key] != at[-1]['cue'][key]:
                    stable = False
    return dict(withdrawal=withdrawal, withdrawal_crossed=crossed,
                exact_withdrawal_observed=bool(at), postwithdraw_stock_and_transfer_exact=stable)


def probe(checkpoint, directory, original=False, steps=8):
    """Full exact replay with a step-4 restart, optionally original arithmetic.

    The input must already name MovingCueGpu, with a sibling .live.json captured
    before serialization. This avoids validating only a checkpoint against itself.
    """
    if type(steps) != int or steps < 4:
        raise ValueError('At least four probe steps required')
    checkpoint, directory = Path(checkpoint), Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    live_path = checkpoint.with_suffix('.live.json')
    checkpoint_hash = sha(checkpoint)
    result_path, failure_path = directory/'probe.json', directory/'failure.json'
    if result_path.exists():
        old = read(result_path)
        if (old.get('passed') is True and old.get('checkpoint_sha256') == checkpoint_hash and
                old.get('provenance') == provenance() and old.get('steps') == steps and
                old.get('helper_sha256') == sha(__file__) and
                live_path.exists() and old.get('live_signature_sha256') == sha(live_path) and
                old.get('original_arithmetic_checked') == bool(original)):
            return old
        raise ValueError('A different or failed probe already occupies this directory')
    scratch = directory/'scratch'
    scratch.mkdir()
    begin = time.monotonic()
    sim = None
    try:
        if not live_path.exists():
            raise ValueError('The independent live checkpoint fingerprint is mandatory')
        write(directory/'progress.json', dict(state='uninterrupted', checkpoint=str(checkpoint), updated_utc=now()))
        sim = MovingCueGpu.restore(checkpoint)
        if fingerprint(sim) != read(live_path):
            raise FloatingPointError('Complete live/checkpoint state differs')
        torch.cuda.reset_peak_memory_stats()
        metadata = dict(time=sim.time, cells=len(sim.ids), active_divisions=len(sim.host.divisions),
                        clock=sim.config.dt, initial_cue_births=len(sim.cue_events))
        signatures, samples = [], []
        midpoint = 4
        midpoint_checkpoint = scratch/'midpoint.npz'
        for step in range(steps+1):
            if step:
                sim.step(); sim.audit(); sim.regulatory.audit()
            signatures.append(fingerprint(sim))
            samples.append(_small(sim))
            folder = scratch/str(step); folder.mkdir()
            write(folder/'small.json', samples[-1])
            if original:
                np.save(folder/'phi.npy', sim.phi.cpu().numpy())
                np.save(folder/'carry.npy', sim.phase_carry.cpu().numpy())
            if step == midpoint:
                write(midpoint_checkpoint.with_suffix('.live.json'), signatures[-1])
                sim.checkpoint(midpoint_checkpoint)
        final_births = len(sim.cue_events)-metadata['initial_cue_births']
        end_time = sim.time
        del sim; sim = None; release()

        write(directory/'progress.json', dict(state='exact_initial_replay', updated_utc=now()))
        sim = MovingCueGpu.restore(checkpoint)
        for step in range(midpoint+1):
            if step:
                sim.step(); sim.audit(); sim.regulatory.audit()
            if fingerprint(sim) != signatures[step]:
                raise FloatingPointError('Restored initial state is not exactly reproducible at step '+str(step))
        del sim; sim = None; release()

        write(directory/'progress.json', dict(state='exact_midpoint_replay', updated_utc=now()))
        sim = MovingCueGpu.restore(midpoint_checkpoint)
        for step in range(midpoint, steps+1):
            if step != midpoint:
                sim.step(); sim.audit(); sim.regulatory.audit()
            if fingerprint(sim) != signatures[step]:
                raise FloatingPointError('Restored midpoint state is not exactly reproducible at step '+str(step))
        del sim; sim = None; release()

        errors = {}
        if original:
            write(directory/'progress.json', dict(state='all_original_arithmetic', updated_utc=now()))
            sim = MovingCueGpu.restore(checkpoint)
            sim.original_spatial = True
            for step in range(steps+1):
                if step:
                    sim.step(); sim.audit(); sim.regulatory.audit()
                for key, value in _compare(sim, scratch/str(step)).items():
                    errors[key] = max(errors.get(key, 0.), value)
            del sim; sim = None; release()
            if any(not np.isfinite(value) or value > TOLERANCE for value in errors.values()):
                raise FloatingPointError('Original adhesion/projection/force comparison failed: '+str(errors))
        result = dict(**metadata, end_time=end_time, new_births=final_births,
            **_withdrawal_evidence(samples), restart_exact=True, midpoint_restart_exact=True,
            midpoint_step=midpoint, original_arithmetic_checked=bool(original),
            baseline_adhesion_and_projection=bool(original), original_force_errors=errors,
            original_arithmetic_tolerance=TOLERANCE, steps=steps, passed=True,
            seconds=time.monotonic()-begin, checkpoint=str(checkpoint), checkpoint_sha256=checkpoint_hash,
            live_signature_sha256=sha(live_path), helper_sha256=sha(__file__), provenance=provenance(),
            peak_gpu_allocated_bytes=torch.cuda.max_memory_allocated(), completed_utc=now())
        write(result_path, result)
        write(directory/'progress.json', dict(state='complete', passed=True, updated_utc=now()))
        shutil.rmtree(scratch)
        return result
    except Exception:
        if sim is not None:
            del sim
        release()
        write(failure_path, dict(state='failed', checkpoint=str(checkpoint),
            checkpoint_sha256=checkpoint_hash, traceback=traceback.format_exc(), updated_utc=now()))
        raise


def _preserved(before, after, preserve_schedule):
    before, after = copy.deepcopy(before), copy.deepcopy(after)
    if not preserve_schedule:
        before.pop('post_spec'); after.pop('post_spec')
        before['arrays'].pop('due'); after['arrays'].pop('due')
    if before != after:
        differences = [key for key in before if before[key] != after.get(key)]
        raise FloatingPointError('Cue attachment changed undeclared source state: '+str(differences))
    return dict(physical_chemical_native_rng_exact=True,
                only_permitted_source_changes=[] if preserve_schedule else ['division_due_timers', 'post_spec'])


def preflight(root, config):
    """Probe both real quiet starts and active late-furrow states, serially."""
    root = Path(root)
    base = root/'validation'; base.mkdir(parents=True, exist_ok=True)
    progress = base/'progress.json'
    records = []
    begin = time.monotonic()
    for kind in ('quiet', 'active'):
        for clock in ('fine', 'refined'):
            key = kind+'_'+clock
            write(progress, dict(state='gpu_preflight', job=key, completed=[r['key'] for r in records], updated_utc=now()))
            folder = base/key; folder.mkdir()
            source = Path(config['sources' if kind == 'quiet' else 'active_sources'][clock])
            source_hash = sha(source)
            sim, backend = _source(source, 'cuda:0')
            before = parent_fingerprint(sim)
            source_time, source_dt = sim.time, sim.config.dt
            if kind == 'quiet':
                if abs(source_time-config.get('origin', 24.)) > 1e-12 or sim.host.divisions:
                    raise ValueError('Declared quiet preflight source must be intact at origin')
                cue_spec = dict(config['cue_spec'])
            else:
                if abs(source_time-19.5) > 1e-12 or not sim.host.divisions:
                    raise ValueError('Declared active preflight source must contain late furrows at t=19.5')
                cue_spec = dict(config['cue_spec'], onset=source_time,
                    withdrawal=source_time+4*source_dt, delivery_start=source_time+2*source_dt)
            del sim; release()
            sim = MovingCueGpu.from_source(source, 'division', cue_spec, case='high',
                origin=config.get('origin', 24.), due=config.get('due'),
                validation_preserve_schedule=kind == 'active')
            preservation = _preserved(before, parent_fingerprint(sim), kind == 'active')
            checkpoint = folder/'initial.npz'
            signature = fingerprint(sim)
            sim.checkpoint(checkpoint)
            write(checkpoint.with_suffix('.live.json'), signature)
            write(folder/'source.json', dict(source=str(source), source_sha256=source_hash,
                source_backend=backend, source_time=source_time, cue_spec=cue_spec, preservation=preservation))
            del sim; release()
            result = probe(checkpoint, folder, original=True)
            if kind == 'active' and not (result['new_births'] >= 1 and result['withdrawal_crossed'] and
                    result['exact_withdrawal_observed'] and result['postwithdraw_stock_and_transfer_exact']):
                raise FloatingPointError('Active preflight did not cover actual birth and exact cue withdrawal')
            records.append(dict(key=key, source=str(source), source_sha256=source_hash,
                preservation=preservation, **result))
    result = dict(passed=True, probes=records, probe_count=len(records), seconds=time.monotonic()-begin,
                  completed_utc=now(), helper_sha256=sha(__file__), provenance=provenance())
    write(root/'preflight.json', result)
    write(progress, dict(state='complete', passed=True, completed=[r['key'] for r in records], updated_utc=now()))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', required=True, type=Path)
    arguments = parser.parse_args()
    root = arguments.root
    try:
        from run import verify, cue_spec
        from embryo.proliferation_assays import schedule
        protocol = read(root/'protocol.json')
        verify(protocol)
        config = dict(protocol['config'])
        if os.environ.get('CUDA_VISIBLE_DEVICES') != config['gpu_uuid']:
            raise ValueError('The registered dedicated GPU is mandatory for preflight')
        torch.set_num_threads(1)
        config['sources'] = {}
        config['active_sources'] = {}
        for clock in ('fine', 'refined'):
            sources = {job['source'] for job in protocol['jobs'] if job['clock'] == clock}
            if len(sources) != 1:
                raise ValueError('Exactly one registered quiet source per clock required')
            config['sources'][clock] = sources.pop()
            active = [path for path in protocol['pinned_sha256']
                      if Path(path).name == 'active-late.npz' and
                      Path(path).parent.name == f"h{config['history']}_division_{clock}"]
            if len(active) != 1:
                raise ValueError('Exactly one pinned active-late source per clock required')
            config['active_sources'][clock] = active[0]
        config['cue_spec'] = cue_spec(config, 'high')
        config['due'] = schedule([format(i, '05b') for i in range(32)],
            config['first_due'], config['due_spacing'], config['schedule_seed'])
        result = preflight(root, config)
        verify(protocol)
        if result.get('passed') is not True:
            raise FloatingPointError('Actual-GPU preflight did not pass')
        print(json.dumps(dict(passed=True, probe_count=result['probe_count'], seconds=result['seconds'])), flush=True)
    except Exception:
        if root.exists():
            write(root/'preflight.failure.json', dict(state='failed', traceback=traceback.format_exc(), updated_utc=now()))
        raise


if __name__ == '__main__':
    main()
