"""Pinned first-stage fresh-zygote regulatory pilot, with bounded completion gates.

python -m embryo.fresh_regulatory_pilot prepare
python -m embryo.fresh_regulatory_pilot run
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from datetime import datetime, timezone
import fcntl
import gc
import json
from multiprocessing import get_context
import os
import platform
from pathlib import Path
import subprocess
import time
import traceback

import numpy as np
import torch

from .common_ligand import digest, read, logerr
from .fresh_regulatory_gpu import FreshRegulatoryGpu, provenance
from .fresh_regulatory_assays import (compare_paths, event_gate, formation, inheritance, initial_signature, observe, probe,
                                     reference_module, reference_worker, save_native)
from .frozen_assays import write
from .model import Config

REPO = Path(__file__).resolve().parents[1]
CONFIG = REPO/'docs/fresh_regulatory_config.json'


def now():
    return datetime.now(timezone.utc).isoformat()


def inventory(proposed):
    roots = [REPO/'docs', REPO/'archive', REPO/'output/studies', REPO/'outputs',
             Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/studies'),
             Path('/mnt/data2/Documents/Python/embryogenesis-simulation/output/studies')]
    seen, used, files, unavailable = set(), set(), [], []
    def extract(value):
        if isinstance(value, dict):
            for key, child in value.items():
                if key in ('seed', 'history', 'pilot_history') and type(child) is int:
                    used.add(child)
                elif key in ('seeds', 'histories', 'independent_histories', 'cohort_histories', 'proposed_histories') and isinstance(child, list):
                    used.update(x for x in child if type(x) is int)
                extract(child)
        elif isinstance(value, list):
            for child in value:
                extract(child)
    for root in roots:
        try:
            exists = root.exists()
        except OSError as error:
            unavailable.append(dict(path=str(root), error=str(error)))
            continue
        if not exists:
            continue
        for directory, dirs, names in os.walk(root, onerror=lambda error:
                unavailable.append(dict(path=str(error.filename), error=str(error)))):
            dirs[:] = [d for d in dirs if d not in ('.git', '__pycache__', 'kernel-cache', 'node_modules')]
            for name in names:
                if not name.endswith('.json') or not any(s in name for s in ('protocol', 'config', 'launch', 'seed_inventory')):
                    continue
                file = Path(directory, name).resolve()
                if file in seen or file == CONFIG or name.startswith('fresh_regulatory_'):
                    continue
                seen.add(file)
                if file.stat().st_size > 20_000_000:
                    raise ValueError('Large seed-inventory candidate requires inspection: '+str(file))
                data = read(file); extract(data)
                files.append(dict(path=str(file), sha256=digest(file)))
    overlap = set(proposed) & used
    if overlap:
        raise ValueError('Proposed histories already recorded: '+str(sorted(overlap)))
    return dict(created_utc=now(), proposed_histories=proposed, all_proposed_unused_in_scanned_files=True,
                used_seed_or_history_ids=sorted(used), files=files, unavailable=unavailable,
                scope='Accessible recorded local protocol/configuration/launch files; unavailable and undocumented studies are not verified')


def verify(p):
    for file, expected in p['pinned_sha256'].items():
        if digest(file) != expected:
            raise ValueError('Changed pinned source/input: '+file)


def prepare():
    c = read(CONFIG); root = Path(c['root'])
    if root.exists():
        raise FileExistsError('Use a new attempt; never overwrite: '+str(root))
    reservation = inventory(c['cohort_histories'])
    source = REPO/'output/studies/fresh-zygote-pilot/protocol.json'; previous = read(source)
    baseline = dict(previous['baseline_config']); jobs = []
    for clock, dt in c['clocks'].items():
        values = dict(baseline, seed=c['pilot_history'], grid=120, extent=2.24, max_cells=32,
                      signal_partition_noise=0., dt=dt, steps=round(c['duration']/dt), save_every=round(c['interval']/dt))
        Config(**values).validate()
        jobs.append(dict(key=f'h{c["pilot_history"]}_control_{clock}', history=c['pilot_history'], branch='control',
                         clock=clock, mechanical_config=values))
    roots = [CONFIG, REPO/'docs/fresh_regulatory_development.md', REPO/'tests/test_fresh_regulatory.py', source,
             REPO/'archive/study-runs/2026-10-29-fresh-regulatory/tests.log',
             REPO/'archive/study-runs/2026-10-29-fresh-regulatory/preflight.json',
             REPO/'docs/regulatory_mechanics_review.md', REPO/'docs/fresh_zygote_time_refinement_assessment.json']
    # Local imported implementation modules plus the independent reference sources.
    import sys
    reference_module()
    roots += [Path(__file__), REPO/'archive/study-reviews/2026-10-29-regulatory-mechanics/audit.py',
              REPO/'archive/study-reviews/2026-10-29-amount-reference/recovery.py']
    for module in list(sys.modules.values()):
        file = getattr(module, '__file__', None)
        if file and Path(file).resolve().is_relative_to(REPO/'embryo'):
            roots.append(Path(file))
    roots += list((REPO/'embryo').glob('*.cu'))
    import scipy
    environment = dict(python=sys.version, executable=sys.executable, platform=platform.platform(),
        numpy=np.__version__, scipy=scipy.__version__, torch=torch.__version__, cuda=torch.version.cuda,
        gpu=torch.cuda.get_device_name(0), gpu_inventory=subprocess.check_output(
            ['nvidia-smi', '--query-gpu=uuid,name,driver_version', '--format=csv,noheader'], text=True))
    p = dict(config=c, jobs=jobs, independent_histories=[c['pilot_history']], reserved_cohort=c['cohort_histories'],
             environment=environment,
             new_scientific_histories=1, planned_cohort_paths=24, executable_paths=2, created_utc=now(),
             scope='First history, feedback-off 1-to-32 pilot only; remaining controls/histories await this assessment',
             pinned_sha256={str(f.resolve()): digest(f) for f in set(roots)}, numerical_backend=provenance())
    root.mkdir(parents=True); (root/'sources').mkdir(); (root/'pairs').mkdir()
    write(root/'seed-inventory.json', reservation)
    p['pinned_sha256'][str(root/'seed-inventory.json')] = digest(root/'seed-inventory.json')
    for f in (CONFIG, Path(__file__), REPO/'docs/fresh_regulatory_development.md',
              REPO/'embryo/fresh_regulatory_gpu.py', REPO/'embryo/fresh_regulatory_assays.py', REPO/'tests/test_fresh_regulatory.py'):
        (root/'sources'/f.name).write_bytes(f.read_bytes())
    write(root/'protocol.json', p)
    write(root/'status.json', dict(state='prepared', protocol_sha256=digest(root/'protocol.json'), updated_utc=now()))
    write(REPO/'docs/fresh_regulatory_seed_inventory.json', dict(
        proposed_histories=reservation['proposed_histories'], all_proposed_unused_in_scanned_files=True,
        unavailable=reservation['unavailable'],
        scanned_files=len(reservation['files']), file=str(root/'seed-inventory.json'), sha256=digest(root/'seed-inventory.json')))
    print(dict(root=str(root), pins=len(p['pinned_sha256']), inventory_files=len(reservation['files']), jobs=len(jobs)), flush=True)


def live(root, p, job):
    folder = root/job['key']; folder.mkdir(); c = p['config']; limits = c['limits']
    sim = FreshRegulatoryGpu.fresh(Config(**job['mechanical_config']), c['chemistry'], c['branches'][job['branch']])
    started = time.monotonic(); last_update = 0.; history = []; event_count = 0; probes = []; generations = set()
    substep = 0.; maximum_volume = 0.; minimum_radius = float('inf')
    checkpoint_every = round(c['checkpoint_interval']/sim.config.dt)
    steps = round(c['duration']/sim.config.dt); every = round(c['interval']/sim.config.dt)
    try:
        write(root/'status.json', dict(state='preflight', job=job['key'], updated_utc=now()))
        signature = initial_signature(sim)
        write(folder/'initial-signature.json', signature)
        first = root/p['jobs'][0]['key']/'initial-signature.json'
        if read(first) != read(folder/'initial-signature.json'):
            raise ValueError('Paired clocks have different starting data')
        probes.append(probe(sim, folder/'initial.npz', limits, c['prefix_steps'], initial=True))
        for k in range(steps+1):
            if k:
                sim.step()
            quality = sim.audit(); maximum_volume = max(maximum_volume, quality['max_volume_error'])
            minimum_radius = min(minimum_radius, quality['min_radius'])
            if quality['dilution_amount_error'] > 2e-14:
                raise FloatingPointError('Legacy dilution accounting failed')
            if abs(float(sim.target.sum())/sim.host.initial_volume-1) > 2e-14:
                raise FloatingPointError('Total target volume changed')
            while event_count < len(sim.event_audits):
                event_gate(sim.event_audits[event_count]); event = sim.regulatory.events[event_count]
                for side in ('before', 'after'):
                    substep = max(substep, logerr(event['paths']['1'][side], event['paths']['2'][side]))
                event_count += 1
            if k % every == 0:
                row = observe(sim, c['chemistry']); history.append(row)
                substep = max(substep, logerr(row['paths']['1']['concentrations'], row['paths']['2']['concentrations']))
                if substep >= limits['chemistry_substep_log']:
                    raise FloatingPointError('Online chemical substep refinement failed')
                for parent, event in list(sim.host.divisions.items()):
                    generation = len(sim.addresses[parent])
                    if generation not in generations and sim.time-event['start'] >= .3:
                        probes.append(probe(sim, folder/f'active-generation-{generation}.npz', limits, c['prefix_steps']))
                        generations.add(generation)
            if k and k % checkpoint_every == 0 and k != steps:
                sim.checkpoint(folder/'latest.npz')
            seconds = time.monotonic()-started
            if seconds-last_update >= 30 or k == steps:
                status = dict(state='gpu_running', job=job['key'], clock=job['clock'], time=sim.time,
                    duration=c['duration'], cells=len(sim.ids), completed_divisions=event_count, active_divisions=len(sim.host.divisions),
                    seconds=seconds, step=k, total_steps=steps, observed_log_N_sd=history[-1]['log_N_sd'], updated_utc=now())
                write(root/'status.json', status); write(folder/'progress.json', status)
                write(folder/'history.json', history); write(folder/'events.json', sim.regulatory.events)
                write(folder/'mechanical-events.json', sim.event_audits); last_update = seconds
                print(job['key'], 'time', round(sim.time, 5), '/', c['duration'], 'cells', len(sim.ids), flush=True)
        if len(sim.ids) != 32 or event_count != 31 or sim.host.divisions:
            raise FloatingPointError('Registered 1-to-32 window incomplete; no automatic extension')
        if not set(range(5)) <= generations:
            raise ValueError('Missing actual-state generation probes')
        probes.append(probe(sim, folder/'final.npz', limits, c['prefix_steps']))
        save_native(folder, sim)
        np.savez_compressed(folder/'endpoint-occupied.npz', occupied=sim.occupied.cpu().numpy())
        write(folder/'history.json', history); write(folder/'events.json', sim.regulatory.events)
        write(folder/'mechanical-events.json', sim.event_audits); write(folder/'lineage.json', sim.host.lineage)
        r = sim.regulatory
        checks = dict(substep=substep < limits['chemistry_substep_log'], budget=r.max_budget_error < 1e-10,
            event=r.max_event_error < limits['event_budget'], birth=r.max_birth_log < limits['birth_log'],
            volume=r.max_volume_adjustment < limits['event_volume_adjustment'])
        files = ('history.json', 'events.json', 'mechanical-events.json', 'lineage.json', 'native-geometry.npz',
                 'initial.npz', 'final.npz', 'endpoint-occupied.npz', 'initial-signature.json')
        result = dict(job=job, passed=all(checks.values()), checks=checks, substep_log=substep,
            max_volume_error=maximum_volume, min_radius=minimum_radius, probes=probes,
            formation=formation(history, sim.event_audits), seconds=time.monotonic()-started,
            inheritance=inheritance(history, r.events, c['chemistry']),
            files={name: digest(folder/name) for name in files})
        write(folder/'result.json', result)
        if not result['passed']:
            raise FloatingPointError('Completed online gates failed')
        return result
    except Exception:
        write(folder/'failure.json', dict(error=traceback.format_exc(), time=sim.time, updated_utc=now()))
        write(folder/'history.json', history); write(folder/'events.json', sim.regulatory.events)
        write(folder/'mechanical-events.json', sim.event_audits)
        try:
            sim.checkpoint(folder/'failure.npz'); save_native(folder, sim)
        except Exception:
            write(folder/'failure-checkpoint-error.json', dict(error=traceback.format_exc()))
        raise
    finally:
        del sim; gc.collect(); torch.cuda.empty_cache()


def pair(root, p):
    a, b = p['jobs']; fa, fb = root/a['key'], root/b['key']
    result = compare_paths(read(fa/'history.json'), read(fb/'history.json'), p['config']['limits'])
    events = [{e['parent_address']: e for e in read(folder/'mechanical-events.json')} for folder in (fa, fb)]
    same_tree = set(events[0]) == set(events[1])
    if same_tree:
        difference = max(abs(events[0][k]['time']-events[1][k]['time']) for k in events[0])
    else:
        difference = None
    with np.load(fa/'endpoint-occupied.npz') as x, np.load(fb/'endpoint-occupied.npz') as y:
        field_error = float(abs(x['occupied']-y['occupied']).max())
    result.update(same_lineage_tree=same_tree, event_time_error=difference, endpoint_field_error=field_error)
    result['passed'] = bool(result['passed'] and same_tree and difference < p['config']['limits']['event_time']
                            and field_error < p['config']['limits']['endpoint_occupied_field'])
    write(root/'pairs/control.json', result)
    if not result['passed']:
        raise FloatingPointError('Developmental timestep pair failed: '+str(result))
    return result


def run():
    c = read(CONFIG); root = Path(c['root'])
    with (root/'coordinator.lock').open('w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        p = read(root/'protocol.json'); status = read(root/'status.json')
        if status['state'] != 'prepared' or status['protocol_sha256'] != digest(root/'protocol.json'):
            raise ValueError('A fresh pinned preparation is required')
        verify(p)
        if os.environ.get('CUDA_VISIBLE_DEVICES') != c['gpu_uuid']:
            raise ValueError('Use the registered dedicated GPU UUID')
        for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
            if os.environ.get(name) != '1':
                raise ValueError('Set '+name+'=1')
        torch.set_num_threads(1); started = time.monotonic()
        try:
            completed = [live(root, p, job) for job in p['jobs']]
            comparison = pair(root, p)
            write(root/'status.json', dict(state='cpu_reference', updated_utc=now(), completed_paths=2))
            tasks = [(str(root), job['key'], tol) for job in p['jobs'] for tol in ('original', 'tighter')]
            with ProcessPoolExecutor(c['workers'], mp_context=get_context('spawn')) as pool:
                references = list(pool.map(reference_worker, tasks))
            audit = reference_module(); refinement = []
            for job in p['jobs']:
                for method in ('Radau', 'BDF'):
                    folder = root/job['key']/'reference'
                    error = audit.native_error(folder/'original'/(method+'.npz'), folder/'tighter'/(method+'.npz'))
                    refinement.append(dict(job=job['key'], method=method, max_log=error, passed=error < c['limits']['solver_log']))
            result = dict(complete=True, passed=all(r['passed'] for r in completed+references+refinement) and comparison['passed'],
                scope=p['scope'], independent_histories=[c['pilot_history']], reserved_cohort=c['cohort_histories'],
                results=completed, timestep_pair=comparison, references=references, refinement=refinement,
                protocol_sha256=digest(root/'protocol.json'), seconds=time.monotonic()-started, completed_utc=now(),
                remaining_cohort_paths=22, separate_saved_data_review_required=True)
            write(root/'assessment.json', result)
            if not result['passed']:
                raise FloatingPointError('Reference tolerance gate failed')
            verify(p)
            write(root/'status.json', dict(state='complete_pending_review', passed=True, seconds=result['seconds'], updated_utc=now()))
        except Exception:
            write(root/'status.json', dict(state='failed', passed=False, error=traceback.format_exc(), seconds=time.monotonic()-started, updated_utc=now()))
            raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('action', choices=('prepare', 'run'))
    args = parser.parse_args()
    prepare() if args.action == 'prepare' else run()
