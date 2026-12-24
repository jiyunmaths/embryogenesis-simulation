"""Registered long passive-contact relaxation and matched perturbation recovery.

The old contact panel is read only.  Six source continuations finish before
eight translated checkpoint continuations start.  A failed physical equilibrium
screen does not suppress perturbation paths; a failed numerical gate does.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
CONFIG = REPO/'docs/contact_recovery_config.json'
NUMBA_DIR = REPO/'archive/benchmarks/2026-11-07-passive-numba'
QUALIFICATION = NUMBA_DIR/'qualification.json'
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(HERE))


def now():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    def invalid(value):
        raise ValueError('Nonfinite JSON constant: '+value)
    return json.loads(Path(path).read_text(), parse_constant=invalid)


def write(path, value):
    path = Path(path)
    temporary = path.with_name(path.name+'.tmp')
    with temporary.open('x') as stream:
        stream.write(json.dumps(value, indent=2, allow_nan=False)+'\n')
    temporary.replace(path)


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def verify(protocol):
    for name, digest in protocol['pinned_sha256'].items():
        if sha(name) != digest:
            raise ValueError('Contact-recovery input changed: '+name)


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def state_module():
    return _load(HERE/'state.py', '_contact_recovery_state')


def jobs(config):
    grid = config.get('grid', 160)
    if grid != 160:
        raise ValueError('This registered recovery panel fixes grid=160')
    if config['clocks'] != {'coarse': .001875, 'fine': .0009375}:
        raise ValueError('The paired source physical timesteps are unchanged')
    records = []
    for kind, preparation in [('single', 'isolated'),
                              ('doublet', 'tangent'), ('doublet', 'overlap')]:
        branch = 'isolated' if kind == 'single' else 'stronger'
        for clock, dt in config['clocks'].items():
            key = f'baseline_{kind}_{preparation}_g{grid}_{clock}'
            source_key = f'{kind}_{preparation}_{branch}_g{grid}_{clock}'
            records.append(dict(key=key, phase='baseline', kind=kind,
                preparation=preparation, branch=branch, grid=grid, clock=clock,
                dt=dt, direction=0, source_key=source_key, parent=None,
                spec=f'specs/{key}.json'))
    for preparation in config.get('preparations', ['tangent', 'overlap']):
        if preparation not in ('tangent', 'overlap'):
            raise ValueError('Unknown recovery preparation')
        for clock, dt in config['clocks'].items():
            parent = f'baseline_doublet_{preparation}_g{grid}_{clock}'
            for label, direction in [('compress', -1), ('separate', 1)]:
                key = f'recovery_doublet_{preparation}_{label}_g{grid}_{clock}'
                records.append(dict(key=key, phase='recovery', kind='doublet',
                    preparation=preparation, branch='stronger', grid=grid,
                    clock=clock, dt=dt, direction=direction,
                    source_key=f'doublet_{preparation}_stronger_g{grid}_{clock}',
                    parent=parent, spec=f'specs/{key}.json'))
    if len(records) != 14 or len({j['key'] for j in records}) != 14:
        raise ValueError('Exactly six baseline and eight recovery paths are registered')
    return records


def specification(config, job):
    samples = []
    if job['kind'] == 'doublet':
        windows = ([config['checkpoint_time'], config['end']]
                   if job['phase'] == 'baseline' else [config['end']])
        intervals = round(config['limits']['late_window']/config['interval'])
        if not math.isclose(intervals*config['interval'], config['limits']['late_window'], abs_tol=1e-12):
            raise ValueError('The late field window must contain integer observation intervals')
        samples = [round(end-(intervals-i)*config['interval'], 12)
                   for end in windows for i in range(intervals+1)]
    return dict(job, source_root=config['source_root'], field_sample_times=samples,
        start=config.get('source_time', 3.) if job['phase'] == 'baseline' else config['checkpoint_time'],
        end=config['end'], checkpoint_time=config['checkpoint_time'],
        interval=config['interval'])


def provenance(config):
    """Verify all original inputs, qualification evidence and saved source paths."""
    source = Path(config['source_root']).resolve()
    protocol_path = source/'protocol.json'
    expected = config['source_protocol_sha256']
    if sha(protocol_path) != expected:
        raise ValueError('Source contact protocol changed')
    source_protocol = read(protocol_path)
    verify(source_protocol)
    review_path = Path(config.get('source_review', 'review-execution.json'))
    if not review_path.is_absolute():
        review_path = source/review_path
    if config.get('source_review_sha256') and sha(review_path) != config['source_review_sha256']:
        raise ValueError('Source contact review changed')
    review = read(review_path)
    if review.get('passed') is not True or review.get('complete', True) is not True:
        raise ValueError('The complete source contact study must pass its audit')
    qualification_path = Path(config.get('source_qualification', config.get('numba_qualification', QUALIFICATION)))
    if not qualification_path.is_absolute():
        qualification_path = REPO/qualification_path
    qualification = read(qualification_path)
    if config.get('source_qualification_sha256') and sha(qualification_path) != config['source_qualification_sha256']:
        raise ValueError('The passive Numba qualification report changed')
    if (qualification.get('passed') is not True or
            qualification.get('protocol_sha256') != expected or
            config.get('numba_threads', 2) not in qualification.get('scope', {}).get('threads', [])):
        raise ValueError('The passive Numba qualification does not cover the source')
    verify(qualification)
    pins = dict(source_protocol['pinned_sha256'])
    pins.update(qualification['pinned_sha256'])
    for path in (protocol_path, review_path, qualification_path):
        pins[str(path.resolve())] = sha(path)
    source_records = {}
    for job in jobs(config):
        key = job['source_key']
        if key in source_records:
            continue
        case = source/'cases'/key
        result = read(case/'result.json')
        if result.get('complete') is not True or result.get('passed') is not True:
            raise ValueError('A source path is incomplete or failed: '+key)
        for name, digest in result['saved_sha256'].items():
            artifact = case/name
            if sha(artifact) != digest:
                raise ValueError('Source artifact changed: '+str(artifact))
            pins[str(artifact.resolve())] = digest
        pins[str((case/'result.json').resolve())] = sha(case/'result.json')
        source_records[key] = dict(result_sha256=sha(case/'result.json'),
                                  saved_sha256=result['saved_sha256'])
    return dict(source_root=str(source), protocol_sha256=expected,
        review=str(review_path), review_sha256=sha(review_path),
        qualification=str(qualification_path), qualification_sha256=sha(qualification_path),
        source_cases=source_records), pins


def prepare():
    config = read(CONFIG)
    root = Path(config['root'])
    if root.exists() or root.is_symlink():
        raise FileExistsError(root)
    tests, engineering = read(HERE/'tests.json'), read(HERE/'engineering.json')
    if tests.get('passed') is not True or engineering.get('passed') is not True:
        raise ValueError('Passing workflow tests and engineering proof are required')
    evidence, pins = provenance(config)
    if engineering.get('provenance') != evidence:
        raise ValueError('Engineering proof belongs to different source evidence')
    for name, digest in engineering['executed_pinned_sha256'].items():
        if sha(name) != digest:
            raise ValueError('Engineering code changed after its proof: '+name)
    files = [CONFIG, REPO/'docs/contact_recovery.md', HERE/'tests.json', HERE/'engineering.json']
    files += list(HERE.glob('*.py')) + list((REPO/'tests').glob('test_contact_recovery*.py'))
    for path in files:
        pins[str(path.resolve())] = sha(path)
    records = jobs(config)
    root.mkdir(parents=True)
    (root/'specs').mkdir(); (root/'cases').mkdir()
    for job in records:
        path = root/job['spec']
        write(path, specification(config, job))
        pins[str(path.resolve())] = sha(path)
    protocol = dict(schema='contact-recovery-v1', created_utc=now(), config=config,
        jobs=records, pinned_sha256=pins, previous_job=evidence, expected_paths=14,
        expected_baseline_paths=6, expected_recovery_paths=8, new_developmental_histories=0,
        scope='Passive relaxation and matched signed translations; no chemistry, growth, division or developmental claims',
        backend=dict(name='explicit_passive_numba', fastmath=False,
                     threads=config.get('numba_threads', 2),
                     qualification_scope='Source-panel equality plus newly pinned mature/translated engineering proof'))
    write(root/'protocol.json', protocol)
    write(root/'status.json', dict(state='prepared', total=14, updated_utc=now()))
    return root


def observe(sim):
    from embryo.contact_calibration_metrics import observe as measured
    return measured(sim)


def stationarity(history, **kwargs):
    from embryo.contact_calibration_metrics import stationarity as screen
    return screen(history, **kwargs)


def quality(row, sim, limits):
    import numpy as np
    return dict(finite=bool(np.isfinite(sim.phi).all() and np.isfinite(sim.phase_carry).all()
                           and np.isfinite(row['volumes']).all()),
        volume=row['max_volume_error'] < limits['volume'],
        boundary=row['boundary_occupancy'] < limits['boundary'],
        radius=row['min_radius_voxels'] >= limits['radius'],
        clipping=row['clipped_fraction'] <= limits['clipping'],
        connectivity=row['components'] == [1]*len(sim.ids),
        interface=row['interface_voxels'] >= limits['interface_voxels'])


def install_numba(sim, threads):
    import numba
    numba.set_num_threads(threads)
    if numba.get_num_threads() != threads:
        raise RuntimeError('Requested Numba thread count was not selected')
    stepper_type = _load(NUMBA_DIR/'passive_numba.py', '_recovery_frozen_numba').PassiveNumbaStepper
    stepper = stepper_type(sim)
    sim.mechanical_step = stepper.step
    return stepper


def integer_steps(duration, dt, label):
    steps = round(duration/dt)
    if steps < 1 or not math.isclose(steps*dt, duration, rel_tol=0., abs_tol=1e-11):
        raise ValueError(label+' must be a positive integer physical-timestep multiple')
    return steps


def _state_equal(first, second):
    import numpy as np
    return dict(phi=bool(np.array_equal(first.phi, second.phi)),
        carry=bool(np.array_equal(first.phase_carry, second.phase_carry)),
        effective=bool(np.array_equal(first.phi.astype(float)+first.phase_carry,
                                     second.phi.astype(float)+second.phase_carry)),
        target=bool(np.array_equal(first.target, second.target)),
        time=first.time == second.time, step=first.step_number == second.step_number)


def engineering(root):
    """Actual g160 source, translated-state and checkpoint no-op qualification."""
    import numpy as np
    from embryo.contact_calibration_setup import advance
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    config = read(CONFIG)
    evidence, _ = provenance(config)
    state = state_module()
    # The independent final audit is not executed by these arithmetic probes.
    # Its final code/tests are pinned separately by prepare, after review.
    executed = [HERE/'run.py', HERE/'state.py', NUMBA_DIR/'passive_numba.py', CONFIG,
                REPO/'tests/test_contact_recovery_state.py',
                REPO/'tests/test_contact_recovery_workflow.py']
    pins = {str(p.resolve()):sha(p) for p in executed}
    start = time.monotonic()
    source_checks = []
    for key in ('single_isolated_isolated_g160_coarse',
                'doublet_tangent_stronger_g160_coarse',
                'doublet_overlap_stronger_g160_fine'):
        sim = state.load_source(config['source_root'], key)
        actual = observe(sim)
        expected = read(Path(config['source_root'])/'cases'/key/'history.json')[-1]
        exact = actual == expected
        source_checks.append(dict(key=key, exact_observation=exact,
                                  source_result_sha256=evidence['source_cases'][key]['result_sha256']))
        if not exact:
            raise AssertionError('Source observer differs after reload: '+key)
        del sim
    key = 'doublet_overlap_stronger_g160_fine'
    probes = []
    for direction in (0, -1, 1):
        sim = state.load_source(config['source_root'], key)
        translation = state.translate_pair(sim, direction)
        checkpoint = root/f'probe_{direction}.npz'
        state.save_checkpoint(checkpoint, sim, dict(engineering=True, direction=direction))
        reference = state.load_checkpoint(checkpoint)
        accelerated = state.load_checkpoint(checkpoint)
        del sim
        install_numba(accelerated, config.get('numba_threads', 2))
        initial_equal = _state_equal(reference, accelerated)
        for _ in range(8):
            advance(reference)
            advance(accelerated)
        endpoint_equal = _state_equal(reference, accelerated)
        exact_observation = observe(reference) == observe(accelerated)
        record = dict(direction=direction, steps=8, translation=translation,
            initial_equal=initial_equal, endpoint_equal=endpoint_equal,
            exact_observation=exact_observation,
            endpoint_time=reference.time,
            endpoint_max_abs=float(np.max(abs(reference.phi.astype(float)+reference.phase_carry))),
            checkpoint_sha256=sha(checkpoint))
        if not all(initial_equal.values()) or not all(endpoint_equal.values()) or not exact_observation:
            raise AssertionError('Mature/translated Numba replay differs: '+str(record))
        if direction == 0:
            sham = state.load_checkpoint(checkpoint)
            before_phi, before_carry = sham.phi.copy(), sham.phase_carry.copy()
            sham_record = state.translate_pair(sham, 0)
            no_op = bool(np.array_equal(sham.phi, before_phi) and np.array_equal(sham.phase_carry, before_carry))
            reloaded_path = root/'sham_reload.npz'
            state.save_checkpoint(reloaded_path, sham, dict(engineering=True, sham=True))
            reloaded = state.load_checkpoint(reloaded_path)
            install_numba(reloaded, config.get('numba_threads', 2))
            for _ in range(8):
                advance(reloaded)
            sham_equal = _state_equal(reference, reloaded)
            sham_observe = observe(reference) == observe(reloaded)
            record['sham'] = dict(no_op=no_op, translation=sham_record,
                endpoint_equal=sham_equal, exact_observation=sham_observe)
            if not no_op or not all(sham_equal.values()) or not sham_observe:
                raise AssertionError('Checkpoint/reload sham is not exact')
            del sham, reloaded, before_phi, before_carry
        probes.append(record)
        del reference, accelerated
    report = dict(schema='contact-recovery-engineering-v1', passed=True,
        updated_utc=now(), seconds=time.monotonic()-start,
        provenance=evidence, source_checks=source_checks, probes=probes,
        executed_pinned_sha256=pins,
        runtime=dict(python=platform.python_version(), numpy=np.__version__),
        scope='Actual g160 mature source states, signed one-voxel pair translation, eight-step arithmetic and checkpoint/reload no-op; no physical outcome claim')
    for name, digest in pins.items():
        if sha(name) != digest:
            raise ValueError('Engineering source changed during execution: '+name)
    write(root/'result.json', report)
    return report


def worker(root, key):
    import numpy as np
    from embryo.contact_calibration_setup import advance
    root = Path(root)
    protocol = read(root/'protocol.json')
    verify(protocol)
    job = next(j for j in protocol['jobs'] if j['key'] == key)
    spec, limits = read(root/job['spec']), protocol['config']['limits']
    output = root/'cases'/key
    output.mkdir(exist_ok=False)
    started, sim = time.monotonic(), None
    try:
        state = state_module()
        parent_evidence = None
        if job['phase'] == 'baseline':
            sim = state.load_source(spec['source_root'], job['source_key'])
        else:
            parent = root/'cases'/job['parent']
            parent_result = read(parent/'result.json')
            if parent_result.get('complete') is not True or parent_result.get('passed') is not True:
                raise ValueError('The baseline path must finish all numerical gates before recovery')
            for name, digest in parent_result['saved_sha256'].items():
                if sha(parent/name) != digest:
                    raise ValueError('Baseline artifact changed: '+str(parent/name))
            checkpoint = parent/'checkpoint_t15.npz'
            parent_evidence = dict(key=job['parent'], result_sha256=sha(parent/'result.json'),
                                   checkpoint_sha256=sha(checkpoint))
            sim = state.load_checkpoint(checkpoint)
        if not math.isclose(sim.time, spec['start'], rel_tol=0., abs_tol=1e-11):
            raise ValueError('Loaded checkpoint does not have the registered physical start time')
        if sim.physical_dt != spec['dt']:
            raise ValueError('Loaded checkpoint changed the registered physical timestep')
        metadata = dict(job=job, spec=spec, parent=parent_evidence,
                        backend=dict(name='explicit_passive_numba', threads=protocol['config']['numba_threads']))
        state.save_checkpoint(output/'prepared.npz', sim, metadata)
        translation = (state.translate_pair(sim, job['direction']) if job['phase'] == 'recovery'
                       else dict(direction=0, applied=False, reason='Unperturbed source continuation'))
        metadata['translation'] = translation
        state.save_checkpoint(output/'initial.npz', sim, metadata)
        install_numba(sim, protocol['config']['numba_threads'])
        steps = integer_steps(spec['end']-spec['start'], spec['dt'], 'Duration')
        stride = integer_steps(spec['interval'], spec['dt'], 'Observation interval')
        checkpoint_step = (integer_steps(spec['checkpoint_time']-spec['start'], spec['dt'], 'Checkpoint offset')
                           if job['phase'] == 'baseline' else None)
        if checkpoint_step is not None and checkpoint_step >= steps:
            raise ValueError('The baseline checkpoint must precede its endpoint')
        history = [observe(sim)]
        initial = quality(history[0], sim, limits)
        setup = dict(spec=spec, source=getattr(sim, 'contact_recovery_source', None),
            setup=sim.compaction_setup, initial_checks=initial, translation=translation,
            parent=parent_evidence, backend=metadata['backend'])
        write(output/'setup.json', setup)
        write(output/'history.json', history)
        if not all(initial.values()):
            raise FloatingPointError('Initial recovery numerical gate failed: '+str(initial))
        maximum, boundary = history[0]['max_volume_error'], history[0]['boundary_occupancy']
        minimum, clipped = history[0]['min_radius_voxels'], history[0]['clipped_fraction']
        next_progress = time.monotonic()
        saved = ['setup.json', 'history.json', 'prepared.npz', 'initial.npz']
        field_samples = {}
        sample_steps = {integer_steps(value-spec['start'], spec['dt'], 'Field sample offset'):value
                        for value in spec.get('field_sample_times', [])}
        for step in range(1, steps+1):
            advance(sim)
            volume = sim.volumes()
            maximum = max(maximum, float(np.max(abs(volume/sim.target-1))))
            minimum = min(minimum, float(np.min((3*volume/(4*np.pi))**(1/3)/sim.dx)))
            clipped = max(clipped, sim.clipped_fraction)
            if maximum >= limits['volume'] or minimum < limits['radius'] or clipped > limits['clipping']:
                raise FloatingPointError('Per-step volume, radius or clipping gate failed')
            if step % stride == 0 or step == steps:
                row = observe(sim)
                history.append(row)
                maximum = max(maximum, row['max_volume_error'])
                boundary = max(boundary, row['boundary_occupancy'])
                write(output/'history.json', history)
                if not all(quality(row, sim, limits).values()):
                    raise FloatingPointError('Observation numerical quality gate failed')
            if checkpoint_step == step:
                state.save_checkpoint(output/'checkpoint_t15.npz', sim, metadata)
                saved.append('checkpoint_t15.npz')
            if step in sample_steps:
                at = sample_steps[step]
                if checkpoint_step == step:
                    name = 'checkpoint_t15.npz'
                elif step == steps:
                    name = 'endpoint.npz'
                else:
                    name = f"field_t{at:.3f}.npz"
                    state.save_checkpoint(output/name, sim, metadata)
                    saved.append(name)
                field_samples[f'{at:.3f}'] = name
            if time.monotonic() >= next_progress:
                seconds = time.monotonic()-started
                write(output/'progress.json', dict(state='running', phase=job['phase'],
                    time=sim.time, start=spec['start'], end=spec['end'], step=step,
                    total_steps=steps, seconds=seconds, eta_seconds=seconds*(steps/step-1), updated_utc=now()))
                next_progress = time.monotonic()+40
        state.save_checkpoint(output/'endpoint.npz', sim, metadata)
        saved.append('endpoint.npz')
        checks = dict(initial=all(initial.values()), finite=True,
            volume=maximum < limits['volume'], boundary=boundary < limits['boundary'],
            radius=minimum >= limits['radius'], clipping=clipped <= limits['clipping'],
            connectivity=all(row['components'] == [1]*len(sim.ids) for row in history),
            interface=all(row['interface_voxels'] >= limits['interface_voxels'] for row in history),
            checkpoint=(job['phase'] != 'baseline' or 'checkpoint_t15.npz' in saved))
        result = dict(schema='contact-recovery-case-v1', complete=True,
            passed=bool(all(checks.values())), checks=checks, initial_checks=initial,
            maxima=dict(volume=maximum, boundary=boundary, clipping=clipped), min_radius=minimum,
            observations=len(history), seconds=time.monotonic()-started,
            endpoint=history[-1], source=setup['source'], translation=translation,
            parent=parent_evidence, backend=metadata['backend'],
            field_samples=field_samples,
            stationarity=stationarity(history, interval=spec['interval'],
                window=limits['late_window'], relative_limit=limits['late_relative'],
                force_limit=limits['force_candidate']),
            saved_sha256={name:sha(output/name) for name in saved})
        verify(protocol)
        write(output/'result.json', result)
        write(output/'progress.json', dict(state='complete', passed=result['passed'],
            time=sim.time, seconds=result['seconds'], updated_utc=now()))
        print(json.dumps(dict(key=key, passed=result['passed'], seconds=result['seconds'])), flush=True)
        return result
    except Exception:
        write(output/'failure.json', dict(error=traceback.format_exc(),
            time=None if sim is None else sim.time, updated_utc=now()))
        write(output/'progress.json', dict(state='failed', updated_utc=now()))
        raise


def run(root):
    root = Path(root)
    lock = (root/'coordinator.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    protocol = read(root/'protocol.json')
    verify(protocol)
    if os.environ.get('CUDA_VISIBLE_DEVICES') != '':
        raise ValueError('The CPU-only recovery study must hide all GPUs')
    existing = list((root/'cases').iterdir())
    if existing:
        raise FileExistsError('Existing recovery paths are never overwritten or silently resumed')
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1',
               NUMEXPR_NUM_THREADS='1', NUMBA_NUM_THREADS=str(protocol['config']['numba_threads']))
    completed, failed, start = [], [], time.monotonic()
    try:
        for phase in ('baseline', 'recovery'):
            selected = [j for j in protocol['jobs'] if j['phase'] == phase]
            def execute(job):
                code = subprocess.run([sys.executable, __file__, 'worker', '--root', str(root),
                    '--key', job['key']], env=env, check=False).returncode
                return job, code
            with ThreadPoolExecutor(max_workers=protocol['config']['workers']) as pool:
                futures = {pool.submit(execute, job):job for job in selected}
                write(root/'status.json', dict(state='running', phase=phase, completed=completed,
                    failed=failed, total=len(protocol['jobs']), updated_utc=now()))
                for future in as_completed(futures):
                    job, code = future.result()
                    (completed if code == 0 else failed).append(job['key'])
                    write(root/'status.json', dict(state='running', phase=phase, completed=completed,
                        failed=failed, total=len(protocol['jobs']), seconds=time.monotonic()-start, updated_utc=now()))
            if failed:
                raise FloatingPointError('A numerical path failed; dependent recovery phase is not authorized')
        verify(protocol)
        assessment = _load(HERE/'assess.py', '_contact_recovery_final_audit').review(root)
        write(root/'review.json', assessment)
        write(root/'status.json', dict(state='complete', passed=assessment['passed'],
            completed=completed, failed=failed, total=len(protocol['jobs']),
            seconds=time.monotonic()-start, updated_utc=now()))
    except Exception:
        write(root/'failure.json', dict(error=traceback.format_exc(), updated_utc=now()))
        write(root/'status.json', dict(state='failed', completed=completed, failed=failed,
            seconds=time.monotonic()-start, updated_utc=now()))
        raise
    finally:
        lock.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('prepare', 'engineering', 'worker', 'run', 'audit'))
    parser.add_argument('--root', type=Path)
    parser.add_argument('--key')
    args = parser.parse_args()
    if args.action == 'prepare':
        print(prepare())
    elif args.action == 'engineering':
        print(json.dumps(engineering(args.root), indent=2, allow_nan=False))
    elif args.action == 'worker':
        worker(args.root, args.key)
    elif args.action == 'run':
        run(args.root)
    else:
        print(json.dumps(_load(HERE/'assess.py', '_contact_recovery_audit').review(args.root), indent=2, allow_nan=False))
