"""Bounded passive calibration alongside the unchanged GPU cue study."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
CONFIG = REPO / 'docs/mechanical_calibration_config.json'


def now():
    return datetime.now(timezone.utc).isoformat()


def read(path):
    return json.loads(Path(path).read_text())


def write(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + '.tmp')
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temporary.replace(path)


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def previous_code(config):
    launch = read(REPO / config['prior_gpu_launch'])
    path = Path(launch['root']) / 'protocol.json'
    if sha(path) != launch['protocol_sha256']:
        raise ValueError('Existing GPU protocol changed')
    checked = 0
    for name, digest in read(path)['pinned_sha256'].items():
        if Path(name).is_relative_to(REPO):
            if sha(name) != digest:
                raise ValueError('Existing GPU code changed: ' + name)
            checked += 1
    return dict(protocol=str(path), protocol_sha256=sha(path),
                unchanged_repository_pins=checked)


def verify(protocol):
    for name, digest in protocol['pinned_sha256'].items():
        if sha(name) != digest:
            raise ValueError('Calibration input changed: ' + name)


def jobs(config):
    values = []
    for radius in config['radii']:
        grids = [config['grid']]
        if radius == min(config['radii']):
            grids.append(config['small_cell_audit_grid'])
        for grid in grids:
            for preparation in config['preparations']:
                kind = 'single' if preparation == 'isolated' else 'doublet'
                for clock, dt in config['clocks'].items():
                    key = f'{kind}_{preparation}_r{round(radius*100):03d}_g{grid}_{clock}'
                    values.append(dict(key=key, kind=kind, preparation=preparation,
                        radius=radius, grid=grid, clock=clock, dt=dt,
                        spec=f'specs/{key}.json'))
    if len({v['key'] for v in values}) != len(values):
        raise ValueError('Duplicate calibration jobs')
    return values


def specification(config, job):
    fields = ('extent', 'end', 'interval', 'interface_width', 'surface_tension',
              'adhesion', 'repulsion', 'volume_stiffness')
    value = {k: config[k] for k in fields} | {
        k: job[k] for k in ('kind', 'preparation', 'radius', 'grid', 'dt')}
    if job['preparation'] == 'overlap':
        value['overlap_fraction'] = config['overlap_fraction']
    return value


def prepare():
    config = read(CONFIG)
    root = Path(config['root'])
    if root.exists():
        raise FileExistsError(root)
    tests = read(HERE / 'tests.json')
    if tests.get('passed') is not True:
        raise ValueError('Focused tests have not passed')
    previous = previous_code(config)
    records = jobs(config)
    files = [CONFIG, REPO/'docs/mechanical_calibration.md',
             REPO/config['prior_assessment'], HERE/'tests.json', Path(previous['protocol'])]
    files += list((REPO/'embryo').rglob('*.py')) + list(HERE.glob('*.py'))
    files += list((REPO/'tests').glob('test_mechanical_calibration*.py'))
    pins = {str(path.resolve()): sha(path) for path in sorted(set(files))}
    root.mkdir(parents=True)
    for folder in ('specs', 'cases', 'engineering'):
        (root/folder).mkdir()
    for job in records:
        path = root / job['spec']
        write(path, specification(config, job))
        pins[str(path.resolve())] = sha(path)
    protocol = dict(schema='passive-mechanical-calibration-v1', created_utc=now(),
        config=config, jobs=records, pinned_sha256=pins, previous_job=previous,
        expected_paths=len(records), new_developmental_histories=0,
        scope='Synthetic fixed-parameter passive calibration; no chemistry or parameter fit')
    write(root/'protocol.json', protocol)
    write(root/'status.json', dict(state='prepared', expected_paths=len(records), updated_utc=now()))
    return root


def initial_checks(row, spec, limits):
    import numpy as np
    checks = dict(volume=row['max_volume_error'] <= limits['initial_volume'])
    if spec['kind'] == 'doublet' and spec['preparation'] in ('tangent', 'overlap'):
        geometry = row['axial_contour_geometry']
        gap = geometry.get('gap')
        expected = 0. if spec['preparation'] == 'tangent' else -spec['overlap_fraction']*spec['radius']
        checks['supplied_contact_gap'] = bool(gap is not None and abs(gap-expected) <= limits['initial_gap'])
    checks['connected_core'] = row['components'] == [1]*len(row['volumes'])
    checks['finite_volumes'] = bool(np.isfinite(row['volumes']).all())
    return checks


def engineering(root):
    import resource
    from embryo.compaction_benchmark import advance
    from embryo.mechanical_calibration_setup import make_case
    from embryo.mechanical_calibration_metrics import observe
    root = Path(root)
    protocol = read(root/'protocol.json')
    verify(protocol)
    selected = [next(j for j in protocol['jobs'] if j['kind'] == 'single'
                     and j['radius'] == .4 and j['clock'] == 'coarse'),
                next(j for j in protocol['jobs'] if j['preparation'] == 'overlap'
                     and j['grid'] == 160 and j['clock'] == 'coarse')]
    results = []
    for job in selected:
        start = time.monotonic()
        spec = read(root/job['spec'])
        sim = make_case(spec)
        initial = observe(sim)
        quality = initial_checks(initial, spec, protocol['config']['limits'])
        if not all(quality.values()):
            raise FloatingPointError('Engineering initialization failed: ' + str(quality))
        t0 = time.monotonic()
        for _ in range(8):
            advance(sim)
        elapsed = time.monotonic()-t0
        row = observe(sim)
        record = dict(key=job['key'], steps=8, seconds=elapsed,
            seconds_per_step=elapsed/8, setup_seconds=t0-start,
            initial_checks=quality, initial=initial, endpoint=row,
            max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if row['clipped_fraction'] or row['max_volume_error'] >= protocol['config']['limits']['volume']:
            raise FloatingPointError('Engineering mechanics quality failed')
        write(root/'engineering'/f"{job['key']}.json", record)
        results.append(record)
        del sim
    result = dict(passed=True, probes=results, updated_utc=now())
    write(root/'engineering/result.json', result)
    return result


def worker(root, key):
    import numpy as np
    from embryo.compaction_benchmark import advance
    from embryo.mechanical_calibration_setup import make_case
    from embryo.mechanical_calibration_metrics import observe, stationarity
    root = Path(root)
    protocol = read(root/'protocol.json')
    verify(protocol)
    job = next(j for j in protocol['jobs'] if j['key'] == key)
    spec, limits = read(root/job['spec']), protocol['config']['limits']
    output = root/'cases'/key
    output.mkdir(exist_ok=False)
    start = time.monotonic()
    sim = None
    try:
        sim = make_case(spec)
        steps, stride = round(spec['end']/spec['dt']), round(spec['interval']/spec['dt'])
        if min(steps, stride) < 1 or not math.isclose(steps*spec['dt'], spec['end'], abs_tol=1e-12) or not math.isclose(stride*spec['dt'], spec['interval'], abs_tol=1e-12):
            raise ValueError('Duration and interval must be integer timestep multiples')
        history = [observe(sim)]
        initial = initial_checks(history[0], spec, limits)
        write(output/'setup.json', dict(spec=spec, setup=sim.compaction_setup, initial_checks=initial))
        write(output/'history.json', history)
        if not all(initial.values()):
            raise FloatingPointError('Initial constraint failure: ' + str(initial))
        np.savez_compressed(output/'initial.npz', phi=sim.phi, phase_carry=sim.phase_carry,
            target=sim.target, metadata=np.array(json.dumps(dict(spec=spec,
                config=asdict(sim.config), setup=sim.compaction_setup, time=sim.time))))
        maximum = history[0]['max_volume_error']
        boundary = history[0]['boundary_occupancy']
        minimum = history[0]['min_radius_voxels']
        clipped = 0.
        next_progress = time.monotonic()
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
                if row['components'] != [1]*len(sim.ids) or boundary >= limits['boundary'] or maximum >= limits['volume']:
                    raise FloatingPointError('Observation connectivity, boundary or volume gate failed')
            if time.monotonic() >= next_progress:
                seconds = time.monotonic()-start
                write(output/'progress.json', dict(state='running', time=sim.time,
                    end=spec['end'], step=step, total_steps=steps, seconds=seconds,
                    eta_seconds=seconds*(steps/step-1), updated_utc=now()))
                next_progress = time.monotonic()+40
        endpoint = output/'endpoint.npz'
        np.savez_compressed(endpoint, phi=sim.phi, phase_carry=sim.phase_carry,
            target=sim.target, metadata=np.array(json.dumps(dict(spec=spec,
                config=asdict(sim.config), setup=sim.compaction_setup, time=sim.time))))
        checks = dict(initial=all(initial.values()), finite=True, volume=maximum < limits['volume'],
            boundary=boundary < limits['boundary'], radius=minimum >= limits['radius'],
            clipping=clipped <= limits['clipping'],
            connectivity=all(r['components'] == [1]*len(sim.ids) for r in history))
        result = dict(schema='passive-mechanical-calibration-case-v1', complete=True,
            passed=bool(all(checks.values())), checks=checks, initial_checks=initial,
            maxima=dict(volume=maximum, boundary=boundary, clipping=clipped),
            min_radius=minimum, seconds=time.monotonic()-start, observations=len(history),
            stationarity=stationarity(history, interval=spec['interval'],
                window=limits['late_window'], relative_limit=limits['late_relative'],
                force_limit=limits['force_candidate']), endpoint=history[-1],
            saved_sha256={name: sha(output/name) for name in
                          ('setup.json','history.json','initial.npz','endpoint.npz')})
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
    lock = (root/'coordinator.lock').open('w')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    protocol = read(root/'protocol.json')
    verify(protocol)
    previous_code(protocol['config'])
    if os.environ.get('CUDA_VISIBLE_DEVICES') != '':
        raise ValueError('CPU calibration must hide all GPUs')
    start = time.monotonic()
    completed, failed = [], []
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1',
               MKL_NUM_THREADS='1', NUMEXPR_NUM_THREADS='1')
    try:
        write(root/'status.json', dict(state='engineering_probes', updated_utc=now()))
        subprocess.run([sys.executable, __file__, 'engineering', '--root', str(root)], env=env, check=True)
        def execute(job):
            code = subprocess.run([sys.executable, __file__, 'worker', '--root', str(root),
                '--key', job['key']], env=env, check=False).returncode
            return job, code
        with ThreadPoolExecutor(max_workers=protocol['config']['workers']) as pool:
            futures = {pool.submit(execute, job): job for job in protocol['jobs']}
            write(root/'status.json', dict(state='running', completed=completed, failed=failed,
                total=len(futures), updated_utc=now()))
            for future in as_completed(futures):
                job, code = future.result()
                (completed if code == 0 else failed).append(job['key'])
                write(root/'status.json', dict(state='running', completed=completed, failed=failed,
                    total=len(futures), seconds=time.monotonic()-start, updated_utc=now()))
        verify(protocol)
        previous = previous_code(protocol['config'])
        from assess import review
        assessment = review(root)
        write(root/'review.json', assessment)
        write(root/'status.json', dict(state='complete', passed=assessment['passed'],
            completed=completed, failed=failed, total=len(protocol['jobs']),
            seconds=time.monotonic()-start, previous_job=previous, updated_utc=now()))
    except Exception:
        write(root/'failure.json', dict(error=traceback.format_exc(), updated_utc=now()))
        write(root/'status.json', dict(state='failed', completed=completed, failed=failed,
            seconds=time.monotonic()-start, updated_utc=now()))
        raise


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('prepare','run','worker','engineering','audit'))
    parser.add_argument('--root', type=Path)
    parser.add_argument('--key')
    args = parser.parse_args()
    if args.action == 'prepare':
        print(prepare())
    elif args.action == 'run':
        run(args.root)
    elif args.action == 'worker':
        worker(args.root, args.key)
    elif args.action == 'engineering':
        engineering(args.root)
    else:
        from assess import review
        print(json.dumps(review(args.root), indent=2, allow_nan=False))
