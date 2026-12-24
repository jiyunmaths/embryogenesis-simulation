"""Controlled isolated interface widths alongside the unchanged GPU study."""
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
CONFIG = REPO / 'docs/interface_calibration_config.json'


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
    records = []
    def add(panel, radius, width, grid):
        for clock, dt in config['clocks'].items():
            key = f"{panel}_r{round(radius*100):03d}_w{round(width*1e6):06d}_g{grid}_{clock}"
            records.append(dict(key=key, kind='single', preparation='isolated',
                panel=panel, radius=radius, width=width, grid=grid,
                extent=config['extent'], clock=clock, dt=dt, spec=f'specs/{key}.json'))
    for radius, widths in ((config['primary_radius'], config['widths']),
                          (config['control_radius'], [config['reference_width']])):
        for width in widths:
            for grid in config['grids']:
                add('main', radius, width, grid)
    for grid in sorted({v['small_grid'] for v in config['domain_references'].values()}):
        add('domain', config['primary_radius'], config['reference_width'], grid)
    if len({r['key'] for r in records}) != len(records):
        raise ValueError('Duplicate interface-calibration jobs')
    return records


def specification(config, job):
    width = job['width']
    ratio = config['reference_width']/width
    return {k:config[k] for k in ('end','interval','reference_width',
        'reference_surface_tension','adhesion','repulsion','volume_stiffness')} | {
        k:job[k] for k in ('kind','preparation','radius','extent','grid','dt')} | dict(
        interface_width=width, surface_tension=config['reference_surface_tension']*ratio,
        mobility=ratio)


def prepare():
    config = read(CONFIG)
    root = Path(config['root'])
    if root.exists():
        raise FileExistsError(root)
    if read(HERE/'tests.json').get('passed') is not True:
        raise ValueError('Focused tests have not passed')
    previous = previous_code(config)
    records = jobs(config)
    files = [CONFIG, REPO/'docs/interface_calibration.md', REPO/config['prior_assessment'],
        HERE/'tests.json', Path(previous['protocol']),
        REPO/'archive/study-runs/2026-11-07-mechanical-calibration/assess.py']
    domain_sources = []
    for name, reference in config['domain_references'].items():
        directory = Path(reference['directory'])
        old_root = directory.parents[1]
        if read(directory/'result.json').get('passed') is not True or read(old_root/'review.json').get('passed') is not True:
            raise ValueError('Unqualified domain reference: '+name)
        names = ('setup.json','history.json','initial.npz','endpoint.npz','result.json')
        files += [directory/n for n in names]+[old_root/'protocol.json',old_root/'review.json']
        domain_sources.append(dict(name=name, **reference))
    files += list((REPO/'embryo').rglob('*.py')) + list(HERE.glob('*.py'))
    files += list((REPO/'tests').glob('test_interface_calibration*.py'))
    pins = {str(p.resolve()):sha(p) for p in sorted(set(files))}
    root.mkdir(parents=True)
    for name in ('specs','cases','engineering'):
        (root/name).mkdir()
    for job in records:
        path = root/job['spec']; write(path,specification(config,job))
        pins[str(path.resolve())] = sha(path)
    protocol = dict(schema='isolated-interface-calibration-v1',created_utc=now(),
        config=config,jobs=records,pinned_sha256=pins,previous_job=previous,
        domain_sources=domain_sources,expected_paths=len(records),new_developmental_histories=0,
        scope='Constant continuum surface energy and leading interface kinetics; isolated cells only')
    write(root/'protocol.json',protocol)
    write(root/'status.json',dict(state='prepared',expected_paths=len(records),updated_utc=now()))
    return root


def observe(sim):
    import numpy as np
    from scipy.special import expit
    from embryo.mechanical_calibration_metrics import observe as baseline_observe
    row = baseline_observe(sim)
    m, c = sim.interface_mobility, sim.config
    for suffix in ('effective','visible'):
        raw = row['force_'+suffix]
        row['physical_rhs_'+suffix] = dict(max_abs=m*raw['max_abs'], rms=m*raw['rms'],
            interface_voxels=raw['interface_voxels'],
            interface_rms=None if raw['interface_rms'] is None else m*raw['interface_rms'],
            squared_rhs_integral=m*m*raw['discrete_directional_dissipation'],
            energy_decay_rate=m*raw['discrete_directional_dissipation'])
    row['force_dynamic_max'] = row['physical_rhs_effective']['max_abs']
    row['physical_dt'] = sim.physical_dt
    row['mechanical_dt'] = c.dt
    row['mobility'] = m
    row['interface_voxels'] = c.interface_width/sim.dx
    row['continuum_sigma'] = c.surface_tension*c.interface_width*np.sqrt(2)/6
    row['bulk_scaled_time'] = sim.interface_scaled_time
    coordinate = (np.arange(c.grid)+.5)*sim.dx-c.extent
    planar = expit(-np.sqrt(2)*coordinate/c.interface_width)
    row['discrete_planar_sigma'] = float(c.surface_tension*(
        (planar**2*(1-planar)**2).sum()*sim.dx +
        .5*c.interface_width**2*(np.diff(planar)**2).sum()/sim.dx))
    field = sim.phi.astype(float)+sim.phase_carry
    radius = sim.compaction_setup['equivalent_radius']
    inner = np.sum(sim.xyz**2,axis=0) <= (.5*radius)**2
    row['inner_half_radius_phase_mean'] = float(field[0][inner].mean())
    row['high_core_volume'] = float(np.count_nonzero(field[0] >= .9)*sim.dx**3)
    row['high_core_fraction_of_target'] = row['high_core_volume']/float(sim.target[0])
    return row


def stationarity(history, **kwargs):
    from embryo.mechanical_calibration_metrics import stationarity as baseline_screen
    screen_rows = [dict(r,force_effective=r['physical_rhs_effective'],
                        force_visible=r['physical_rhs_visible']) for r in history]
    result = baseline_screen(screen_rows,**kwargs)
    result['force_evaluation'] = 'Physical RHS mobility*f on visible and effective fields'
    result['maximum_native_gradient_endpoint'] = max(history[-1]['force_effective']['max_abs'],
                                                     history[-1]['force_visible']['max_abs'])
    return result


def initial_checks(row, spec, limits):
    import math
    import numpy as np
    sigma = spec['reference_width']*spec['reference_surface_tension']*math.sqrt(2)/6
    return dict(volume=row['max_volume_error'] <= limits['initial_volume'],
        connected_core=row['components']==[1], finite_volumes=bool(np.isfinite(row['volumes']).all()),
        resolved_interface=row['interface_voxels'] >= limits['interface_voxels'],
        surface_energy=math.isclose(row['continuum_sigma'],sigma,rel_tol=limits['coefficient_relative']),
        mobility=math.isclose(row['mobility']*spec['interface_width'],spec['reference_width'],
                              rel_tol=limits['coefficient_relative']),
        physical_clock=math.isclose(row['mechanical_dt'],row['mobility']*spec['dt'],
                                    rel_tol=limits['coefficient_relative']))


def engineering(root):
    import resource
    from embryo.interface_calibration_setup import make_case,advance
    root = Path(root); protocol=read(root/'protocol.json'); verify(protocol)
    selected=[next(j for j in protocol['jobs'] if j['panel']=='domain' and j['grid']==60 and j['clock']=='coarse'),
              next(j for j in protocol['jobs'] if j['width']==min(protocol['config']['widths']) and j['grid']==160 and j['clock']=='coarse')]
    results=[]
    for job in selected:
        start=time.monotonic(); spec=read(root/job['spec']); sim=make_case(spec)
        initial=observe(sim); quality=initial_checks(initial,spec,protocol['config']['limits'])
        if not all(quality.values()):
            raise FloatingPointError('Engineering initialization failed: '+str(quality))
        t0=time.monotonic()
        for _ in range(8):advance(sim)
        elapsed=time.monotonic()-t0; row=observe(sim)
        record=dict(key=job['key'],steps=8,seconds=elapsed,seconds_per_step=elapsed/8,
            setup_seconds=t0-start,initial_checks=quality,initial=initial,endpoint=row,
            max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        if row['clipped_fraction'] or row['max_volume_error'] >= protocol['config']['limits']['volume']:
            raise FloatingPointError('Engineering mechanics quality failed')
        write(root/'engineering'/f"{job['key']}.json",record); results.append(record); del sim
    result=dict(passed=True,probes=results,updated_utc=now())
    write(root/'engineering/result.json',result)
    return result


def worker(root, key):
    import numpy as np
    from embryo.interface_calibration_setup import make_case, advance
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
                config=asdict(sim.config), setup=sim.compaction_setup, time=sim.time,
                physical_dt=sim.physical_dt, mobility=sim.interface_mobility))))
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
                config=asdict(sim.config), setup=sim.compaction_setup, time=sim.time,
                physical_dt=sim.physical_dt, mobility=sim.interface_mobility))))
        checks = dict(initial=all(initial.values()), finite=True, volume=maximum < limits['volume'],
            boundary=boundary < limits['boundary'], radius=minimum >= limits['radius'],
            clipping=clipped <= limits['clipping'],
            connectivity=all(r['components'] == [1]*len(sim.ids) for r in history))
        result = dict(schema='isolated-interface-calibration-case-v1', complete=True,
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
