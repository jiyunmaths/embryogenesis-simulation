"""Post-result extension of two exploratory fixed-bond mechanical paths."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import os
from pathlib import Path
import platform
import time

import numba
import numpy as np

from benchmarks import curved_contact_force_clock_pilot as V2
from benchmarks import curved_contact_force_pilot as V1

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_PARENT = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/curved-contact-force-clock-pilot-v2')
CASES = (('high_dt020', 2.4, .02), ('high_dt010', 2.4, .01))
SOURCES = (*V2.SOURCES, Path(__file__).resolve(), ROOT/'docs/curved_contact_force_extension.md',
           ROOT/'tests/test_curved_contact_force_extension.py')


def verify_initial(model, path):
    """Require literal initial vertices and all topology arrays to match v2."""
    expected = {'initial_vertices': model.initial_vertices, 'cell_faces_0': model.cell_faces[0],
                'cell_faces_1': model.cell_faces[1], 'interface_faces': model.interface_faces,
                'target_volumes': model.target_volumes}
    with np.load(path, allow_pickle=False) as z:
        for key, value in expected.items():
            if not np.array_equal(z[key], value):
                raise ValueError(f'parent {path.name} differs in {key}')


def parent_pins(parent):
    parent = Path(parent)
    data = json.loads((parent/'result.json').read_text())
    if (data['version'] != 'curved-contact-force-clock-pilot-v2' or not data['pins_unchanged']
            or not data['all_paths_recorded'] or data['operational_errors']):
        raise ValueError('parent result is incomplete or has source/operational errors')
    hashes = {str(parent/'result.json'): V1.sha(parent/'result.json')}
    for name, gamma, dt in CASES:
        row = data['cases'][name]
        path = parent/row['filename']
        if (row['gamma_contact'] != gamma or row['maximum_dt'] != dt or
                not row['complete'] or row['final_time'] != 40. or V1.sha(path) != row['sha256']):
            raise ValueError(f'parent case {name} not complete or hash/parameters differ')
        verify_initial(V1.initialize(gamma), path)
        hashes[str(path)] = V1.sha(path)
    return hashes


def source_pins():
    return {str(p): V1.sha(p) for p in SOURCES}


def run_case(name, gamma, dt, output, parent_path):
    # Verify before mechanics, not merely after completing an expensive path.
    verify_initial(V1.initialize(gamma), parent_path)
    journal = Path(output)/(name+'.journal')
    model, result = V2.simulate(gamma, dt, duration=80., sample_interval=.25,
                                maximum_steps=12000, minimum_accepted_dt=1e-8,
                                journal_path=journal)
    verify_initial(model, parent_path)
    path = Path(output)/(name+'.npz')
    with path.open('xb') as f:
        np.savez_compressed(f, **V2.record_arrays(model, result))
    before, after = model.geometry(model.initial_vertices), model.geometry(result['final_vertices'])
    diag = result['diagnostics']
    q0 = float(before['quality']['minimum_triangle_quality'])
    return dict(name=name, gamma_medium=1., gamma_contact=gamma, maximum_dt=dt,
        complete=bool(result['complete']), error=result.get('error'), final_time=result['final_time'],
        accepted_steps=len(result['internal_times'])-1, attempt_count=len(result['attempt_diagnostics'].get('dt', [])),
        initial_energy=float(before['energy']), final_energy=float(after['energy']),
        initial_interface_area=float(before['interface_area']), final_interface_area=float(after['interface_area']),
        initial_quality=q0, final_quality=float(after['quality']['minimum_triangle_quality']),
        minimum_quality=min(q0, float(np.min(diag['minimum_triangle_quality']))) if diag else q0,
        initial_volumes=before['volumes'].tolist(), final_volumes=after['volumes'].tolist(),
        maximum_volume_relative_error=float(np.max(diag['maximum_volume_relative_error'])) if diag else 0.,
        minimum_accepted_dt=float(np.min(diag['accepted_dt'])) if diag else None,
        clock_state=result['clock_state'], sha256=V1.sha(path), filename=path.name,
        journal=journal.name, journal_sha256=V1.sha(journal), collision_checked=False, topology_changed=False)


def main(output, parent=DEFAULT_PARENT, workers=2):
    if not 1 <= workers <= 2:
        raise ValueError('Use one or two workers to bound memory')
    output, parent = Path(output).resolve(), Path(parent).resolve()
    output.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    sources_before, parent_before = source_pins(), parent_pins(parent)
    V1.write_json(output/'manifest.json', dict(version='curved-contact-force-extension-v1',
        source_hashes=sources_before, parent_hashes=parent_before, parent=str(parent), cases=CASES,
        duration=80., sample_interval=.25, maximum_steps=12000, minimum_accepted_dt=1e-8,
        workers=workers, runtime=dict(python=platform.python_version(), numpy=np.__version__, numba=numba.__version__,
            thread_env={name: os.environ.get(name) for name in
                        ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS')}),
        scope='post-result exploratory fixed-bond mechanics; no collision or contact event validation'))
    cases, failures = {}, []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(run_case, name, gamma, dt, str(output), str(parent/(name+'.npz'))): name
                   for name,gamma,dt in CASES}
        for future in as_completed(pending):
            name = pending[future]
            try:
                cases[name] = future.result()
                print(f"{name}: complete={cases[name]['complete']} time={cases[name]['final_time']}", flush=True)
            except Exception as failure:
                failures.append(dict(name=name, error=repr(failure)))
                print(f'{name}: operational exception {failure!r}', flush=True)
    sources_after = source_pins()
    # Rehash the exact parent inputs without requiring their unchanged status
    # to be inferred from the earlier verification alone.
    parent_after = {path: V1.sha(path) for path in parent_before}
    result = dict(version='curved-contact-force-extension-v1', cases=cases, operational_errors=failures,
        all_paths_recorded=len(cases)==len(CASES), sources_before=sources_before, sources_after=sources_after,
        sources_unchanged=sources_before==sources_after, parent_before=parent_before, parent_after=parent_after,
        parent_unchanged=parent_before==parent_after, elapsed_seconds=time.monotonic()-started,
        scope='post-result exploratory fixed-bond mechanics; collisions not checked; no contact event or biological qualification')
    V1.write_json(output/'result.json', result)
    return result


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--output', required=True)
    p.add_argument('--parent', default=str(DEFAULT_PARENT))
    p.add_argument('--workers', type=int, default=2)
    args = p.parse_args()
    main(args.output, args.parent, args.workers)
