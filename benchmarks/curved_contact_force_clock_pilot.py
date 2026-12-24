"""Post-result exploratory bonded-doublet pilot with exact time carry.

Reuses v1 mechanics/journaling without modifying v1 or its outputs. This is
not a collision, topology-change, or biological validation.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import math
import os
from pathlib import Path
import platform
import time

import numba
import numpy as np

from embryo.vertex_clock import PhysicalClock
from benchmarks import curved_contact_force_pilot as V1

ROOT = Path(__file__).resolve().parents[1]
SOURCES = (*V1.SOURCES, Path(__file__).resolve(), ROOT/'docs/curved_contact_force_clock_pilot.md',
           ROOT/'embryo/vertex_clock.py', ROOT/'tests/test_curved_contact_force_clock_pilot.py')


def simulate(gamma_contact, dt, *, duration=40., sample_interval=.25,
             maximum_steps=10000, minimum_accepted_dt=1e-8, journal_path=None):
    """Commit a solver vertex trial only after exact clock acceptance."""
    if (not all(math.isfinite(x) and x > 0 for x in (dt, duration, sample_interval, minimum_accepted_dt))
            or not isinstance(maximum_steps, int) or maximum_steps < 1):
        raise ValueError('positive finite run controls and step budget required')
    count = round(duration/sample_interval)
    if count < 1 or not math.isclose(count*sample_interval, duration, rel_tol=1e-12, abs_tol=0):
        raise ValueError('duration must be an integer number of sample intervals')
    model = V1.initialize(gamma_contact)
    targets = np.linspace(0., duration, count+1)
    clock = PhysicalClock.start()
    vertices = model.initial_vertices.copy()
    samples, internal, internal_times, sample_indices = [vertices.copy()], [vertices.copy()], [0.], [0]
    records, attempts, clock_records = [], [], []
    error = None
    journal = Path(journal_path).open('xb') if journal_path is not None else None
    checkpoint = 0
    if journal is not None:
        V1.journal_record(journal, vertices, dict(event='initial', time=clock.time,
                                                clock_state=clock.to_dict(), attempts=[]))
    unhandled = True
    try:
        for target in targets[1:]:
            while clock.time < target:
                if len(records) >= maximum_steps:
                    raise FloatingPointError('vertex trajectory exceeded its declared maximum step budget')
                request = clock.request(dt, float(target))
                if request is None:
                    raise FloatingPointError('unexpected completed clock request')
                try:
                    candidate, record = model.step(vertices, request.requested_dt)
                except V1.mechanics._reference._VertexStepError as failure:
                    attempts.extend(dict(step=len(records), time=clock.time, **a) for a in failure.attempts)
                    raise
                attempts.extend(dict(step=len(records), time=clock.time, **a) for a in record.pop('attempts'))
                # No vertex/time update occurs unless exact clock validation succeeds.
                next_clock, evidence = clock.accept(request, record['accepted_dt'])
                vertices, clock = candidate, next_clock
                records.append(record)
                clock_records.append(evidence.diagnostics())
                internal_times.append(clock.time)
                internal.append(vertices.copy())
                if journal is not None:
                    V1.journal_record(journal, vertices, dict(event='accepted', time=clock.time,
                        diagnostic=record, clock_step=clock_records[-1], clock_state=clock.to_dict(),
                        attempts=attempts[checkpoint:]))
                    checkpoint = len(attempts)
                if record['accepted_dt'] < minimum_accepted_dt:
                    raise FloatingPointError('accepted timestep fell below declared minimum bound')
            samples.append(vertices.copy())
            sample_indices.append(len(internal_times)-1)
        unhandled = False
    except (FloatingPointError, ValueError, np.linalg.LinAlgError) as failure:
        error = f'{type(failure).__name__}: {failure}'
        unhandled = False
    finally:
        if journal is not None:
            event = 'aborted' if unhandled else ('finished' if error is None else 'stopped')
            V1.journal_record(journal, vertices, dict(event=event, time=clock.time,
                clock_state=clock.to_dict(), error=error, attempts=attempts[checkpoint:]))
            journal.close()
    diag = {key: np.asarray([r[key] for r in records]) for key in records[0]} if records else {}
    trial = {key: np.asarray([r[key] for r in attempts]) for key in attempts[0]} if attempts else {}
    result = dict(times=targets[:len(samples)], states=np.asarray(samples), final_vertices=vertices.copy(),
        final_time=clock.time, internal_times=np.asarray(internal_times), sample_indices=np.asarray(sample_indices),
        diagnostics=diag, attempt_diagnostics=trial, clock_diagnostics=clock_records, clock_state=clock.to_dict(),
        complete=error is None, metric='lumped unique physical triangle area / 3 per vertex; interface counted once',
        self_intersection_checked=False, topology_changes=0, cap_or_symmetry_projection=False,
        internal_states=np.asarray(internal))
    if error is not None:
        result['error'] = error
    return model, result


def record_arrays(model, result):
    copy = dict(result)
    clocks = copy.pop('clock_diagnostics')
    arrays = V1.record_arrays(model, copy)
    if clocks:
        for key in clocks[0]:
            arrays['clock_diagnostics__'+key] = np.asarray([record[key] for record in clocks])
    return arrays


def run_case(name, gamma_contact, dt, output):
    journal = Path(output)/(name+'.journal')
    model, result = simulate(gamma_contact, dt, journal_path=journal)
    path = Path(output)/(name+'.npz')
    with path.open('xb') as f:
        np.savez_compressed(f, **record_arrays(model, result))
    diag = result['diagnostics']
    before, after = model.geometry(model.initial_vertices), model.geometry(result['final_vertices'])
    q0 = before['quality']['minimum_triangle_quality']
    return dict(name=name, gamma_medium=1., gamma_contact=gamma_contact, maximum_dt=dt,
        complete=bool(result['complete']), error=result.get('error'), final_time=result['final_time'],
        accepted_steps=len(result['internal_times'])-1, attempt_count=len(result['attempt_diagnostics'].get('dt', [])),
        initial_energy=float(before['energy']), final_energy=float(after['energy']),
        initial_interface_area=float(before['interface_area']), final_interface_area=float(after['interface_area']),
        initial_volumes=before['volumes'].tolist(), final_volumes=after['volumes'].tolist(),
        maximum_volume_relative_error=float(np.max(diag['maximum_volume_relative_error'])) if diag else 0.,
        minimum_quality=min(q0, float(np.min(diag['minimum_triangle_quality']))) if diag else q0,
        minimum_accepted_dt=float(np.min(diag['accepted_dt'])) if diag else None,
        clock_state=result['clock_state'], sha256=V1.sha(path), filename=path.name,
        journal=journal.name, journal_sha256=V1.sha(journal), collision_checked=False, topology_changed=False)


def pins():
    return {str(p): V1.sha(p) for p in SOURCES}


def main(output, workers=2):
    if not 1 <= workers <= 2:
        raise ValueError('Use one or two workers to bound memory')
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    before = pins()
    V1.write_json(output/'manifest.json', dict(version='curved-contact-force-clock-pilot-v2', sources=before,
        cases=V1.CASES, duration=40., sample_interval=.25, maximum_steps=10000,
        minimum_accepted_dt=1e-8, workers=workers,
        runtime=dict(python=platform.python_version(), numpy=np.__version__, numba=numba.__version__,
                     thread_env={name: os.environ.get(name) for name in
                                 ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS')}),
        scope='post-result exploratory fixed-bond mechanics; exact clock carry; no contact event or collision validation'))
    cases, failures = {}, []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(run_case, name, gamma, dt, str(output)): name for name,gamma,dt in V1.CASES}
        for future in as_completed(pending):
            name = pending[future]
            try:
                cases[name] = future.result()
                print(f"{name}: complete={cases[name]['complete']} time={cases[name]['final_time']}", flush=True)
            except Exception as failure:
                failures.append(dict(name=name, error=repr(failure)))
                print(f'{name}: operational exception {failure!r}', flush=True)
    after = pins()
    result = dict(version='curved-contact-force-clock-pilot-v2', cases=cases, operational_errors=failures,
        all_paths_recorded=len(cases)==len(V1.CASES), pins_before=before, pins_after=after,
        pins_unchanged=before==after, elapsed_seconds=time.monotonic()-started,
        scope='post-result exploratory fixed-bond mechanics; collisions not checked; no contact event or biological qualification')
    V1.write_json(output/'result.json', result)
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    main(args.output, args.workers)
