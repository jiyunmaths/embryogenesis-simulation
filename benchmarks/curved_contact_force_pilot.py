"""Exploratory bonded-interface reduction with unmodified vertex mechanics.

This is not a contact-topology, detachment, collision or biological test.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import io
import json
import math
import os
from pathlib import Path
import platform
import struct
import time

import numpy as np
import numba

from embryo.contact_dynamics import CapDoublet
from embryo import vertex_mechanics_budgeted as mechanics

ROOT = Path(__file__).resolve().parents[1]
SOURCES = (Path(__file__).resolve(), ROOT/'docs/curved_contact_force_pilot.md',
           ROOT/'embryo/contact_dynamics.py', ROOT/'embryo/vertex_doublet.py',
           ROOT/'embryo/vertex_mechanics_fast.py', ROOT/'embryo/vertex_mechanics_budgeted.py',
           ROOT/'tests/test_curved_contact_force_pilot.py')
CASES = (('control_dt020', 1.2, .02), ('control_dt010', 1.2, .01),
         ('high_dt020', 2.4, .02), ('high_dt010', 2.4, .01))
VOLUME = 4*math.pi/3


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for part in iter(lambda: f.read(1 << 20), b''):
            h.update(part)
    return h.hexdigest()


def pins():
    return {str(p): sha(p) for p in SOURCES}


def initialize(gamma_contact):
    cap = CapDoublet(volume=VOLUME)
    mesh = cap.closed_meshes(.6, polar_rings=6, azimuth_segments=24)
    return mechanics.VertexDoublet.from_cap_mesh(mesh, target_volume=VOLUME,
        gamma_medium=1., gamma_contact=gamma_contact, mobility=.05,
        minimum_triangle_quality=.05, minimum_area_scaled=1e-10,
        minimum_edge_scaled=1e-8)


def journal_record(stream, vertices, metadata):
    """Append one checksummed complete state to a flush-on-write journal."""
    data = io.BytesIO()
    def plain(x):
        if isinstance(x, np.generic): return x.item()
        raise TypeError(f'Unsupported journal scalar: {type(x)}')
    np.savez(data, vertices=vertices,
             metadata=np.array(json.dumps(metadata, default=plain, allow_nan=False, sort_keys=True)))
    raw = data.getvalue()
    stream.write(struct.pack('>Q', len(raw))+hashlib.sha256(raw).digest()+raw)
    stream.flush()


def read_journal(path):
    """Return verified complete records and an explicit truncated-tail flag."""
    records, truncated = [], False
    with Path(path).open('rb') as stream:
        while True:
            header = stream.read(40)
            if not header: break
            if len(header) != 40:
                truncated = True; break
            size = struct.unpack('>Q', header[:8])[0]
            # This pilot has fewer than 100,000 coordinates in any one record.
            if size > 10_000_000:
                raise ValueError('invalid journal record length')
            raw = stream.read(size)
            if len(raw) != size:
                truncated = True; break
            if hashlib.sha256(raw).digest() != header[8:]:
                raise ValueError('journal checksum mismatch')
            with np.load(io.BytesIO(raw), allow_pickle=False) as record:
                records.append((record['vertices'].copy(), json.loads(str(record['metadata']))))
    return records, truncated


def simulate(gamma_contact, dt, *, duration=20., sample_interval=.25, maximum_steps=5000,
             minimum_accepted_dt=1e-8, journal_path=None):
    """Mirror the solver's integration loop with an added fail-closed stop.

    Once a step has been accepted and recorded, stop if its actual duration is
    below the declared limit. This preserves that final state and all attempts.
    """
    if (not all(math.isfinite(x) and x > 0 for x in (dt, duration, sample_interval, minimum_accepted_dt))
            or not isinstance(maximum_steps, int) or maximum_steps < 1):
        raise ValueError('positive finite run controls and step budget required')
    count = round(duration/sample_interval)
    if count < 1 or not math.isclose(count*sample_interval, duration, rel_tol=1e-12, abs_tol=0):
        raise ValueError('duration must be an integer number of sample intervals')
    model = initialize(gamma_contact)
    targets = np.linspace(0., duration, count+1)
    vertices = model.initial_vertices.copy()
    samples, internal, internal_times, sample_indices = [vertices.copy()], [vertices.copy()], [0.], [0]
    records, attempts = [], []
    clock, error = 0., None
    journal = Path(journal_path).open('xb') if journal_path is not None else None
    attempt_checkpoint = 0
    if journal is not None:
        journal_record(journal, vertices, dict(event='initial', time=clock, attempts=[]))
    unhandled = True
    try:
        for target in targets[1:]:
            while clock < target:
                if len(records) >= maximum_steps:
                    raise FloatingPointError('vertex trajectory exceeded its declared maximum step budget')
                requested = min(dt, float(target-clock))
                try:
                    candidate, record = model.step(vertices, requested)
                except mechanics._reference._VertexStepError as failure:
                    attempts.extend(dict(step=len(records), time=clock, **a) for a in failure.attempts)
                    raise
                attempts.extend(dict(step=len(records), time=clock, **a) for a in record.pop('attempts'))
                new_clock = clock+record['accepted_dt']
                if not new_clock > clock:
                    raise FloatingPointError('accepted vertex timestep cannot advance the clock')
                if record['accepted_dt'] == target-clock:
                    new_clock = float(target)
                vertices, clock = candidate, new_clock
                records.append(record)
                internal_times.append(clock)
                internal.append(vertices.copy())
                if journal is not None:
                    journal_record(journal, vertices, dict(event='accepted', time=clock,
                        diagnostic=record, attempts=attempts[attempt_checkpoint:]))
                    attempt_checkpoint = len(attempts)
                if record['accepted_dt'] < minimum_accepted_dt:
                    raise FloatingPointError('accepted timestep fell below declared 1e-8 bound')
            samples.append(vertices.copy())
            sample_indices.append(len(internal_times)-1)
        unhandled = False
    except (FloatingPointError, ValueError, np.linalg.LinAlgError) as failure:
        error = f'{type(failure).__name__}: {failure}'
        unhandled = False
    finally:
        if journal is not None:
            event = 'aborted' if unhandled else ('finished' if error is None else 'stopped')
            journal_record(journal, vertices, dict(event=event,
                time=clock, error=error, attempts=attempts[attempt_checkpoint:]))
            journal.close()
    diag = {key: np.asarray([r[key] for r in records]) for key in records[0]} if records else {}
    trial = {key: np.asarray([r[key] for r in attempts]) for key in attempts[0]} if attempts else {}
    result = dict(times=targets[:len(samples)], states=np.asarray(samples), final_vertices=vertices.copy(),
        final_time=float(clock), internal_times=np.asarray(internal_times), sample_indices=np.asarray(sample_indices),
        diagnostics=diag, attempt_diagnostics=trial, complete=error is None,
        metric='lumped unique physical triangle area / 3 per vertex; interface counted once',
        self_intersection_checked=False, topology_changes=0, cap_or_symmetry_projection=False,
        internal_states=np.asarray(internal))
    if error is not None:
        result['error'] = error
    return model, result


def record_arrays(model, result):
    """Save every numeric array, including all partial states and attempts."""
    arrays = {name: np.asarray(result[name]) for name in
              ('times', 'states', 'final_vertices', 'internal_times', 'sample_indices', 'internal_states')}
    for name in ('diagnostics', 'attempt_diagnostics'):
        for key, value in result[name].items():
            array = np.asarray(value)
            if array.dtype.kind == 'O':
                raise ValueError('object array would obscure saved data provenance')
            arrays[name+'__'+key] = array
    arrays.update(initial_vertices=model.initial_vertices, cell_faces_0=model.cell_faces[0],
                  cell_faces_1=model.cell_faces[1], interface_faces=model.interface_faces,
                  target_volumes=model.target_volumes)
    scalar = {key: value for key, value in result.items()
              if key not in ('times', 'states', 'final_vertices', 'internal_times', 'sample_indices',
                             'internal_states', 'diagnostics', 'attempt_diagnostics')}
    arrays['result_metadata_json'] = np.array(json.dumps(scalar, allow_nan=False, sort_keys=True))
    return arrays


def run_case(name, gamma_contact, dt, output):
    journal_path = Path(output)/(name+'.journal')
    model, result = simulate(gamma_contact, dt, journal_path=journal_path)
    arrays = record_arrays(model, result)
    path = Path(output)/(name+'.npz')
    with path.open('xb') as f:
        np.savez_compressed(f, **arrays)
    diag = result['diagnostics']
    before, after = model.geometry(model.initial_vertices), model.geometry(result['final_vertices'])
    initial_quality = before['quality']['minimum_triangle_quality']
    minimum_quality = min(initial_quality, float(np.min(diag['minimum_triangle_quality']))) if diag else initial_quality
    return dict(name=name, gamma_medium=1., gamma_contact=gamma_contact, maximum_dt=dt,
        complete=bool(result['complete']), error=result.get('error'), final_time=result['final_time'],
        accepted_steps=len(result['internal_times'])-1, attempt_count=len(result['attempt_diagnostics'].get('dt', [])),
        initial_energy=float(before['energy']), final_energy=float(after['energy']),
        initial_interface_area=float(before['interface_area']), final_interface_area=float(after['interface_area']),
        initial_volumes=before['volumes'].tolist(), final_volumes=after['volumes'].tolist(),
        maximum_volume_relative_error=float(np.max(diag['maximum_volume_relative_error'])) if diag else 0.,
        minimum_quality=minimum_quality,
        minimum_accepted_dt=float(np.min(diag['accepted_dt'])) if diag else None,
        sha256=sha(path), filename=path.name, journal=journal_path.name, journal_sha256=sha(journal_path),
        collision_checked=False, topology_changed=False)


def write_json(path, data):
    with Path(path).open('x') as f:
        json.dump(data, f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')


def main(output, workers=2):
    if not 1 <= workers <= 2:
        raise ValueError('Use one or two workers to bound memory')
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    started = time.monotonic()
    before = pins()
    write_json(output/'manifest.json', dict(version='curved-contact-force-pilot-v1', sources=before,
        cases=CASES, duration=20., sample_interval=.25, maximum_steps=5000,
        minimum_accepted_dt=1e-8, workers=workers,
        runtime=dict(python=platform.python_version(), numpy=np.__version__, numba=numba.__version__,
                     thread_env={name: os.environ.get(name) for name in
                                 ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS')}),
        scope='exploratory fixed-bond mechanics; no contact event, collision check or biological claim'))
    cases, failures = {}, []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pending = {pool.submit(run_case, name, gamma, dt, str(output)): name for name,gamma,dt in CASES}
        for future in as_completed(pending):
            name = pending[future]
            try:
                cases[name] = future.result()
                print(f"{name}: complete={cases[name]['complete']} time={cases[name]['final_time']}", flush=True)
            except Exception as error:
                failures.append(dict(name=name, error=repr(error)))
                print(f'{name}: operational exception {error!r}', flush=True)
    after = pins()
    summary = dict(version='curved-contact-force-pilot-v1', cases=cases, operational_errors=failures,
        all_paths_recorded=len(cases)==len(CASES), pins_before=before, pins_after=after,
        pins_unchanged=before == after, elapsed_seconds=time.monotonic()-started,
        scope='exploratory fixed-bond mechanics; collisions not checked; no event/biological qualification')
    write_json(output/'result.json', summary)
    return summary


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', required=True)
    parser.add_argument('--workers', type=int, default=2)
    args = parser.parse_args()
    main(args.output, args.workers)
