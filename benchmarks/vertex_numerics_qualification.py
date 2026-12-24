"""Bounded clock-only short probes, using unchanged frozen mechanical code.

Prepare freezes the declaration, candidate helpers and a strictly generated
clock-only streaming derivative. Run never edits the donor and never retries.
The resulting component receipt is not full mechanical qualification.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import resource
import shutil
import sys
import time

sys.dont_write_bytecode = True
for _key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_key] = '1'


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def load(path):
    path = Path(path).resolve()
    name = '_numerics_qualification_' + sha(path)
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
    return sys.modules[name]


def serial(value):
    import numpy as np
    if isinstance(value, dict):
        return {str(k): serial(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [serial(v) for v in value]
    if isinstance(value, (np.generic, np.ndarray)):
        return value.tolist()
    return value


def write(path, value):
    path = Path(path)
    tmp = path.with_name(path.name + '.tmp')
    with tmp.open('x') as stream:
        json.dump(serial(value), stream, indent=2, allow_nan=False)
        stream.write('\n')
    tmp.replace(path)


def derivative(original):
    """Exact replacements; no physical controller/map block is regenerated."""
    replacements = [
        ('import numpy as np\n', 'import numpy as np\nfrom vertex_clock import PhysicalClock\n'),
        ('initial_energy=float(model.energy_gradient(vertices)[0]);physical_work_total=0.;mesh_absolute_energy_total=0.',
         'physical_clock=PhysicalClock.start()\n    initial_energy=float(model.energy_gradient(vertices)[0]);physical_work_total=0.;mesh_absolute_energy_total=0.'),
        ('requested=min(dt,float(target-clock))',
         'clock_request=physical_clock.request(dt,float(target))\n                if clock_request is None:raise FloatingPointError("Unexpected completed clock request inside advancing loop")\n                requested=clock_request.requested_dt'),
        ('''native=clock+record['accepted_dt']
                if not native>clock:raise FloatingPointError('accepted vertex timestep cannot advance clock')
                endpoint,correction=native,0.
                if record['accepted_dt']==requested:endpoint,correction=canonical_observation_endpoint(native,target)''',
         '''next_physical_clock,clock_step=physical_clock.accept(clock_request,record['accepted_dt'])
                native,endpoint=clock_step.native_endpoint,clock_step.endpoint_after
                correction=0.
                record.update(clock_step.diagnostics())
                physical_clock=next_physical_clock'''),
        ('diagnostic_only_not_resumable=True)',
         'diagnostic_only_not_resumable=True,physical_clock_state=physical_clock.to_dict())'),
        ("if error is not None:payload['error']=error",
         "payload['physical_clock_state']=physical_clock.to_dict()\n        payload['clock_policy']='exact-physical-sum-no-rebase-v1'\n        if error is not None:payload['error']=error"),
    ]
    text = original
    for old, new in replacements:
        if text.count(old) != 1:
            raise ValueError('Clock-only derivative anchor is missing or ambiguous')
        text = text.replace(old, new)
    return text


def verify(root):
    root = Path(root).resolve()
    manifest = json.loads((root / 'manifest.json').read_text())
    executable = root / 'source/vertex_numerics_qualification.py'
    if Path(__file__).resolve() != executable or sha(__file__) != manifest['sources_sha256'][str(executable.relative_to(root))]:
        raise ValueError('Execute the pinned frozen workflow from ROOT/source')
    for path, expected in manifest['inputs_sha256'].items():
        if sha(path) != expected:
            raise ValueError('Changed frozen input: ' + path)
    for path, expected in manifest['sources_sha256'].items():
        if sha(root / path) != expected:
            raise ValueError('Changed qualification source: ' + path)
    parent = Path(manifest['declaration']['parent_root'])
    original = (parent / 'source/free_complex_mesh_stream_v2.py').read_text()
    if (root / 'source/candidate_stream.py').read_text() != derivative(original):
        raise ValueError('Stream derivative escaped the declared clock-only patch')
    return manifest


def admit_run(root):
    """Reject re-execution before a completed or failed status can be replaced."""
    root = Path(root).resolve()
    manifest = verify(root)
    for name in ('cases', 'status.json', 'clock_pilot.json', 'failure.json'):
        if (root / name).exists():
            raise FileExistsError('Preserve existing execution evidence: ' + name)
    return manifest


def prepare(root, declaration_path):
    root, declaration_path = Path(root).resolve(), Path(declaration_path).resolve()
    declaration = json.loads(declaration_path.read_text())
    parent = Path(declaration['parent_root'])
    if sha(parent / 'protocol.json') != declaration['parent_protocol_sha256']:
        raise ValueError('Parent declaration changed')
    parent_manifest = json.loads((parent / 'protocol.json').read_text())
    pins = {str(parent / 'protocol.json'): sha(parent / 'protocol.json')}
    for prefix, mapping in [('source', parent_manifest['source_sha256']), ('', parent_manifest['input_sha256'])]:
        for name, expected in mapping.items():
            path = parent / prefix / name
            if sha(path) != expected:
                raise ValueError('Parent source/input changed: ' + name)
            pins[str(path)] = expected
    for n in (6, 9, 12):
        for ext in ('.json', '.npz'):
            path = parent / 'analysis/cases' / ('n' + str(n) + '_refined' + ext)
            pins[str(path)] = sha(path)
        receipt = json.loads((parent / 'analysis/cases' / f'n{n}_refined.json').read_text())
        if receipt['arrays_sha256'] != pins[str(parent / 'analysis/cases' / f'n{n}_refined.npz')]:
            raise ValueError('Mature donor array pin differs')
    repo = Path(__file__).resolve().parents[1]
    root.mkdir(exist_ok=False)
    source = root / 'source'
    source.mkdir()
    for path in [Path(__file__), repo / 'embryo/vertex_clock.py', repo / 'embryo/vertex_intersection.py',
                 repo / 'tests/test_vertex_clock.py', repo / 'tests/test_vertex_intersection.py',
                 repo / 'tests/test_vertex_numerics_qualification.py']:
        shutil.copyfile(path, source / path.name)
    shutil.copyfile(declaration_path, source / 'declaration.json')
    original = (parent / 'source/free_complex_mesh_stream_v2.py').read_text()
    (source / 'candidate_stream.py').write_text(derivative(original))
    write(root / 'manifest.json', dict(created_utc=datetime.now(timezone.utc).isoformat(),
        registered_before_dynamics=True, declaration=declaration,
        sources_sha256={str(p.relative_to(root)): sha(p) for p in source.iterdir()},
        inputs_sha256=pins, full_mechanics_qualified=False))
    print(json.dumps({'prepared': str(root), 'sources': len(list(source.iterdir())), 'parent_pins': len(pins)}))


def first_step_signature(candidate, record):
    digest = hashlib.sha256(candidate.tobytes())
    digest.update(json.dumps(serial(record), sort_keys=True, allow_nan=False).encode())
    return digest.hexdigest()


def column_differences(left, right):
    import numpy as np
    result = {}
    for key in sorted(set(left) | set(right)):
        if key not in left or key not in right:
            result[key] = dict(present_native=key in left, present_accumulated=key in right,
                bitwise_equal=False)
            continue
        a, b = np.asarray(left[key]), np.asarray(right[key])
        same_shape = a.shape == b.shape
        row = dict(same_shape=same_shape, native_shape=list(a.shape), accumulated_shape=list(b.shape),
            bitwise_equal=same_shape and a.dtype == b.dtype and a.tobytes() == b.tobytes())
        if same_shape:
            row['different_values'] = int(np.count_nonzero(a != b))
            if a.dtype.kind in 'iuf' and b.dtype.kind in 'iuf' and a.size:
                row['maximum_absolute_difference'] = float(np.max(abs(a.astype(float)-b.astype(float))))
        result[key] = row
    return result


def map_differences(left, right):
    import numpy as np
    records = []
    la, lb = sorted(left.glob('map_*.npz')), sorted(right.glob('map_*.npz'))
    for a, b in zip(la, lb):
        with np.load(a, allow_pickle=False) as x, np.load(b, allow_pickle=False) as y:
            records.append(dict(native_filename=a.name, accumulated_filename=b.name,
                columns=column_differences(dict(x), dict(y))))
    return dict(native_count=len(la), accumulated_count=len(lb), paired_maps=records,
        unpaired_native=[p.name for p in la[len(lb):]],
        unpaired_accumulated=[p.name for p in lb[len(la):]])


def execute(root):
    import numpy as np
    root = Path(root).resolve()
    manifest = verify(root)
    declaration = manifest['declaration']
    parent = Path(declaration['parent_root'])
    parent_source = parent / 'source'
    cfg = json.loads((parent / 'protocol.json').read_text())['config']
    source = root / 'source'
    sys.path.insert(0, str(source))
    helper = load(parent_source / 'run_free_complex_mesh_qualification_v2.py')
    module = helper.load_model(parent_source)
    mapper = helper.load_mesh(parent_source, module)
    old_stream = helper.load_storage(parent_source)
    new_stream = load(source / 'candidate_stream.py')
    cases = root / 'cases'
    cases.mkdir(exist_ok=False)
    started = time.monotonic()
    results = []
    physics = cfg['registered_protocol']['physics']
    write(root / 'status.json', dict(stage='running', completed_conditions=0, total_conditions=6))
    for condition in declaration['conditions']:
        tag, n = condition['id'], condition['subdivisions']
        spec = dict(subdivisions=n, energy_fraction=declaration['energy_accounting_fraction'])
        model, prepared, _ = helper.prepare(module, cfg, spec)
        donor_path = parent / 'analysis/cases' / f'n{n}_refined.npz'
        with np.load(donor_path, allow_pickle=False) as donor:
            if not np.array_equal(prepared, donor['initial_vertices']):
                raise ValueError('Prepared state differs from frozen donor')
            if not np.array_equal(model.target_volumes, donor['target_volumes']):
                raise ValueError('Volume targets differ')
            for i, faces in enumerate(model.cell_faces):
                if not np.array_equal(faces, donor[f'cell_faces_{i}']):
                    raise ValueError('Connectivity differs')
            ids = np.flatnonzero(donor['times'] == condition['donor_time'])
            if len(ids) != 1:
                raise ValueError('Unique donor observation missing')
            initial = donor['vertices'][ids[0]].copy()
        trajectories, arrays, signatures = {}, {}, {}
        for label, stream in [('native', old_stream), ('accumulated', new_stream)]:
            path = cases / (tag + '_' + label)
            physical_step = model.step
            def observed_step(vertices, dt):
                candidate, record = physical_step(vertices, dt)
                if label not in signatures:
                    signatures[label] = first_step_signature(candidate, record)
                return candidate, record
            model.step = observed_step
            try:
                trajectory = stream.integrate_streamed(model, module._reference, path,
                    condition['duration'], condition['dt'], initial_vertices=initial,
                    sample_interval=declaration['sample_interval'],
                    maximum_steps=declaration['maximum_steps_per_path'], mesh_module=mapper,
                    mesh_policy=mapper.InterfaceMeshPolicy(**cfg['mesh_policy']),
                    maximum_maps=declaration['maximum_maps_per_path'],
                    representation_gates=cfg['representation_gates'], mesh_method=cfg['mesh_method'],
                    representation_reference=module.tetrahedral_reference(cfg['parameters']['q_reference'],
                        cfg['parameters']['cell_volume'], cfg['parameters']['gamma_medium']))
            finally:
                model.step = physical_step
            trajectory['states'] = np.asarray(trajectory['states']).copy()
            trajectories[label] = trajectory
            payload = {k: trajectory[k] for k in ('times', 'states', 'internal_times', 'sample_indices')}
            payload.update(vertices=payload['states'], initial_vertices=initial,
                final_vertices=trajectory['final_vertices'], final_time=np.asarray(trajectory['final_time']),
                complete=np.asarray(trajectory['complete']), accepted_maps=np.asarray(trajectory['accepted_maps']),
                mesh_energy_jump_total=np.asarray(trajectory['mesh_energy_jump_total']))
            payload.update({f'diag__{k}': v for k, v in trajectory['diagnostics'].items()})
            payload.update({f'attempt__{k}': v for k, v in trajectory['attempt_diagnostics'].items()})
            payload.update(target_volumes=model.target_volumes, reference_length=np.asarray(model.reference_length),
                gamma_medium=np.asarray(model.gamma_medium), gamma_contact=np.asarray(model.gamma_contact), mobility=np.asarray(model.mobility))
            for i, faces in enumerate(model.cell_faces):
                payload[f'cell_faces_{i}'] = faces
            for pair, faces in model.interface_faces_by_pair.items():
                payload[f'interface_faces_{pair[0]}_{pair[1]}'] = faces
            raw_path = cases / (tag + '_' + label + '.npz')
            np.savez_compressed(raw_path, **payload)
            arrays[label] = dict(path=str(raw_path.relative_to(root)), sha256=sha(raw_path),
                accepted_steps=len(trajectory['diagnostics']['accepted_dt']), maps=trajectory['accepted_maps'],
                sum_h=math.fsum(map(float, trajectory['diagnostics']['accepted_dt'])),
                accepted_sum_error=abs(math.fsum(map(float, trajectory['diagnostics']['accepted_dt']))-condition['duration']),
                attempts=len(trajectory['attempt_diagnostics']['accepted']),
                journal_sha256={str(p.relative_to(root)): sha(p) for p in sorted(path.rglob('*')) if p.is_file()})
            if label == 'accumulated':
                arrays[label]['physical_clock_state'] = trajectory['physical_clock_state']
        a, b = trajectories['native'], trajectories['accumulated']
        L = model.reference_length
        metrics = dict(maximum_vertex_displacement_over_L=float(np.max(np.linalg.norm(a['states']-b['states'], axis=2)))/L)
        ga = [model.geometry(x) for x in a['states']]
        gb = [model.geometry(x) for x in b['states']]
        for key, norm in [('energy', physics['reference_energy']), ('free_areas', physics['reference_free_area_each']),
                          ('volumes', np.asarray(physics['target_volumes']))]:
            metrics[key] = float(np.max(abs(np.asarray([g[key] for g in ga])-np.asarray([g[key] for g in gb])) / norm))
        metrics['interface_areas'] = max(abs(x['interface_areas'][p]-y['interface_areas'][p])/physics['reference_interface_area_each']
            for x, y in zip(ga, gb) for p in model.interface_faces_by_pair)
        gates = declaration['matched_trajectory_gates']
        checks = dict(first_step_bitwise_equal=signatures['native'] == signatures['accumulated'],
            both_complete=bool(a['complete'] and b['complete']),
            fixed_observations_equal=np.array_equal(a['times'], b['times']),
            corresponding_vertices=metrics['maximum_vertex_displacement_over_L'] <= gates['maximum_corresponding_vertex_displacement_over_L'],
            energy=metrics['energy'] <= gates['maximum_energy_difference_over_fixed_reference'],
            free_area=metrics['free_areas'] <= gates['maximum_free_area_difference_over_fixed_reference'],
            interface_area=metrics['interface_areas'] <= gates['maximum_interface_area_difference_over_fixed_reference'],
            volume=metrics['volumes'] <= gates['maximum_volume_difference_over_fixed_target'],
            accepted_clock_sum=arrays['accumulated']['accepted_sum_error'] <= declaration['clock_gates']['absolute_sum_h_minus_duration_maximum'])
        difference = dict(accepted_columns=column_differences(a['diagnostics'], b['diagnostics']),
            attempt_columns=column_differences(a['attempt_diagnostics'], b['attempt_diagnostics']),
            maps=map_differences(cases / (tag + '_native/maps'), cases / (tag + '_accumulated/maps')))
        result = dict(condition=condition, passed=all(checks.values()), checks=checks, metrics=metrics,
            paths=arrays, first_step_signatures=signatures, differences=difference)
        results.append(result)
        write(cases / (tag + '_comparison.json'), result)
        write(root / 'status.json', dict(stage='running', completed_conditions=len(results), total_conditions=6,
            last_condition=tag, last_passed=result['passed'], elapsed_seconds=time.monotonic()-started))
        print(json.dumps(serial(dict(condition=tag, passed=result['passed'], metrics=metrics, paths=arrays))), flush=True)
        if resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024 > declaration['resources']['worker_rss_bytes']:
            raise MemoryError('Pilot exceeded the prospective worker RSS limit')
    verify(root)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
    memory_passed = peak <= declaration['resources']['worker_rss_bytes']
    receipt = dict(completed=True, matched_clock_pilot_passed=all(r['passed'] for r in results) and memory_passed,
        results=results, peak_rss_bytes=peak, memory_gate_passed=memory_passed,
        elapsed_seconds=time.monotonic()-started, sources_unchanged=True, original_outcomes_modified=False,
        collision_audit_pending=True, full_mechanics_qualified=False,
        scope=declaration['scope'])
    write(root / 'clock_pilot.json', receipt)
    write(root / 'status.json', dict(stage='physical_probes_finished', completed_conditions=6,
        matched_clock_pilot_passed=receipt['matched_clock_pilot_passed'], collision_audit_pending=True,
        full_mechanics_qualified=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=('prepare', 'run'))
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--declaration', type=Path)
    args = parser.parse_args()
    if args.stage == 'prepare':
        if args.declaration is None:
            parser.error('--declaration is required for prepare')
        prepare(args.root, args.declaration)
    else:
        manifest = admit_run(args.root)
        available = next(int(line.split()[1])*1024 for line in Path('/proc/meminfo').read_text().splitlines()
            if line.startswith('MemAvailable:'))
        if available < manifest['declaration']['resources']['host_memory_reserve_bytes'] + manifest['declaration']['resources']['worker_rss_bytes']:
            raise MemoryError('Insufficient host reserve for the bounded pilot')
        resource.setrlimit(resource.RLIMIT_AS, (manifest['declaration']['resources']['worker_address_space_bytes'],) * 2)
        try:
            execute(args.root)
        except BaseException as error:
            write(args.root / 'failure.json', dict(kind=type(error).__name__, message=str(error),
                partial_evidence_preserved=True, no_automatic_retry=True, full_mechanics_qualified=False))
            write(args.root / 'status.json', dict(stage='failed', error=type(error).__name__ + ': ' + str(error),
                no_automatic_retry=True, full_mechanics_qualified=False))
            raise


if __name__ == '__main__':
    main()
