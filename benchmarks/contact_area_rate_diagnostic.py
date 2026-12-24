"""Saved-state contact-area rates, with no mechanical evolution or gate repair.

The pinned independent reader supplies constrained mechanics. The kinematic
partition retains every vertex and every component of junction motion. P=1 is
an explicit diagnostic convention: relative conductance changes are meaningful
for fixed common permeability, but no biological permeability is inferred.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import resource
import shutil
import sys
import time

for _key in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_key] = '1'
sys.dont_write_bytecode = True

COMPONENTS = ('free_patch_tangent', 'free_patch_normal',
    'interface_patch_tangent', 'interface_patch_normal',
    'contact_rim_tangent', 'contact_rim_transverse',
    'internal_triple_tangent', 'internal_triple_transverse',
    'multicurve_junction_full')


def numpy():
    import numpy as np
    return np


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            digest.update(block)
    return digest.hexdigest()


def require(test, message):
    if not test:
        raise ValueError(message)


def load(path):
    path = Path(path).resolve()
    name = '_area_rate_pinned_' + sha(path)
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
    return sys.modules[name]


def serial(value):
    if isinstance(value, dict):
        return {str(k): serial(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [serial(v) for v in value]
    if hasattr(value, 'tolist'):
        return value.tolist()
    return value


def write(path, value):
    with Path(path).open('x') as stream:
        json.dump(serial(value), stream, indent=2, allow_nan=False)
        stream.write('\n')


def area_gradient(x, faces):
    """Triangle-area first variation; independent FD checks use this scalar area."""
    np = numpy()
    a, b, c = (x[faces[:, i]] for i in range(3))
    cross = np.cross(b-a, c-a)
    norms = np.linalg.norm(cross, axis=1)
    require(np.all(norms > 0) and np.all(np.isfinite(norms)), 'Invalid triangle in area derivative')
    normal = cross/norms[:, None]
    gradient = np.zeros_like(x)
    for i, local in enumerate((np.cross(b-c, normal)/2, np.cross(c-a, normal)/2, np.cross(a-b, normal)/2)):
        np.add.at(gradient, faces[:, i], local)
    return float(norms.sum()/2), gradient


def strata(top, vertex_count):
    """Patch ownership and unique physical-edge classes; never discard a junction."""
    patches = [('free', i, faces) for i, faces in enumerate(top['free'])]
    patches += [('interface', pair, faces) for pair, faces in top['interfaces'].items()]
    memberships = [set() for _ in range(vertex_count)]
    edges = defaultdict(list)
    for kind, key, faces in patches:
        tag = kind, key
        for face in faces:
            a, b, c = map(int, face)
            for vertex in (a, b, c):
                memberships[vertex].add(tag)
            for left, right in ((a, b), (b, c), (c, a)):
                edges[tuple(sorted((left, right)))].append(tag)
    neighbors = {'contact_rim': defaultdict(set), 'internal_triple': defaultdict(set)}
    edge_classes = {}
    for edge, incidence in edges.items():
        tags = set(incidence)
        free_count = sum(tag[0] == 'free' for tag in tags)
        if len(incidence) == len(tags) == 3 and free_count == 2:
            kind = 'contact_rim'
        elif len(incidence) == len(tags) == 3 and free_count == 0:
            kind = 'internal_triple'
        elif len(incidence) == 2 and len(tags) == 1:
            kind = 'within_patch'
        else:
            raise ValueError('Unexpected physical edge incidence: '+str((edge, incidence)))
        edge_classes[edge] = kind
        if kind in neighbors:
            a, b = edge
            neighbors[kind][a].add(b)
            neighbors[kind][b].add(a)
    groups = defaultdict(list)
    for i, membership in enumerate(memberships):
        require(bool(membership), 'Vertex outside physical mesh')
        free_count = sum(tag[0] == 'free' for tag in membership)
        if len(membership) == 1:
            kind = 'free_patch' if free_count == 1 else 'interface_patch'
        elif len(membership) == 3 and free_count == 2 and len(neighbors['contact_rim'][i]) == 2:
            kind = 'contact_rim'
        elif len(membership) == 3 and free_count == 0 and len(neighbors['internal_triple'][i]) == 2:
            kind = 'internal_triple'
        else:
            kind = 'multicurve_junction'
        groups[kind].append(i)
    return dict(memberships=memberships, neighbors=neighbors, groups=dict(groups), edge_classes=edge_classes)


def velocity_components(x, velocity, top, information=None):
    """Orthogonal per-vertex kinematic split; tangents are not an exact mesh gauge."""
    np = numpy()
    information = strata(top, len(x)) if information is None else information
    normals = np.zeros_like(x)
    for faces in [*top['free'], *top['interfaces'].values()]:
        cross = np.cross(x[faces[:, 1]]-x[faces[:, 0]], x[faces[:, 2]]-x[faces[:, 0]])
        for k in range(3):
            np.add.at(normals, faces[:, k], cross)
    components = {name: np.zeros_like(velocity) for name in COMPONENTS}
    for kind, identifiers in information['groups'].items():
        for i in identifiers:
            if kind in ('free_patch', 'interface_patch'):
                length = np.linalg.norm(normals[i])
                require(length > 0, 'Undefined area-weighted patch normal')
                normal = normals[i]/length
                normal_velocity = (velocity[i]@normal)*normal
                components[kind+'_normal'][i] = normal_velocity
                components[kind+'_tangent'][i] = velocity[i]-normal_velocity
            elif kind in ('contact_rim', 'internal_triple'):
                left, right = sorted(information['neighbors'][kind][i])
                tangent = x[right]-x[left]
                length = np.linalg.norm(tangent)
                require(length > 0, 'Undefined curve chord tangent')
                tangent = tangent/length
                tangent_velocity = (velocity[i]@tangent)*tangent
                components[kind+'_tangent'][i] = tangent_velocity
                components[kind+'_transverse'][i] = velocity[i]-tangent_velocity
            elif kind == 'multicurve_junction':
                components['multicurve_junction_full'][i] = velocity[i]
            else:
                raise ValueError('Unknown vertex stratum')
    return components, information


def conductance_laplacian(areas, pairs, volume):
    """Diagnostic P=1: K has face areas as conductances, Delta=-M^-1 K."""
    np = numpy()
    k = np.zeros((len(volume), len(volume)))
    for (i, j), value in zip(pairs, areas):
        k[i, i] += value
        k[j, j] += value
        k[i, j] -= value
        k[j, i] -= value
    return -k/np.asarray(volume)[:, None]


def finite_difference_rate(times, values, index, width):
    """Central except final endpoint, where a second-order backward stencil is used."""
    np = numpy()
    t = float(times[index])
    def sample(when):
        ids = np.flatnonzero(times == when)
        require(len(ids) == 1, 'Missing exact saved area observation')
        return values[int(ids[0])]
    if t+width <= float(times[-1]):
        return (sample(t+width)-sample(t-width))/(2*width)
    return (3*sample(t)-4*sample(t-width)+sample(t-2*width))/(2*width)


def adjusted_areas(times, areas, maps):
    """Subtract signed zero-time jumps; this is accounting, not a new trajectory."""
    np = numpy()
    result = np.array(areas, copy=True)
    for item in maps:
        result[np.asarray(times) >= item['time_after']] -= np.asarray(item['interface_area_jump'])
    return result


def snapshot(x, cells, top, reader, volume_targets, length, gm, gc, mobility, thresholds):
    np = numpy()
    mechanics, velocity = reader.mechanics(x, cells, top, gamma_medium=gm, gamma_contact=gc, mobility=mobility, detailed=True)
    components, information = velocity_components(x, velocity, top)
    masses = mechanics['raw']['masses']
    gradient = mechanics['raw']['energy_gradient']
    volume_gradients = mechanics['raw']['volume_gradients']
    pressure_gradient = np.einsum('a,aid->id', mechanics['pressure'], volume_gradients)
    residual = gradient-pressure_gradient
    summed = sum(components.values())
    squared = float(np.sum(masses[:, None]*velocity*velocity))
    part_squared = {name: float(np.sum(masses[:, None]*value*value)) for name, value in components.items()}
    speed_scale = float(np.max(np.linalg.norm(velocity, axis=1)))/length
    work = {name: dict(energy=float(np.sum(gradient*value)), pressure=float(np.sum(pressure_gradient*value)),
        residual=float(np.sum(residual*value)), dissipation=float(part_squared[name]/mobility),
        volume_rates=np.einsum('aid,id->a', volume_gradients, value)) for name, value in components.items()}
    areas, gradients, reader_gradient_error = [], [], 0.
    for pair in sorted(top['interfaces']):
        faces = top['interfaces'][pair]
        area, local = area_gradient(x, faces)
        independent_areas, independent_gradient = reader.area_gradient(x, faces)
        reader_gradient_error = max(reader_gradient_error, float(np.max(abs(local-independent_gradient))), abs(area-float(independent_areas.sum())))
        areas.append(area)
        gradients.append(independent_gradient)
    gradients, areas = np.asarray(gradients), np.asarray(areas)
    rates = np.einsum('pvd,vd->p', gradients, velocity)
    component_rates = {name: np.einsum('pvd,vd->p', gradients, value) for name, value in components.items()}
    rate_error = float(np.max(abs(rates-sum(component_rates.values()))))
    fd = []
    for relative_displacement in thresholds['directional_fd_relative_displacements']:
        if speed_scale == 0:
            difference = np.zeros_like(rates)
        else:
            epsilon = relative_displacement/speed_scale
            plus = np.array([area_gradient(x+epsilon*velocity, top['interfaces'][pair])[0] for pair in sorted(top['interfaces'])])
            minus = np.array([area_gradient(x-epsilon*velocity, top['interfaces'][pair])[0] for pair in sorted(top['interfaces'])])
            difference = (plus-minus)/(2*epsilon)
        scale = np.maximum(areas*speed_scale, thresholds['normalization_floor'])
        fd.append(dict(relative_displacement=relative_displacement, derivative=difference,
            maximum_normalized_error=float(np.max(abs(difference-rates)/scale))))
    gwork = float(np.sum(gradient*velocity))
    pwork = float(np.sum(pressure_gradient*velocity))
    dissipation = float(mechanics['dissipation_rate'])
    virtual_scale = max(abs(gwork), dissipation, thresholds['normalization_floor'])
    numeric = dict(
        partition_closure=float(np.max(abs(summed-velocity)))/max(float(np.max(abs(velocity))), thresholds['normalization_floor']),
        orthogonal_squared_speed_closure=abs(squared-sum(part_squared.values()))/max(squared, thresholds['normalization_floor']),
        velocity_force_identity=float(np.max(abs(velocity+mobility*residual/masses[:, None])))/max(float(np.max(abs(velocity))), thresholds['normalization_floor']),
        interface_rate_closure=rate_error/max(float(np.max(areas))*speed_scale, thresholds['normalization_floor']),
        energy_work_component_closure=abs(gwork-sum(w['energy'] for w in work.values()))/virtual_scale,
        pressure_work_component_closure=abs(pwork-sum(w['pressure'] for w in work.values()))/virtual_scale,
        component_residual_dissipation_identity=max(abs(w['residual']+w['dissipation']) for w in work.values())/virtual_scale,
        energy_dissipation_identity=abs(gwork+dissipation)/virtual_scale,
        total_pressure_work=abs(pwork)/virtual_scale,
        reader_area_gradient_absolute_error=reader_gradient_error,
        maximum_volume_rate=float(np.max(abs(mechanics['volume_rate']))),
        maximum_relative_volume_error=float(np.max(abs(mechanics['volumes']/volume_targets-1))))
    checks = {name: value <= thresholds['identity_relative_tolerance'] for name, value in numeric.items()
        if name not in ('reader_area_gradient_absolute_error', 'maximum_volume_rate', 'maximum_relative_volume_error')}
    checks.update(reader_gradient=numeric['reader_area_gradient_absolute_error'] <= thresholds['geometry_absolute_tolerance'],
        volume_rate=numeric['maximum_volume_rate'] <= thresholds['geometry_absolute_tolerance'],
        volume=numeric['maximum_relative_volume_error'] <= thresholds['geometry_absolute_tolerance'],
        directional_area_derivative=fd[-1]['maximum_normalized_error'] <= thresholds['directional_fd_normalized_tolerance'])
    tangent_names = [name for name in components if name.endswith('_tangent')]
    tangent_rate = sum(component_rates[name] for name in tangent_names)
    return dict(passed=all(checks.values()), checks=checks, numerical_identities=numeric,
        areas=areas, area_rates=rates, relative_conductance_rates=rates/areas,
        component_area_rates=component_rates, tangent_area_rate=tangent_rate,
        transverse_and_junction_area_rate=rates-tangent_rate,
        full_rms_speed_over_L=float(np.sqrt(squared/masses.sum()))/length,
        tangent_squared_speed_fraction=sum(part_squared[name] for name in tangent_names)/max(squared, thresholds['normalization_floor']),
        component_squared_speed_fractions={name: value/max(squared, thresholds['normalization_floor']) for name, value in part_squared.items()},
        component_virtual_work=work, total_energy_rate=gwork, total_dissipation=dissipation,
        total_pressure_work=pwork, directional_area_derivative_checks=fd,
        directional_fd_static_perturbation_geometries=0 if speed_scale == 0 else 2*len(fd),
        group_counts={name: len(ids) for name, ids in information['groups'].items()},
        junction_ids=information['groups'].get('multicurve_junction', []),
        pressure=mechanics['pressure'], energy=float(mechanics['energy']), volumes=mechanics['volumes'])


def pinned_inputs(protocol):
    for path, expected in protocol['inputs_sha256'].items():
        require(sha(path) == expected, 'Changed frozen diagnostic input: '+path)


def execute(protocol, output):
    np = numpy()
    start = time.perf_counter()
    pinned_inputs(protocol)
    root = Path(protocol['parent_root'])
    reader = load(root/'source/free_complex_independent_reader.py')
    manifest = json.loads((root/'protocol.json').read_text())
    require(manifest['registered_before_dynamics'] is True, 'Parent study not prospectively frozen')
    joined = json.loads((root/'analysis/joint_assessment.json').read_text())
    require(joined['assessment_complete'] is True and joined['qualified'] is False, 'Unexpected parent outcome')
    reports, maps_total = [], 0
    for specification in protocol['cases']:
        case_id = specification['id']
        path = root/'analysis/cases'/f'{case_id}.npz'
        receipt = json.loads(path.with_suffix('.json').read_text())
        require(receipt['arrays_sha256'] == sha(path) and receipt['trajectory_complete'] and receipt['final_time'] == 180., 'Parent case is incomplete/changed')
        with np.load(path, allow_pickle=False) as raw:
            times, vertices = raw['times'], raw['vertices']
            cells = [raw[f'cell_faces_{i}'] for i in range(4)]
            interfaces = {pair: raw[f'interface_faces_{pair[0]}_{pair[1]}'] for pair in map(tuple, raw['interface_pairs'].tolist())}
            top = reader.topology(cells, interfaces)
            require(not top['errors'], 'Invalid physical topology')
            length, gm, gc, mobility = (float(raw[key]) for key in ('reference_length','gamma_medium','gamma_contact','mobility'))
            targets = raw['target_volumes']
            selected = []
            for when in protocol['force_snapshot_times']:
                ids = np.flatnonzero(times == when)
                require(len(ids) == 1, 'Selected force snapshot unavailable')
                selected.append(int(ids[0]))
            map_index = path.with_suffix('').with_name(case_id+'_journal')/'maps/index.jsonl'
            rows = [json.loads(line) for line in map_index.read_text().splitlines()]
            maps = []
            for item in rows:
                if not protocol['late_interval'][0] < item['time_after'] <= protocol['late_interval'][1]:
                    continue
                map_path = map_index.parent/item['filename']
                require(item['sha256'] == sha(map_path), 'Changed late mesh-map archive')
                with np.load(map_path, allow_pickle=False) as mapped:
                    jump = np.array([area_gradient(mapped['mesh__post_vertices'], top['interfaces'][pair])[0]-area_gradient(mapped['mesh__pre_vertices'], top['interfaces'][pair])[0] for pair in sorted(top['interfaces'])])
                    require(np.max(abs(jump-mapped['mesh__interface_area_delta'])) <= protocol['numerical_gates']['geometry_absolute_tolerance'], 'Map area jump reconstruction differs')
                    maps.append(dict(map_index=item['map_index'], time_after=item['time_after'],
                        path=str(map_path), sha256=item['sha256'], interface_area_jump=jump))
            maps_total += len(maps)
            late_ids = np.flatnonzero(times >= protocol['late_interval'][0]-max(protocol['saved_fd_widths']))
            late_times = times[late_ids]
            require(len(late_times) == 43 and late_times[0] == 169.5 and late_times[-1] == 180., 'Area-only observation coverage changed')
            area_series = np.array([[area_gradient(vertices[index], top['interfaces'][pair])[0] for pair in sorted(top['interfaces'])] for index in late_ids])
            physical_series = adjusted_areas(late_times, area_series, maps)
            snapshots = []
            for index in selected:
                result = snapshot(vertices[index], cells, top, reader, targets, length, gm, gc, mobility, protocol['numerical_gates'])
                result['time'] = float(times[index])
                require(set(map(int,raw['quadruple_points'])).issubset(result['junction_ids']), 'Quadruple junction dropped from full-velocity component')
                li = int(np.flatnonzero(late_times == times[index])[0])
                result['saved_area_finite_differences'] = [dict(width=width,
                    map_adjusted_derivative=finite_difference_rate(late_times, physical_series, li, width),
                    raw_derivative=finite_difference_rate(late_times, area_series, li, width),
                    difference_from_instantaneous=finite_difference_rate(late_times, physical_series, li, width)-result['area_rates']) for width in protocol['saved_fd_widths']]
                snapshots.append(result)
            first = int(np.flatnonzero(late_times == protocol['late_interval'][0])[0])
            areas0 = area_series[first]
            mapsum = sum((item['interface_area_jump'] for item in maps), start=np.zeros(len(areas0)))
            represented_delta = area_series[-1]-areas0
            physical_delta = represented_delta-mapsum
            pairs = sorted(top['interfaces'])
            operators = [conductance_laplacian(area, pairs, targets) for area in area_series[first:]]
            operator0 = operators[0]
            reports.append(dict(case_id=case_id, subdivisions=specification['subdivisions'], snapshots=snapshots,
                interfaces=pairs, maps_in_late_window=maps, late_times=late_times[first:],
                late_areas=area_series[first:], late_map_adjusted_areas=physical_series[first:],
                represented_area_delta=represented_delta, physical_area_delta=physical_delta, map_area_delta=mapsum,
                represented_relative_conductance_delta=represented_delta/areas0,
                physical_relative_conductance_delta=physical_delta/areas0,
                map_relative_conductance_delta=mapsum/areas0,
                maximum_late_relative_conductance_excursion=float(np.max(abs(area_series[first:]/areas0-1))),
                maximum_late_relative_transport_operator_excursion=max(float(np.linalg.norm(op-operator0)/np.linalg.norm(operator0)) for op in operators),
                late_drift_accounting_absolute_error=float(np.max(abs(represented_delta-physical_delta-mapsum))),
                inherited_failed_source_checks=[name for name, passed in receipt['checks'].items() if not passed]))
        require(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024 <= protocol['resources']['maximum_rss_bytes'], 'Saved-state analysis exceeded memory guard')
    trend = []
    for when in protocol['force_snapshot_times']:
        values = [next(s for s in case['snapshots'] if s['time'] == when) for case in reports]
        medium, fine = values[1]['areas'], values[2]['areas']
        trend.append(dict(time=when,
            full_rms_speeds_over_L=[s['full_rms_speed_over_L'] for s in values],
            tangent_squared_speed_fractions=[s['tangent_squared_speed_fraction'] for s in values],
            maximum_absolute_relative_conductance_rate=[float(np.max(abs(s['relative_conductance_rates']))) for s in values],
            maximum_absolute_tangent_relative_conductance_rate=[float(np.max(abs(s['tangent_area_rate']/s['areas']))) for s in values],
            medium_fine_maximum_relative_area_difference=float(np.max(abs(medium/fine-1))),
            medium_fine_maximum_relative_rate_difference=float(np.max(abs(values[1]['relative_conductance_rates']-values[2]['relative_conductance_rates'])))))
    require(maps_total == protocol['bounded_work']['late_mesh_maps'], 'Late map coverage changed')
    pinned_inputs(protocol)
    passed = all(snapshot['passed'] for case in reports for snapshot in case['snapshots'])
    passed &= all(case['late_drift_accounting_absolute_error'] <= protocol['numerical_gates']['geometry_absolute_tolerance'] for case in reports)
    report = dict(completed=True, numerical_diagnostic_passed=bool(passed), protocol_version=protocol['version'],
        cases=reports, mesh_trend=trend, force_snapshots=sum(len(c['snapshots']) for c in reports), late_maps=maps_total,
        area_only_saved_geometries=129, area_only_map_geometries=2*maps_total,
        directional_fd_static_perturbation_geometries=sum(s['directional_fd_static_perturbation_geometries'] for c in reports for s in c['snapshots']),
        source_inputs_unchanged=True, inputs_sha256=protocol['inputs_sha256'],
        original_outcomes_modified=False, new_physical_steps=0, new_developmental_histories=0,
        full_mechanics_qualified=False, chemistry_integrated=False, permeability_calibrated=False,
        interpretation=protocol['interpretation'], elapsed_seconds=time.perf_counter()-start,
        peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024)
    return report


def make_figure(report, output):
    """Compact descriptive plot of existing readouts; no additional evaluations."""
    np = numpy()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    cases = report['cases']
    mesh = np.array([case['subdivisions'] for case in cases])
    ends = [case['snapshots'][-1] for case in cases]
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.3), constrained_layout=True)
    for key, label in [('area_rates', 'Full velocity'), ('tangent_area_rate', 'Tangential components'),
                       ('transverse_and_junction_area_rate', 'Normal / transverse / junction')]:
        values = [np.sqrt(np.mean((np.asarray(state[key])/state['areas'])**2)) for state in ends]
        axes[0].plot(mesh, values, 'o-', label=label)
    axes[0].set(xlabel='Mesh subdivisions', ylabel='RMS relative interface-area rate', title='Instantaneous rates at time 180')
    axes[0].set_xticks(mesh)
    axes[0].ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
    axes[0].legend(fontsize=7)
    positions = np.arange(len(cases))
    for shift, key, label in [(-.25, 'represented_relative_conductance_delta', 'Saved net'),
                             (0., 'physical_relative_conductance_delta', 'Physical'),
                             (.25, 'map_relative_conductance_delta', 'Mesh map')]:
        axes[1].bar(positions+shift, [np.max(np.abs(case[key])) for case in cases], width=.23, label=label)
    axes[1].set_xticks(positions, list(map(str, mesh)))
    axes[1].set(xlabel='Mesh subdivisions', ylabel='Maximum absolute relative edge change', title='Contact-conductance change, time 170–180')
    axes[1].ticklabel_format(axis='y', style='sci', scilimits=(0, 0))
    axes[1].legend(fontsize=7)
    fig.savefig(output/'contact_area_rates.png', dpi=180)
    fig.savefig(output/'contact_area_rates.svg')
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--protocol', type=Path, default=Path(__file__).resolve().parents[1]/'docs/contact_area_rate_protocol.json')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    protocol_path = args.protocol.resolve()
    protocol = json.loads(protocol_path.read_text())
    resource.setrlimit(resource.RLIMIT_AS, (protocol['resources']['maximum_address_space_bytes'],)*2)
    output = (args.output or Path(protocol['output_root'])).resolve()
    output.mkdir(exist_ok=False, parents=True)
    source = output/'source'
    source.mkdir()
    files = [Path(__file__).resolve(), protocol_path,
        Path(__file__).resolve().parents[1]/'tests/test_contact_area_rate_diagnostic.py']
    for path in files:
        shutil.copyfile(path, source/path.name)
    write(output/'manifest.json', dict(created_utc=datetime.now(timezone.utc).isoformat(),
        protocol_sha256=sha(protocol_path), registered_before_analysis=True,
        sources_sha256={str(path.relative_to(output)):sha(path) for path in source.iterdir()},
        inputs_sha256=protocol['inputs_sha256'], no_physical_steps=True, no_gate_changes=True))
    result = execute(protocol, output)
    make_figure(result, output)
    result['peak_rss_bytes'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss*1024
    require(result['peak_rss_bytes'] <= protocol['resources']['maximum_rss_bytes'], 'Figure/report stage exceeded memory guard')
    for path in source.iterdir():
        require(sha(path) == sha(next(p for p in files if p.name == path.name)), 'Executing source/protocol/tests changed during diagnostic')
    write(output/'results.json', result)
    print(json.dumps({key:result[key] for key in ('completed','numerical_diagnostic_passed','force_snapshots','late_maps','elapsed_seconds','peak_rss_bytes','full_mechanics_qualified')}, indent=2))
    return 0 if result['numerical_diagnostic_passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
