"""Run the scoped curved-contact reference panel without dynamics promotion."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
import os
from pathlib import Path
import platform
import sys
import time

import numpy as np
import scipy

from benchmarks import curved_contact_manufactured as B
from embryo.curved_contact_fixture import four_cell_fixture, doublet_reference
from embryo.curved_contact_mesh_audit import audit_mesh, BROADPHASE_PATH

ROOT = B.ROOT
FILES = (ROOT/'docs/curved_contact_manufactured_protocol.md',
         ROOT/'benchmarks/curved_contact_manufactured.py', Path(__file__).resolve(),
         ROOT/'embryo/curved_contact_fixture.py', ROOT/'embryo/curved_contact_transport.py',
         ROOT/'embryo/curved_contact_mesh_audit.py', ROOT/'embryo/vertex_intersection.py',
         ROOT/'embryo/power_partition.py', BROADPHASE_PATH,
         ROOT/'tests/test_curved_contact_fixture.py', ROOT/'tests/test_curved_contact_transport.py',
         ROOT/'tests/test_curved_contact_mesh_audit.py', ROOT/'tests/test_curved_contact_manufactured_panel.py')


def pins():
    return {str(p): B.sha(p) for p in FILES}


def plain(value):
    if isinstance(value, np.ndarray): return value.tolist()
    if isinstance(value, np.generic): return value.item()
    if isinstance(value, dict): return {str(k): plain(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)): return [plain(v) for v in value]
    return value


def jsonfile(path, data):
    with Path(path).open('x') as f:
        json.dump(plain(data), f, indent=2, allow_nan=False, sort_keys=True)
        f.write('\n')


def mesh_worker(n, output):
    output = Path(output)
    entries = []
    for i, t in enumerate(B.MESH_TIMES):
        d = B.separation(t)
        fixture = four_cell_fixture(d, control_separation=1.8, subdivisions=n)
        audit = audit_mesh(fixture)
        if fixture.get('status') != 'resolved':
            entries.append({'time': t, 'status': 'unresolved', 'audit': audit})
            continue
        ref0, ref1 = B.analytic(d), B.analytic(1.8)
        expected_pairs = {(0, 1), (2, 3)} if d < 2. else {(2, 3)}
        pairs = set(fixture['interface_faces'])
        verts0, verts1 = (set(np.asarray(fixture['cell_faces'][j]).ravel()) for j in (0, 1))
        gap_ownership_pass = d < 2. or not (verts0 & verts1)
        # Concentric x-separated cap/sphere geometry gives the exact prescribed gap.
        status_pass = ((d < 2. and fixture['references'][0]['status'] == 'contact') or
                       (d > 2. and fixture['references'][0]['status'] == 'gap' and ref0[3] > 0))
        interfaces = audit['interface_areas']
        area_errors = [abs(float(interfaces.get(pair, 0.))-target) for pair, target in
                       (((0, 1), ref0[1]), ((2, 3), ref1[1]))]
        free_errors = [abs(float(audit['free_areas'][j])-(ref0[2] if j < 2 else ref1[2])) for j in range(4)]
        volume_errors = [abs(float(v)/B.V-1) for v in audit['volumes']]
        snap = {'vertices': fixture['vertices'], **{f'cell_faces_{k}': f for k, f in enumerate(fixture['cell_faces'])}}
        for pair, faces in fixture['interface_faces'].items(): snap[f'interface_{pair[0]}_{pair[1]}'] = faces
        filename = f'mesh_n{n}_sample{i:02}.npz'
        digest = B.write_npz(output/filename, snap)
        entries.append(dict(time=t, separation=d, gap=ref0[3], status=fixture['references'][0]['status'],
            expected_topology=bool(pairs == expected_pairs), gap_ownership_pass=bool(gap_ownership_pass),
            status_pass=bool(status_pass), area_errors=area_errors, free_errors=free_errors,
            volume_errors=volume_errors, audit=plain(audit), snapshot=filename, sha256=digest))
        print(f'mesh n={n} sample={i+1}/{len(B.MESH_TIMES)} collisions={audit["collision_count"]}', flush=True)
    return {'subdivisions': n, 'entries': entries}


def maximum_area_error(output, n, transport):
    largest = 0.
    for case in B.CASES:
        for clock in B.CLOCKS:
            with np.load(output/f'{case}_n{n}_dt{clock}.npz', allow_pickle=False) as a:
                times, areas = a['times'], a['areas']
                callback = B.geometry(None, case, independent=True)
                for k, (lo, hi) in enumerate(zip(times[:-1], times[1:])):
                    expected = callback((lo+hi)/2)[1]
                    largest = max(largest, abs(areas[k, 0, 1]-expected[0, 1]),
                                  abs(areas[k, 2, 3]-expected[2, 3]))
    for case in B.CASES:
        candidate, truth = B.geometry(n, case), B.geometry(None, case, independent=True)
        for t in B.OBSERVATIONS:
            x, y = candidate(t)[1], truth(t)[1]
            largest = max(largest, abs(x[0, 1]-y[0, 1]), abs(x[2, 3]-y[2, 3]))
    return float(largest)


def event_audit(output):
    moving, static = B.geometry(48, 'moving_finite'), B.geometry(48, 'static')
    sampled = [(float(t), B.separation(float(t)), float(moving(t)[1][0, 1]),
                float(static(t)[1][0, 1])) for t in np.linspace(0, 1, 257)]
    # Event status comes from the supplied geometry, not hard-coded graph labels.
    for event in B.EVENTS:
        if doublet_reference(B.separation(event))['status'] != 'unresolved_tangency':
            raise ValueError('exact tangency not unresolved')
    geometric = all((area > 0 and d < 2) or (area == 0 and d >= 2) for t, d, area, static_area in sampled)
    static_constant = all(static_area > 0 and static_area == sampled[0][3] for _, _, _, static_area in sampled)
    brackets = []
    for clock in B.CLOCKS:
        with np.load(output/f'moving_finite_n48_dt{clock}.npz', allow_pickle=False) as z:
            times, areas = z['times'], z['areas'][:, 0, 1]
            for index, event in enumerate(B.EVENTS):
                k = int(np.where(times == event)[0][0])
                left_mid, right_mid = (times[k-1]+times[k])/2, (times[k]+times[k+1])/2
                statuses = (doublet_reference(B.separation(left_mid))['status'],
                            doublet_reference(B.separation(right_mid))['status'])
                expected = ('contact', 'gap') if index == 0 else ('gap', 'contact')
                gap_t = right_mid if index == 0 else left_mid
                contact_area = areas[k-1] if index == 0 else areas[k]
                brackets.append({'clock': clock, 'event': event, 'left': float(left_mid),
                    'right': float(right_mid), 'left_status': statuses[0], 'right_status': statuses[1],
                    'positive_gap': float(B.separation(gap_t)-2.),
                    'passed': bool(statuses == expected and B.separation(gap_t) > 2. and
                                   right_mid-left_mid <= 1/clock+1e-14 and contact_area > 0)})
    return {'analytic_topology_consistent': geometric, 'static_contact_constant': static_constant,
            'sampled_positive_gap_count': sum(d > 2 for _, d, _, _ in sampled),
            'tangencies_unresolved': True, 'brackets': brackets}


def judge(output, geometry_results, transport):
    limits = {'volume': (.08, .025, .008), 'area': (.04, .012, .0035),
              'free': (1.2, .35, .10), 'concentration': (.005, .002, .001)}
    mesh_summaries = {}
    for n in B.MESHES:
        rows = geometry_results[str(n)]['entries']
        mesh_summaries[str(n)] = dict(
            volume=max(max(x['volume_errors']) for x in rows),
            area=max(max(x['area_errors']) for x in rows),
            free=max(max(x['free_errors']) for x in rows),
            chemical_area=maximum_area_error(output, n, transport),
            structure_pass=all(x['audit']['passed'] and x['expected_topology'] and x['gap_ownership_pass'] and x['status_pass'] for x in rows),
            collision_count=sum(x['audit']['collision_count'] for x in rows))
    checks = {}
    checks['mesh_coverage'] = all(len(geometry_results[str(n)]['entries']) == len(B.MESH_TIMES) for n in B.MESHES)
    checks['mesh_integrity'] = all(mesh_summaries[str(n)]['structure_pass'] for n in B.MESHES)
    for kind in ('volume', 'area', 'free'):
        for i, n in enumerate(B.MESHES):
            checks[f'{kind}_n{n}'] = mesh_summaries[str(n)][kind] <= limits[kind][i]
        checks[f'{kind}_refinement'] = all(mesh_summaries[str(b)][kind] <= .65*mesh_summaries[str(a)][kind]+1e-12
                                           for a, b in zip(B.MESHES[:-1], B.MESHES[1:]))
    for i, n in enumerate(B.MESHES):
        checks[f'chemical_area_n{n}'] = mesh_summaries[str(n)]['chemical_area'] <= limits['area'][i]
    area_values = [mesh_summaries[str(n)]['chemical_area'] for n in B.MESHES]
    checks['chemical_area_refinement'] = all(b <= .65*a+1e-12 for a, b in zip(area_values[:-1], area_values[1:]))
    cases = transport['cases']
    checks['case_coverage'] = len(cases) == 36
    checks['case_integrity'] = all(x['transport_pass'] and x['maximum_antisymmetry_error'] <= 1e-11 for x in cases.values())
    checks['reference_stability'] = max(transport['reference_tolerance_differences'].values()) <= 1e-9
    checks['case_accuracy'] = all(cases[f'{case}_n{n}_dt{clock}']['maximum_concentration_error'] <= limits['concentration'][i]
        for i, n in enumerate(B.MESHES) for clock in B.CLOCKS for case in B.CASES)
    controls = transport['controls']
    checks['control_coverage'] = len(controls) == 18
    checks['control_integrity'] = all(x['transport_pass'] and x['concentration_change_max'] <= 1e-12 and
                                      x['maximum_antisymmetry_error'] <= 1e-11 for x in controls.values())
    checks['shifted_clock'] = transport['shifted']['transport_pass'] and transport['shifted']['maximum_antisymmetry_error'] <= 1e-11
    # Common-observation accuracy and temporal order in all four finest-mesh controls.
    for case in B.CASES:
        arrays = [np.asarray(cases[f'{case}_n48_dt{k}']['observed_concentration']) for k in B.CLOCKS]
        d1, d2 = (float(np.max(abs(arrays[j]-arrays[j+1]))) for j in (0, 1))
        checks[f'clock_{case}'] = d1 <= .001 and d2 <= .0005 and d2 <= d1+1e-10
    exact = [np.asarray(transport['exact_clock'][str(k)]) for k in B.CLOCKS]
    ed1, ed2 = (float(np.max(abs(exact[j]-exact[j+1]))) for j in (0, 1))
    with np.load(output/'reference_moving_finite_normal.npz', allow_pickle=False) as saved:
        ref = saved['observed_amounts']/B.CAPACITIES
    checks['exact_clock'] = ed2 <= ed1+1e-10 and np.max(abs(exact[-1]-ref)) <= .0005
    transfer_errors = {}
    for case in B.CASES:
        actual = np.array(cases[f'{case}_n48_dt128']['event_interval_direct_transfer'])
        wanted = np.array(transport['reference_transfers'][case])
        transfer_errors[case] = float(np.max(abs(actual-wanted)))
    checks['interval_transfers'] = max(transfer_errors.values()) <= .002
    events = event_audit(output)
    checks['event_geometry'] = events['analytic_topology_consistent'] and events['static_contact_constant'] and events['sampled_positive_gap_count'] > 0 and all(b['passed'] for b in events['brackets'])
    checks['tangency_abstention'] = events['tangencies_unresolved'] and all(four_cell_fixture(2., control_separation=1.8, subdivisions=n)['status'] == 'unresolved' for n in B.MESHES)
    return {'passed': all(checks.values()), 'checks': checks, 'failed_checks': [k for k,v in checks.items() if not v],
            'mesh_summaries': mesh_summaries, 'event_audit': events, 'transfer_errors': transfer_errors,
            'exact_clock_differences': [ed1, ed2]}


def main(output, workers):
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    before = pins()
    jsonfile(output/'manifest.json', {'study': 'curved-contact-manufactured-v1', 'scope': 'prescribed disconnected doublets and finite effective pool; no free mechanics',
        'files_sha256': before, 'python': sys.version, 'numpy': np.__version__, 'scipy': scipy.__version__,
        'platform': platform.platform(), 'mesh_times': B.MESH_TIMES, 'cases': B.CASES,
        'preflight_disclosed': 'static mesh preflight and four fine-clock transport cases inspected before this panel'})
    print('Starting transport and reference runs', flush=True)
    transport = B.run_transport(output)
    jsonfile(output/'transport_summary.json', transport)
    print('Starting explicit mesh audits', flush=True)
    geometry_results, errors = {}, []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures = {pool.submit(mesh_worker, n, str(output)): n for n in B.MESHES}
        for future in as_completed(futures):
            n = futures[future]
            try:
                geometry_results[str(n)] = future.result()
            except Exception as exc:
                errors.append({'subdivisions': n, 'error': repr(exc)})
    if not errors:
        decision = judge(output, geometry_results, transport)
    else:
        decision = {'passed': False, 'failed_checks': ['mesh_worker_exception'], 'checks': {'mesh_worker_exception': False}}
    after = pins()
    if before != after:
        decision['passed'] = False
        decision['failed_checks'].append('source_pins_changed')
    result = {'version': 'curved-contact-manufactured-v1', 'post_preflight': True,
              'scope': 'prescribed shapes and motion, disconnected doublets, finite effective bath; no mechanical event or biological outcome',
              'case_count': len(transport['cases']), 'control_count': len(transport['controls']),
              'mesh_observation_count': sum(len(v['entries']) for v in geometry_results.values()),
              'geometry': geometry_results, 'decision': decision, 'errors': errors,
              'pins_unchanged': before == after, 'elapsed_seconds': time.monotonic()-start}
    jsonfile(output/'result.json', result)
    print(json.dumps({'passed': decision['passed'], 'failed_checks': decision['failed_checks'],
                      'elapsed_seconds': result['elapsed_seconds'], 'errors': errors}, indent=2), flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--output', required=True)
    p.add_argument('--workers', type=int, default=3, choices=(1, 2, 3))
    args = p.parse_args()
    main(args.output, args.workers)
