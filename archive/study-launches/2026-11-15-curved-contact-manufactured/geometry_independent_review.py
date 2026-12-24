"""Independent saved-mesh review of the prescribed curved-contact panel.

Reads but does not modify panel artifacts. Reconstructs topology and geometry
without importing the fixture, panel, or producer's mesh auditor. A distinct
cKDTree/AABB broad phase feeds the same project's exact narrow-phase predicate;
thus this collision check is not independent of that predicate. It applies to
saved frames only, not the continuous motion or force-driven mechanics.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from embryo.vertex_intersection import ExactTriangleIntersector

MESHES = (12, 24, 48)
TIMES = (0., .125, .249, .251, .375, .5, .625, .749, .751, .875, 1.)
VOLUME = 4 * math.pi / 3


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def reference(d):
    """Independent bisection of sphere-cap volume's cubic, unit cell volume."""
    if d == 2.:
        return {'status': 'unresolved_tangency', 'area': None, 'free': None, 'gap': 0., 'radius': 1., 'volume_residual': 0.}
    if d > 2.:
        return {'status': 'gap', 'area': 0., 'free': 4*math.pi, 'gap': d-2., 'radius': 1., 'volume_residual': 0.}
    z = d/2
    lo, hi = 1., 2**(1/3)
    for _ in range(100):
        r = (lo+hi)/2
        if 2*r**3+3*z*r**2-z**3 < 4.:
            lo = r
        else:
            hi = r
    r = (lo+hi)/2
    return {'status': 'contact', 'area': math.pi*(r*r-z*z),
            'free': 2*math.pi*r*(r+z), 'gap': 0., 'radius': r,
            'volume_residual': abs((math.pi/3)*(2*r**3+3*z*r*r-z**3)-VOLUME)}


def iter_candidates(x, faces, chunk_size=32):
    """Yield conservative AABB candidates from bounded tree-query batches.

    A coordinate-scale roundoff allowance only enlarges the broad phase;
    exact endpoint AABB comparisons and the exact predicate reject extras.
    """
    p = x[faces]
    low, high = p.min(axis=1), p.max(axis=1)
    mid = low + (high-low)/2
    radius = np.max(np.maximum(mid-low, high-mid))
    padding = 64*np.finfo(float).eps*max(1., float(np.max(abs(x))))
    tree = cKDTree(mid)
    for start in range(0, len(faces), chunk_size):
        neighbors = tree.query_ball_point(mid[start:start+chunk_size], 2*radius+padding, p=np.inf)
        batches = []
        for off, near in enumerate(neighbors):
            i = start+off
            b = np.asarray(near, dtype=int)
            b = b[b > i]
            if len(b):
                keep = np.all(high[i] >= low[b], axis=1) & np.all(high[b] >= low[i], axis=1)
                b = b[keep]
                if len(b):
                    batches.append(np.column_stack((np.full(len(b), i, dtype=int), b)))
        if batches:
            yield np.concatenate(batches)


def candidates(x, faces):
    """Collect candidate batches; intended only for small test fixtures."""
    batches = list(iter_candidates(x, faces))
    return np.concatenate(batches) if batches else np.empty((0,2), dtype=int)


def orientation(face):
    a, b, c = (int(v) for v in face)
    return min((a,b,c), (b,c,a), (c,a,b))


def inspect_mesh(vertices, cells, interfaces, expected_d):
    """Rebuild one snapshot; raise on malformed or inconsistent geometry."""
    x = np.asarray(vertices)
    if x.ndim != 2 or x.shape[1] != 3 or x.dtype.kind != 'f' or not np.all(np.isfinite(x)):
        raise ValueError('invalid coordinates')
    if len(cells) != 4:
        raise ValueError('four cell shells required')
    owners, volumes, free_areas = defaultdict(list), [], []
    for owner, raw in enumerate(cells):
        f = np.asarray(raw)
        if (f.ndim != 2 or f.shape[1] != 3 or f.dtype.kind not in 'iu' or not len(f)
                or np.any(f < 0) or np.any(f >= len(x)) or np.any(np.diff(np.sort(f, axis=1), axis=1) == 0)):
            raise ValueError(f'invalid cell {owner} faces')
        edges, seen = Counter(), set()
        for face in f:
            a,b,c = (int(z) for z in face)
            edges.update(((a,b),(b,c),(c,a)))
            key = tuple(sorted((a,b,c)))
            if key in seen:
                raise ValueError('duplicate cell face')
            seen.add(key)
            owners[key].append((owner, tuple(face)))
        if any(n != 1 or edges[(b,a)] != 1 for (a,b), n in list(edges.items())):
            raise ValueError(f'cell {owner} is not an oriented closed edge manifold')
        p = x[f]
        cross = np.cross(p[:,1]-p[:,0], p[:,2]-p[:,0])
        if np.any(np.linalg.norm(cross, axis=1) <= 0):
            raise ValueError('degenerate triangle')
        origin = np.mean(x[np.unique(f)], axis=0)
        p = p-origin
        v = float(np.einsum('ij,ij->i', p[:,0], np.cross(p[:,1],p[:,2])).sum()/6)
        if not math.isfinite(v) or v <= 0:
            raise ValueError('nonpositive signed volume')
        volumes.append(v)
    expected = {(2,3), (0,1)} if expected_d < 2 else {(2,3)}
    if expected_d == 2:
        raise ValueError('tangency is unresolved')
    if set(interfaces) != expected:
        raise ValueError('interface owner set disagrees with prescribed separation')
    declared, area = {}, {}
    for pair, f in interfaces.items():
        f = np.asarray(f)
        if f.ndim != 2 or f.shape[1] != 3 or f.dtype.kind not in 'iu' or not len(f):
            raise ValueError('invalid interface face array')
        a = 0.
        for face in f:
            key = tuple(sorted(int(z) for z in face))
            if key in declared:
                raise ValueError('duplicate declared face')
            declared[key] = pair
            entries = owners.get(key, [])
            if len(entries) != 2 or tuple(e[0] for e in entries) != pair:
                raise ValueError('interface ownership mismatch')
            left, right = entries[0][1], entries[1][1]
            if orientation((left[0], left[2], left[1])) != orientation(right):
                raise ValueError('shared faces have same orientation')
            p = x[face]
            a += float(np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2)
        area[pair] = a
    for key, entries in owners.items():
        if len(entries) not in (1,2) or (len(entries) == 2 and declared.get(key) != tuple(e[0] for e in entries)):
            raise ValueError('undeclared, unowned or multiply owned face')
    radii = [reference(expected_d)['radius']]*2+[reference(1.8)['radius']]*2
    sphere_residual = 0.
    for owner, f in enumerate(cells):
        free = [face for face in f if len(owners[tuple(sorted(int(z) for z in face))]) == 1]
        p = x[np.asarray(free, dtype=int)]
        free_areas.append(float(np.linalg.norm(np.cross(p[:,1]-p[:,0], p[:,2]-p[:,0]), axis=1).sum()/2))
        center = np.array([(-1 if owner % 2 == 0 else 1) * (expected_d if owner < 2 else 1.8)/2,
                           0. if owner < 2 else 8., 0.])
        radial = np.linalg.norm(x[np.unique(np.asarray(free))] - center, axis=1)
        sphere_residual = max(sphere_residual, float(np.max(abs(radial-radii[owner]))))
    if sphere_residual > 2e-12:
        raise ValueError('saved free vertices disagree with independent sphere radii')
    signed_gap = None
    if expected_d > 2:
        if set(np.asarray(cells[0]).ravel()) & set(np.asarray(cells[1]).ravel()):
            raise ValueError('gap cells have shared vertices')
        xmin1 = float(np.min(x[np.unique(cells[1]), 0]))
        xmax0 = float(np.max(x[np.unique(cells[0]), 0]))
        signed_gap = xmin1-xmax0
        if signed_gap <= 0 or abs(signed_gap-(expected_d-2)) > 2e-12:
            raise ValueError('sampled gap differs from analytic positive gap')
    physical = np.asarray([v[0][1] for v in owners.values()], dtype=int)
    intersector = ExactTriangleIntersector(x, physical)
    collisions, candidate_count = [], 0
    for pairs in iter_candidates(x, physical):
        candidate_count += len(pairs)
        collisions.extend(intersector.nonlocal_pairs(pairs))
    if collisions:
        raise ValueError(f'nonlocal sampled collisions: {len(collisions)}')
    return {'volumes': volumes, 'free_areas': free_areas,
            'interface_areas': {str(k): v for k,v in area.items()},
            'physical_face_count': len(physical), 'candidates': candidate_count, 'collisions': len(collisions),
            'signed_gap': signed_gap, 'maximum_free_vertex_radius_residual': sphere_residual}


def compare_snapshot(path, entry, n, t):
    before = sha(path)
    if before != entry['sha256']:
        raise ValueError(f'hash mismatch: {path.name}')
    d = 2.-.2*math.cos(2*math.pi*t)
    if abs(entry['time']-t) > 1e-15 or abs(entry['separation']-d) > 1e-15:
        raise ValueError('saved sample time or separation mismatch')
    ref, control = reference(d), reference(1.8)
    if max(ref['volume_residual'], control['volume_residual']) > 1e-12:
        raise ValueError('analytic cap-volume residual exceeds tolerance')
    if entry['status'] != ref['status'] or abs(entry['gap']-ref['gap']) > 2e-12:
        raise ValueError('reported contact state or gap mismatch')
    with np.load(path, allow_pickle=False) as z:
        keys = set(z.files)
        interfaces = {(0,1): z['interface_0_1']} if d < 2 else {}
        interfaces[(2,3)] = z['interface_2_3']
        if keys != {'vertices', *(f'cell_faces_{i}' for i in range(4)), *(f'interface_{a}_{b}' for a,b in interfaces)}:
            raise ValueError('snapshot array coverage mismatch')
        actual = inspect_mesh(z['vertices'], [z[f'cell_faces_{i}'] for i in range(4)], interfaces, d)
    if sha(path) != before:
        raise ValueError('snapshot changed during audit')
    expected_area_errors = [abs(actual['interface_areas'].get(str((0,1)),0.)-ref['area']),
                            abs(actual['interface_areas'][str((2,3))]-control['area'])]
    polygon_factor = (2*n)*math.sin(math.pi/n)/(2*math.pi)
    polygon_discrepancies = [abs(actual['interface_areas'].get(str((0,1)),0.)-polygon_factor*ref['area']),
                             abs(actual['interface_areas'][str((2,3))]-polygon_factor*control['area'])]
    if max(polygon_discrepancies) > 2e-12:
        raise ValueError('saved interface area disagrees with transport polygon formula')
    expected_free_errors = [abs(actual['free_areas'][i]-(ref['free'] if i < 2 else control['free'])) for i in range(4)]
    expected_volume_errors = [abs(v/VOLUME-1.) for v in actual['volumes']]
    for key, value in [('area_errors', expected_area_errors), ('free_errors', expected_free_errors),
                       ('volume_errors', expected_volume_errors)]:
        if not np.allclose(entry[key], value, rtol=0, atol=2e-12):
            raise ValueError(f'reported {key} mismatches independent computation')
    if (not entry['audit']['passed'] or not entry['expected_topology'] or not entry['gap_ownership_pass']
            or not entry['status_pass'] or entry['audit']['collision_count'] != actual['collisions']):
        raise ValueError('reported geometry check mismatch')
    for key in ('volumes', 'free_areas'):
        if not np.allclose(entry['audit'][key], actual[key], rtol=0, atol=2e-12):
            raise ValueError(f'reported {key} mismatch')
    for pair, value in actual['interface_areas'].items():
        if abs(entry['audit']['interface_areas'][pair]-value) > 2e-12:
            raise ValueError('reported interface area mismatch')
    return {'n': n, 'time': t, 'status': ref['status'], 'sha256': before,
            'candidates': actual['candidates'], 'collisions': actual['collisions'],
            'volume_error_max': max(expected_volume_errors), 'area_error_max': max(expected_area_errors),
            'free_error_max': max(expected_free_errors), 'signed_gap': actual['signed_gap'],
            'cap_volume_residual_max': max(ref['volume_residual'], control['volume_residual']),
            'free_vertex_radius_residual_max': actual['maximum_free_vertex_radius_residual'],
            'polygon_area_discrepancy_max': max(polygon_discrepancies)}


def review(root, workers=3):
    root = Path(root)
    result_path, manifest_path = root/'result.json', root/'manifest.json'
    result_sha, manifest_sha = sha(result_path), sha(manifest_path)
    result, manifest = json.loads(result_path.read_text()), json.loads(manifest_path.read_text())
    if result['version'] != 'curved-contact-manufactured-v1' or result['mesh_observation_count'] != 33:
        raise ValueError('incomplete or unexpected producer result')
    if tuple(manifest['mesh_times']) != TIMES or set(result['geometry']) != set(map(str,MESHES)):
        raise ValueError('registered sample coverage mismatch')
    if not result['pins_unchanged'] or result['errors']:
        raise ValueError('producer reports changed pins or errors')
    for source, digest in manifest['files_sha256'].items():
        if sha(source) != digest:
            raise ValueError(f'source pin mismatch: {source}')
    tasks = []
    for n in MESHES:
        entries = result['geometry'][str(n)]['entries']
        if len(entries) != len(TIMES):
            raise ValueError('missing mesh observations')
        for i, (t, entry) in enumerate(zip(TIMES,entries)):
            expected_name = f'mesh_n{n}_sample{i:02}.npz'
            if entry['snapshot'] != expected_name:
                raise ValueError('snapshot name or order mismatch')
            tasks.append((root/expected_name, entry, n, t))
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows = list(pool.map(_compare_task, tasks))
    if sha(result_path) != result_sha or sha(manifest_path) != manifest_sha:
        raise ValueError('result or manifest changed during review')
    for source, digest in manifest['files_sha256'].items():
        if sha(source) != digest:
            raise ValueError(f'source changed during review: {source}')
    gap_values = [row['signed_gap'] for row in rows if row['status'] == 'gap']
    expected_gap_count = sum(2.-.2*math.cos(2*math.pi*t) > 2 for t in TIMES)*len(MESHES)
    if len(gap_values) != expected_gap_count:
        raise ValueError('positive gap coverage mismatch')
    artifacts = {str(p.relative_to(root)): sha(p) for p in sorted(root.rglob('*')) if p.is_file()}
    return {'passed': True, 'result_sha256': result_sha, 'manifest_sha256': manifest_sha,
            'sample_count': len(rows), 'results': rows, 'pins_checked': len(manifest['files_sha256']),
            'positive_gap_count': len(gap_values), 'signed_gap_min': min(gap_values), 'signed_gap_max': max(gap_values),
            'post_result_artifact_sha256': artifacts,
            'tangency': 'not sampled; reference classifies exact d=2 as unresolved',
            'scope': 'prescribed discrete snapshots; same exact narrow predicate as producer, different broad phase; no continuous-time or physical mechanics guarantee'}


def _compare_task(args):
    return compare_snapshot(*args)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', required=True)
    p.add_argument('--output', required=True)
    p.add_argument('--workers', type=int, default=3)
    args = p.parse_args()
    out = review(args.root, args.workers)
    out['reviewer_sha256'] = sha(__file__)
    with open(args.output, 'x') as f:
        json.dump(out, f, indent=2, sort_keys=True, allow_nan=False)
        f.write('\n')
    print(f"reviewed {out['sample_count']} snapshots; passed={out['passed']}")


if __name__ == '__main__':
    main()
