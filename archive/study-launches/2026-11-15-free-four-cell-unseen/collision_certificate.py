"""Certify flagged sampled triangle pairs using exact stored-float coordinates.

This post-result diagnostic does not amend either collision reader or the panel
verdict. Parallel planes and incomplete legacy example lists are unresolved.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

CASES = tuple(f'n{n}_{clock}' for n in (6, 9, 12) for clock in ('base', 'refined'))
SOURCE = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-full-clock-refinement-v1/source')


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def certificate(vertices, face_a, face_b):
    """Determine the exact intersection of two nonparallel closed triangles.

    Only intersection at common vertex/edge IDs counts as legal adjacency.
    All calculations after converting the six stored floats use integers or
    exact fractions. No geometric tolerance is used.
    """
    ids = list(face_a) + list(face_b)
    coords = [[float(x).as_integer_ratio() for x in vertices[i]] for i in ids]
    scale = max(den for row in coords for _, den in row)
    pts = [tuple(num * (scale // den) for num, den in row) for row in coords]
    a, b = pts[:3], pts[3:]
    na, nb = cross(sub(a[1], a[0]), sub(a[2], a[0])), cross(sub(b[1], b[0]), sub(b[2], b[0]))
    if not any(na) or not any(nb):
        return {'classification': 'unresolved_degenerate'}
    direction = cross(na, nb)
    if not any(direction):
        return {'classification': 'unresolved_parallel_or_coplanar'}
    axis = max(range(3), key=lambda i: abs(direction[i]))

    def cut(tri, origin, normal):
        distances = [dot(sub(p, origin), normal) for p in tri]
        values = [Fraction(p[axis]) for p, d in zip(tri, distances) if d == 0]
        for i, j in ((0, 1), (1, 2), (2, 0)):
            di, dj = distances[i], distances[j]
            if di * dj < 0:
                values.append(Fraction(di*tri[j][axis] - dj*tri[i][axis], di-dj))
        return (min(values), max(values)) if values else None

    ia, ib = cut(a, b[0], nb), cut(b, a[0], na)
    if ia is None or ib is None:
        return {'classification': 'disjoint', 'axis': axis}
    low, high = max(ia[0], ib[0]), min(ia[1], ib[1])
    if low > high:
        return {'classification': 'disjoint', 'axis': axis}
    shared = sorted(set(int(i) for i in face_a) & set(int(i) for i in face_b))
    if len(shared) >= 3:
        classification = 'unresolved_duplicate_faces'
    elif len(shared) == 1:
        p = Fraction(float(vertices[shared[0]][axis]).as_integer_ratio()[0] *
                     (scale // float(vertices[shared[0]][axis]).as_integer_ratio()[1]))
        classification = 'legal_shared_vertex' if low == high == p else 'nonlocal_intersection'
    elif len(shared) == 2:
        edge = []
        for i in shared:
            num, den = float(vertices[i][axis]).as_integer_ratio()
            edge.append(Fraction(num * (scale // den)))
        classification = 'legal_shared_edge' if min(edge) <= low <= high <= max(edge) else 'nonlocal_intersection'
    else:
        classification = 'nonlocal_intersection'
    width = (high-low) / scale
    return {'classification': classification, 'axis': axis, 'shared_vertices': shared,
            'intersection_width': {'numerator': str(width.numerator), 'denominator': str(width.denominator),
                                   'float': float(width)}}


def run(root, audit, output):
    root, audit, output = Path(root), Path(audit), Path(output)
    receipt_path = audit/'receipt.json'
    receipt = json.loads(receipt_path.read_text())
    if not receipt['completed_all_six'] or not receipt['pins_unchanged'] or receipt['errors']:
        raise ValueError('literal audit incomplete or changed inputs')
    records = {r['case']: r for r in receipt['results']}
    if set(records) != set(CASES) or len(receipt['results']) != len(CASES):
        raise ValueError('unexpected audit cases')
    pinned = json.loads((audit/'pins_before.json').read_text())
    reader_path = SOURCE/'free_complex_independent_reader.py'
    if sha(reader_path) != pinned[str(reader_path)]:
        raise ValueError('reader source does not match audited pin')
    spec = importlib.util.spec_from_file_location('_collision_certificate_reader', reader_path)
    reader = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = reader
    spec.loader.exec_module(reader)
    import embryo.vertex_intersection as producer_comparator
    inputs = {str(receipt_path): sha(receipt_path), str(reader_path): sha(reader_path),
              str(Path(producer_comparator.__file__).resolve()): sha(producer_comparator.__file__)}
    registration_path = root/'registration.json'
    inputs[str(registration_path)] = sha(registration_path)
    registered = json.loads(registration_path.read_text())
    if inputs[str(Path(producer_comparator.__file__).resolve())] != registered['sources']['embryo/vertex_intersection.py']:
        raise ValueError('project comparison predicate differs from registered producer source')
    reports = []
    for case in CASES:
        report_path, raw_path = audit/f'{case}.json', root/'cases'/f'{case}.npz'
        inputs[str(report_path)], inputs[str(raw_path)] = sha(report_path), sha(raw_path)
        if inputs[str(report_path)] != records[case]['sha256'] or inputs[str(raw_path)] != pinned[str(raw_path)]:
            raise ValueError('case input hash mismatch: '+case)
        data = json.loads(report_path.read_text())
        frames = data['original']['audit']['frames']
        if len(frames) != 721 or [f['frame'] for f in frames] != list(range(721)):
            raise ValueError('unexpected saved-frame coverage: '+case)
        length = data['original']['audit']['reference_length']
        found = []
        with np.load(raw_path, allow_pickle=False) as z:
            faces = reader.topology([z[f'cell_faces_{i}'] for i in range(4)])['physical']
            for frame in frames:
                emb = frame['embeddedness']
                count, pairs = emb['nonlocal_intersections'], emb['examples']
                if not count:
                    if pairs:
                        raise ValueError('examples without flagged intersections')
                    continue
                if len(pairs) != count:
                    found.append({'frame': frame['frame'], 'classification': 'unresolved_truncated_examples',
                                  'reported_count': count, 'available_count': len(pairs)})
                    continue
                vertices = z['vertices'][frame['frame']]
                project = producer_comparator.ExactTriangleIntersector(vertices, faces)
                for i, j in pairs:
                    aa, bb = faces[i], faces[j]
                    legacy = bool(reader.COLLISION.triangles_cross(vertices, aa, bb,
                                  tol=1e-10*length, area_tol=1e-10*length**2))
                    result = certificate(vertices, aa, bb)
                    found.append({'frame': frame['frame'], 'time': frame['time'], 'pair': [i, j],
                                  'faces': [list(map(int, aa)), list(map(int, bb))],
                                  'legacy_reproduced': legacy, 'producer_exact_intersects': bool(project.intersects(i, j)),
                                  **result})
        reports.append({'case': case, 'saved_frames': len(frames), 'flagged': found})
    changed = [p for p, expected in inputs.items() if sha(p) != expected]
    if changed:
        raise ValueError('input changed during certificate: '+str(changed))
    flags = [x for case in reports for x in case['flagged']]
    unresolved = [x for x in flags if x['classification'].startswith('unresolved') or not x.get('legacy_reproduced', False)]
    value = {'post_result': True, 'cases': reports, 'flag_count_or_truncated_frames': len(flags),
             'unresolved_count': len(unresolved), 'all_flagged_examples_accounted_for': not unresolved,
             'inputs_sha256': inputs, 'source_sha256': sha(__file__),
             'limitations': ['Applies to stored IEEE coordinates at flagged sampled frames only.',
                             'Near-coplanar geometry can change under small coordinate perturbations.',
                             'Parallel and degenerate pairs and truncated example lists are unresolved.',
                             'This does not replace either original reader or the frozen panel decision.']}
    with output.open('x') as f:
        json.dump(value, f, indent=2, allow_nan=False); f.write('\n')
    print(json.dumps({'output': str(output), 'sha256': sha(output), 'flag_count': len(flags),
                      'unresolved_count': len(unresolved)}, indent=2))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--root', required=True); p.add_argument('--audit', required=True); p.add_argument('--output', required=True)
    a = p.parse_args(); run(a.root, a.audit, a.output)
