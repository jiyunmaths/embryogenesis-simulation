"""Saved-mesh checks for the manufactured curved-contact fixture.

Broad phase is loaded from the immutable previous free-four-cell review at
``BROADPHASE_PATH`` and checked against ``BROADPHASE_SHA256`` before use.
Its BVH supplies candidate pairs only; exact sampled-pair classification is
provided by ``embryo.vertex_intersection.ExactTriangleIntersector``.  Neither
test provides a continuous-time collision or clearance certificate.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import hashlib
import importlib.util
from pathlib import Path

import numpy as np

from .vertex_intersection import ExactTriangleIntersector

BROADPHASE_PATH = Path('/mnt/data4/Documents/Python/embryogenesis-simulation/output/benchmarks/free-four-cell-full-clock-refinement-v1/source/vertex_doublet_independent_equations.py')
BROADPHASE_SHA256 = 'a0b08de72059c08b7ea79856b1322a2733a631a2923cdf558be5a78e7b261e0b'


def _bvh_class():
    if hashlib.sha256(BROADPHASE_PATH.read_bytes()).hexdigest() != BROADPHASE_SHA256:
        raise RuntimeError('Archived BVH source does not match pinned SHA-256')
    spec = importlib.util.spec_from_file_location('_curved_contact_audit_bvh', BROADPHASE_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.TriangleBVH


def _cyclic(face):
    face = tuple(int(i) for i in face)
    return min(face, face[1:] + face[:1], face[2:] + face[:2])


def audit_mesh(fixture: dict) -> dict:
    """Audit material ownership, shells and sampled-frame embeddedness.

    Malformed or unresolved fixtures fail closed. Returns area and volume
    measurements independently of the fixture's own mesh readout.
    """
    result = dict(passed=False, errors=[], volumes=[], free_areas=[],
                  interface_areas={}, collision_count=None, collision_pairs=[],
                  broadphase_candidate_count=None, physical_face_count=0)
    errors = result['errors']
    if fixture.get('status') != 'resolved':
        errors.append('unresolved fixture has no auditable mesh')
        return result
    x = np.asarray(fixture.get('vertices'))
    cells = fixture.get('cell_faces')
    interfaces = fixture.get('interface_faces')
    if (x.ndim != 2 or x.shape[1] != 3 or x.dtype.kind != 'f'
            or not np.all(np.isfinite(x)) or not isinstance(cells, (list, tuple))
            or not cells or not isinstance(interfaces, dict)):
        errors.append('invalid vertices, cell faces or interfaces')
        return result
    owners = defaultdict(list)
    arrays = []
    for cell, original in enumerate(cells):
        faces = np.asarray(original)
        if (faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in 'iu'
                or not len(faces) or np.any(faces < 0) or np.any(faces >= len(x))
                or np.any(np.diff(np.sort(faces, axis=1), axis=1) == 0)):
            errors.append(f'cell {cell} has invalid face indices')
            return result
        arrays.append(faces)
        directed = Counter()
        keys = set()
        for face in faces:
            a, b, c = (int(v) for v in face)
            directed.update(((a, b), (b, c), (c, a)))
            key = tuple(sorted((a, b, c)))
            if key in keys:
                errors.append(f'cell {cell} duplicates face {key}')
            keys.add(key)
            owners[key].append((cell, _cyclic(face), tuple(int(i) for i in face)))
        if any(count != 1 or directed[(b, a)] != 1 for (a, b), count in list(directed.items())):
            errors.append(f'cell {cell} shell is not an oriented edge manifold')
        p = x[faces]
        twice = np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)
        if np.any(~np.isfinite(twice)) or np.any(twice <= 0):
            errors.append(f'cell {cell} has nonpositive triangle area')
        origin = np.mean(x[np.unique(faces)], axis=0)
        p = p - origin
        volume = float(np.einsum('ij,ij->i', p[:, 0], np.cross(p[:, 1], p[:, 2])).sum() / 6)
        result['volumes'].append(volume)
        if not np.isfinite(volume) or volume <= 0:
            errors.append(f'cell {cell} has nonpositive signed volume')

    declared = {}
    for pair, original in interfaces.items():
        if (not isinstance(pair, tuple) or len(pair) != 2 or
                not all(isinstance(v, (int, np.integer)) and not isinstance(v, (bool, np.bool_)) for v in pair)
                or not 0 <= pair[0] < pair[1] < len(cells)):
            errors.append('invalid interface owner pair')
            continue
        faces = np.asarray(original)
        if (faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in 'iu'
                or not len(faces) or np.any(faces < 0) or np.any(faces >= len(x))):
            errors.append(f'interface {pair} has invalid faces')
            continue
        area = 0.
        for face in faces:
            key = tuple(sorted(int(i) for i in face))
            if key in declared:
                errors.append(f'interface face {key} declared more than once')
            declared[key] = pair
            entries = owners.get(key, [])
            if len(entries) != 2 or tuple(e[0] for e in entries) != pair:
                errors.append(f'interface face {key} owner mismatch')
            elif _cyclic((entries[0][2][0], entries[0][2][2], entries[0][2][1])) != entries[1][1]:
                errors.append(f'interface face {key} does not oppose')
            p = x[face]
            area += float(np.linalg.norm(np.cross(p[1]-p[0], p[2]-p[0])) / 2)
        result['interface_areas'][pair] = area

    for key, entries in owners.items():
        if len(entries) > 2:
            errors.append(f'face {key} has more than two owners')
        elif len(entries) == 2 and declared.get(key) != (entries[0][0], entries[1][0]):
            errors.append(f'shared face {key} is not declared for its owners')
        elif len(entries) == 1 and key in declared:
            errors.append(f'free face {key} is declared shared')

    for faces in arrays:
        free = [face for face in faces if len(owners[tuple(sorted(int(i) for i in face))]) == 1]
        if free:
            p = x[np.asarray(free)]
            area = float(np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1).sum() / 2)
        else:
            area = 0.
        result['free_areas'].append(area)
    if errors:
        return result

    # One representative of each physical triangle, including each shared
    # triangle exactly once. Never use the BVH's approximate intersects method.
    physical = np.asarray([entry[0][2] for entry in owners.values()], dtype=int)
    result['physical_face_count'] = len(physical)
    bvh = _bvh_class()(x, physical)
    pairs = bvh.pairs(x, tol=0.)
    result['broadphase_candidate_count'] = len(pairs)
    bad = ExactTriangleIntersector(x, physical).nonlocal_pairs(pairs)
    result['collision_pairs'] = bad
    result['collision_count'] = len(bad)
    if bad:
        errors.append('sampled mesh has nonlocal triangle intersections')
    result['passed'] = not errors
    return result
