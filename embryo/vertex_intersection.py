"""Exact nonlocal intersections of triangulated cell surfaces.

Coordinates are interpreted as their stored IEEE floating-point values. Exact
integer arithmetic decides orientations and coplanarity; rational intervals
resolve nonparallel plane cuts. A shared vertex or edge is legal only when the
entire intersection lies in that shared simplex. Positive gaps remain gaps,
including gaps smaller than a numerical broad-phase tolerance.

``ExactTriangleIntersector`` caches one immutable geometric snapshot for BVH
narrow-phase queries. It does not perform broad-phase search, move vertices,
change topology, or grant a full-trajectory embeddedness certificate.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from typing import Iterable

import numpy as np


class TriangleIntersectionError(ValueError):
    """Invalid/nonfinite geometry or an exactly degenerate triangle; fail closed."""


def _vertices(vertices):
    values = np.asarray(vertices)
    if (values.ndim != 2 or values.shape[1] != 3 or values.dtype.kind != 'f'
            or values.dtype.itemsize > 8 or not np.all(np.isfinite(values))):
        raise TriangleIntersectionError('Require finite IEEE float16/32/64 Nx3 coordinates')
    return values


def _faces(faces, n_vertices):
    values = np.asarray(faces)
    if (values.ndim != 2 or values.shape[1] != 3 or values.dtype.kind not in 'iu'
            or not len(values) or np.any(values < 0) or np.any(values >= n_vertices)):
        raise TriangleIntersectionError('Require nonempty in-range integer Mx3 triangle indices')
    if np.any(np.sort(values, axis=1)[:, 1:] == np.sort(values, axis=1)[:, :-1]):
        raise TriangleIntersectionError('A triangle needs three distinct vertex IDs')
    return values.astype(np.intp, copy=True)


def _sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def _dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _integer_coordinates(vertices, identifiers):
    """Embed finite dyadic coordinates in a common exact integer lattice."""
    ratios = {int(i): tuple(float(value).as_integer_ratio() for value in vertices[i])
              for i in identifiers}
    exponent = max(denominator.bit_length()-1
                   for point in ratios.values() for _, denominator in point)
    return {i: tuple(numerator << (exponent-(denominator.bit_length()-1))
                     for numerator, denominator in point)
            for i, point in ratios.items()}


@dataclass(frozen=True)
class _Triangle:
    ids: tuple[int, int, int]
    points: tuple
    normal: tuple
    lower: tuple
    upper: tuple


def _triangle(ids, points):
    ids = tuple(map(int, ids))
    p = tuple(points[i] for i in ids)
    normal = _cross(_sub(p[1], p[0]), _sub(p[2], p[0]))
    if normal == (0, 0, 0):
        raise TriangleIntersectionError('Exactly degenerate triangle: '+str(ids))
    return _Triangle(ids, p, normal,
                     tuple(min(v[k] for v in p) for k in range(3)),
                     tuple(max(v[k] for v in p) for k in range(3)))


def _strict_same_side(values):
    return all(v > 0 for v in values) or all(v < 0 for v in values)


def _cut_interval(points, distances, axis):
    values = [Fraction(p[axis]) for p, d in zip(points, distances) if d == 0]
    for i in range(3):
        j = (i+1) % 3
        if distances[i]*distances[j] < 0:
            values.append(Fraction(distances[i]*points[j][axis]-distances[j]*points[i][axis],
                                   distances[i]-distances[j]))
    if not values:
        return None
    return min(values), max(values)


def _orient2(a, b, p):
    return (b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])


def _coplanar_nonlocal(a, b, shared):
    drop = max(range(3), key=lambda k: abs(a.normal[k]))
    keep = [k for k in range(3) if k != drop]
    p = [tuple(v[k] for k in keep) for v in a.points]
    q = [tuple(v[k] for k in keep) for v in b.points]
    shared_points = [p[a.ids.index(i)] for i in shared]
    if len(shared) == 2:
        first, second = shared_points
        third_p = p[next(i for i, identifier in enumerate(a.ids) if identifier not in shared)]
        third_q = q[next(i for i, identifier in enumerate(b.ids) if identifier not in shared)]
        # Opposite sides meet only on the exact common edge. Same-side
        # nondegenerate triangles overlap in area near its interior.
        return _orient2(first, second, third_p)*_orient2(first, second, third_q) > 0
    touching_axis = None
    for triangle in (p, q):
        for i in range(3):
            edge = _sub(triangle[(i+1) % 3], triangle[i])
            axis = (-edge[1], edge[0])
            ip, iq = [_dot(v, axis) for v in p], [_dot(v, axis) for v in q]
            low, high = max(min(ip), min(iq)), min(max(ip), max(iq))
            if low > high:
                return False
            if low == high:
                touching_axis = (axis, low, ip, iq)
    if touching_axis is None:
        # All separating-axis intervals overlap strictly: the interiors of
        # these nondegenerate convex triangles overlap in positive area.
        return True
    axis, boundary, ip, iq = touching_axis
    coordinate = 0 if axis[1] != 0 else 1  # Nonzero tangent component.
    face_p = [v[coordinate] for v, t in zip(p, ip) if t == boundary]
    face_q = [v[coordinate] for v, t in zip(q, iq) if t == boundary]
    low, high = max(min(face_p), min(face_q)), min(max(face_p), max(face_q))
    if low > high:
        return False
    if len(shared) == 1 and low == high == shared_points[0][coordinate]:
        return False
    return True  # Distinct-ID point/edge contact is also nonlocal.


def _nonlocal(a, b, stats=None):
    def count(name):
        if stats is not None:
            stats[name] = stats.get(name, 0)+1
    count('exact_pair_queries')
    if any(a.upper[k] < b.lower[k] or b.upper[k] < a.lower[k] for k in range(3)):
        count('exact_aabb_separations')
        return False
    shared = tuple(sorted(set(a.ids).intersection(b.ids)))
    if len(shared) == 3:
        count('duplicate_triangles')
        return True
    direction = _cross(a.normal, b.normal)
    if direction == (0, 0, 0):
        if _dot(a.normal, _sub(b.points[0], a.points[0])) != 0:
            count('parallel_plane_separations')
            return False
        count('coplanar_queries')
        return _coplanar_nonlocal(a, b, shared)
    if len(shared) == 2:
        count('exact_shared_edge_only')
        return False
    dp = [_dot(b.normal, _sub(p, b.points[0])) for p in a.points]
    if _strict_same_side(dp):
        count('exact_plane_separations')
        return False
    if len(shared) == 1 and _strict_same_side([d for i, d in zip(a.ids, dp) if i not in shared]):
        count('exact_shared_vertex_only')
        return False
    dq = [_dot(a.normal, _sub(q, a.points[0])) for q in b.points]
    if _strict_same_side(dq):
        count('exact_plane_separations')
        return False
    if len(shared) == 1 and _strict_same_side([d for i, d in zip(b.ids, dq) if i not in shared]):
        count('exact_shared_vertex_only')
        return False
    count('rational_interval_queries')
    axis = max(range(3), key=lambda k: abs(direction[k]))
    first, second = _cut_interval(a.points, dp, axis), _cut_interval(b.points, dq, axis)
    if first is None or second is None:
        return False
    low, high = max(first[0], second[0]), min(first[1], second[1])
    if low > high:
        return False
    if len(shared) == 1:
        shared_coordinate = a.points[a.ids.index(shared[0])][axis]
        if low == high == shared_coordinate:
            return False
    return True


def triangles_cross(vertices, face_a, face_b):
    """Return exact intersection outside the actual shared vertex/edge.

    Input coordinates must be finite IEEE floating arrays; topology must use
    three distinct in-range integer IDs per face. Invalid or exactly degenerate
    geometry raises ``TriangleIntersectionError`` instead of returning clear.
    No clearance tolerance is applied to positive gaps or to genuine contacts.
    """
    x = _vertices(vertices)
    faces = _faces(np.asarray([face_a, face_b]), len(x))
    points = _integer_coordinates(x, np.unique(faces))
    return _nonlocal(_triangle(faces[0], points), _triangle(faces[1], points))


class ExactTriangleIntersector:
    """Immutable per-frame geometry cache for a BVH's candidate triangle pairs.

    Every supplied face is validated for exact degeneracy at construction.
    Candidate pairs use face-array indices; a self pair is invalid. Broad-phase
    AABB tolerances may retain extra candidates, but never alter this predicate.
    """

    def __init__(self, vertices, faces):
        self.vertices = np.asarray(_vertices(vertices), dtype=np.float64).copy()
        self.faces = _faces(faces, len(self.vertices))
        self.vertices.setflags(write=False)
        self.faces.setflags(write=False)
        points = _integer_coordinates(self.vertices, np.unique(self.faces))
        self._triangles = tuple(_triangle(face, points) for face in self.faces)
        self._lower = np.asarray([self.vertices[face].min(axis=0) for face in self.faces])
        self._upper = np.asarray([self.vertices[face].max(axis=0) for face in self.faces])
        self._stats = {}

    @property
    def statistics(self):
        return dict(self._stats)

    def intersects(self, face_a, face_b):
        """Classify one pair of distinct face-array indices."""
        if (isinstance(face_a, (bool, np.bool_)) or isinstance(face_b, (bool, np.bool_))
                or not isinstance(face_a, (int, np.integer)) or not isinstance(face_b, (int, np.integer))
                or not 0 <= face_a < len(self.faces) or not 0 <= face_b < len(self.faces)
                or face_a == face_b):
            raise TriangleIntersectionError('Require distinct in-range integer face indices')
        return _nonlocal(self._triangles[int(face_a)], self._triangles[int(face_b)], self._stats)

    def nonlocal_pairs(self, pairs: Iterable):
        """Return nonlocal pairs in input order; this does not generate pairs."""
        array = np.asarray(pairs)
        if array.size == 0:
            if array.shape not in ((0,), (0, 2)):
                raise TriangleIntersectionError('Require an integer Kx2 candidate-pair array')
            return []
        if (array.ndim != 2 or array.shape[1] != 2 or array.dtype.kind not in 'iu'
                or np.any(array < 0) or np.any(array >= len(self.faces))
                or np.any(array[:, 0] == array[:, 1])):
            raise TriangleIntersectionError('Require distinct in-range integer Kx2 face pairs')
        # Comparisons of finite stored floating endpoints require no rounded
        # arithmetic. This vectorized broad rejection is exact, not heuristic.
        left, right = array[:, 0], array[:, 1]
        separated = (np.any(self._upper[left] < self._lower[right], axis=1)
                     | np.any(self._upper[right] < self._lower[left], axis=1))
        self._stats['candidate_pairs'] = self._stats.get('candidate_pairs', 0)+len(array)
        self._stats['floating_endpoint_aabb_separations'] = self._stats.get('floating_endpoint_aabb_separations', 0)+int(separated.sum())
        return [(int(a), int(b)) for a, b in array[~separated]
                if _nonlocal(self._triangles[int(a)], self._triangles[int(b)], self._stats)]
