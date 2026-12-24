"""Zero-time mesh reparameterization for shared-vertex cell mechanics.

This module changes samples of existing triple polylines and shared-interface
interiors. It adds no elastic energy, physical force, time, or prescribed shape.
All vertex coordinates remain mechanical degrees of freedom on the next step.
Finite curved triangles are not invariant under reparameterization: their
energy, area and geometry changes are measured and bounded separately from
physical dissipation. Independent embedding checks remain the caller's audit.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import math
from numbers import Integral, Real

import numpy as np


@dataclass(frozen=True)
class TripleLinePolicy:
    """Prospective numerical bounds; none weakens a physical mesh guard."""

    quality_trigger: float = .20
    alpha: float = .25
    maximum_halvings: int = 8
    minimum_quality_improvement: float = 1e-6
    maximum_energy_jump_relative: float = 1e-6
    maximum_free_area_relative_change: float = 5e-4
    maximum_interface_area_relative_change: float = 5e-4
    maximum_incident_face_normal_displacement_scaled: float = 5e-4
    maximum_projection_displacement_scaled: float = 1e-4

    def __post_init__(self):
        for name in self.__dataclass_fields__:
            value = getattr(self, name)
            if name == 'maximum_halvings':
                if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral) or value < 0:
                    raise ValueError('maximum_halvings must be a nonnegative integer')
            elif isinstance(value, (bool, np.bool_)) or not isinstance(value, Real) or not math.isfinite(value) or value < 0:
                raise ValueError(name+' must be a finite nonnegative number')
        if not 0 < self.alpha <= 1:
            raise ValueError('alpha must lie in (0, 1]')
        if not 0 < self.quality_trigger <= 1:
            raise ValueError('quality_trigger must lie in (0, 1]')
        if self.minimum_quality_improvement <= 0:
            raise ValueError('minimum_quality_improvement must be strictly positive')


@dataclass(frozen=True)
class InterfaceMeshPolicy(TripleLinePolicy):
    """The same bounds for triple lines plus shared-interface interior samples."""


@dataclass
class MeshRedistribution:
    """Full raw/corrected mapping output, distinct from any physical step."""

    vertices: np.ndarray
    raw_vertices: np.ndarray
    record: dict
    applied: bool
    triggered: bool


class VertexMeshError(FloatingPointError):
    """No registered mapping passed; retain the unchanged mesh and attempts."""

    def __init__(self, message, record, vertices, raw_vertices):
        super().__init__(message)
        self.record = record
        self.vertices = np.asarray(vertices).copy()
        self.raw_vertices = np.asarray(raw_vertices).copy()


def _clean(value):
    if isinstance(value, dict):
        return {str(key): _clean(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_clean(item) for item in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    return value


def _cross(vertices, faces):
    triangles = vertices[faces]
    return np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])


def _lines(model, triple_lines, n_vertices):
    if triple_lines is None:
        triple_lines = model.observation_ids.get('triple_lines')
    if triple_lines is None:
        raise ValueError('Ordered triple polylines are required')
    values = list(triple_lines.values()) if hasattr(triple_lines, 'values') else list(triple_lines)
    if not values:
        raise ValueError('At least one triple polyline is required')
    lines = []
    for value in values:
        ids = np.asarray(value)
        if ids.ndim != 1 or ids.dtype.kind not in 'iu' or len(ids) < 2:
            raise ValueError('Each triple polyline needs at least two integer vertex IDs')
        if np.any(ids < 0) or np.any(ids >= n_vertices) or len(np.unique(ids)) != len(ids):
            raise ValueError('Triple polyline IDs must be distinct and in range')
        lines.append(ids.astype(np.intp, copy=True))
    interiors = np.concatenate([ids[1:-1] for ids in lines])
    endpoints = np.unique(np.concatenate([ids[[0, -1]] for ids in lines]))
    if len(interiors) == 0:
        raise ValueError('At least one triple polyline needs an interior sample')
    if len(np.unique(interiors)) != len(interiors) or np.intersect1d(interiors, endpoints).size:
        raise ValueError('Triple-line interiors must be disjoint and exclude all endpoints')
    # A physical triple-line edge belongs to the three interfaces between
    # exactly three cells. This rejects lists that merely visit nearby vertices.
    incidence = {}
    for pair, faces in model.interface_faces_by_pair.items():
        for face in faces:
            for a, b in zip(face, np.roll(face, -1)):
                incidence.setdefault(tuple(sorted((int(a), int(b)))), set()).add(tuple(pair))
    for ids in lines:
        for a, b in zip(ids[:-1], ids[1:]):
            pairs = incidence.get(tuple(sorted((int(a), int(b)))), set())
            owners = {owner for pair in pairs for owner in pair}
            if len(pairs) != 3 or len(owners) != 3:
                raise ValueError('Every triple-polyline segment must be a conforming three-interface edge')
    return lines, endpoints, interiors


def _arclength_targets(vertices, lines):
    targets = []
    for ids in lines:
        points = vertices[ids]
        segment_lengths = np.linalg.norm(np.diff(points, axis=0), axis=1)
        if not np.all(np.isfinite(segment_lengths)) or np.any(segment_lengths <= 0):
            raise ValueError('Triple-polyline segments must have positive finite length')
        arclength = np.r_[0., np.cumsum(segment_lengths)]
        if not np.all(np.isfinite(arclength)) or np.any(np.diff(arclength) <= 0):
            raise ValueError('Triple-polyline arclength cannot resolve its segments')
        equal = np.linspace(0., arclength[-1], len(ids))
        targets.append(np.column_stack([np.interp(equal, arclength, points[:, coordinate])
                                        for coordinate in range(3)]))
    return targets


def _interface_neighborhoods(model):
    """Derive interior samples from actual interface triangles, never a fit."""
    neighborhoods = []
    all_interiors = set()
    for pair, faces in sorted(model.interface_faces_by_pair.items()):
        faces = np.asarray(faces)
        edges = np.sort(np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]), axis=1)
        unique, counts = np.unique(edges, axis=0, return_counts=True)
        if np.any(counts > 2):
            raise ValueError('Shared-interface triangles must be edge-manifold')
        boundary = np.unique(unique[counts == 1])
        interior = np.setdiff1d(np.unique(faces), boundary)
        if all_interiors.intersection(map(int, interior)):
            raise ValueError('Distinct interfaces cannot share an interior sample')
        all_interiors.update(map(int, interior))
        samples = []
        for vertex in interior:
            incident = faces[np.any(faces == vertex, axis=1)]
            neighbors = np.setdiff1d(np.unique(incident), [vertex])
            if len(neighbors) < 3:
                raise ValueError('An interface-interior sample needs at least three neighbors')
            samples.append((int(vertex), neighbors, incident))
        neighborhoods.append((tuple(pair), interior, boundary, samples))
    return neighborhoods, np.asarray(sorted(all_interiors), dtype=np.intp)


def _closest_point_on_triangles(point, triangles):
    """Nearest actual facet point, using plane interiors and clamped edges."""
    triangles = np.asarray(triangles, dtype=np.float64)
    a, b, c = triangles[:, 0], triangles[:, 1], triangles[:, 2]
    ab, ac, ap = b-a, c-a, point-a
    aa = np.einsum('ij,ij->i', ab, ab)
    bb = np.einsum('ij,ij->i', ab, ac)
    cc = np.einsum('ij,ij->i', ac, ac)
    pa = np.einsum('ij,ij->i', ap, ab)
    pc = np.einsum('ij,ij->i', ap, ac)
    determinant = aa*cc-bb*bb
    if np.any(determinant <= 0) or not np.all(np.isfinite(determinant)):
        raise ValueError('Nearest-facet projection needs nondegenerate incident triangles')
    u = (cc*pa-bb*pc)/determinant
    v = (aa*pc-bb*pa)/determinant
    plane = a+u[:, None]*ab+v[:, None]*ac
    inside = (u >= 0) & (v >= 0) & (u+v <= 1)
    candidates = [plane]
    distances = [np.where(inside, np.sum((plane-point)**2, axis=1), np.inf)]
    for start, end in [(a, b), (b, c), (c, a)]:
        edge = end-start
        squared = np.einsum('ij,ij->i', edge, edge)
        parameter = np.clip(np.einsum('ij,ij->i', point-start, edge)/squared, 0., 1.)
        candidate = start+parameter[:, None]*edge
        candidates.append(candidate)
        distances.append(np.sum((candidate-point)**2, axis=1))
    all_candidates = np.concatenate(candidates)
    all_distances = np.concatenate(distances)
    if not np.any(np.isfinite(all_distances)):
        raise FloatingPointError('Nearest-facet projection returned no finite candidate')
    return all_candidates[int(np.argmin(all_distances))].copy()


def _redistribute_interface_interiors(original, stage_a, neighborhoods, alpha):
    """Simultaneous Jacobi relocation, projected onto OLD incident facets."""
    raw = stage_a.copy()
    for _, _, _, samples in neighborhoods:
        for vertex, neighbors, incident in samples:
            centroid = np.mean(stage_a[neighbors], axis=0)
            candidate = stage_a[vertex]+alpha*(centroid-stage_a[vertex])
            raw[vertex] = _closest_point_on_triangles(candidate, original[incident])
    return raw


def _readout(model, vertices):
    def area(faces):
        return float(np.linalg.norm(_cross(vertices, faces), axis=1).sum()/2)
    pairs = sorted(model.interface_faces_by_pair)
    result = dict(energy=float(model.energy_gradient(vertices)[0]),
                volumes=np.asarray(model.volumes_and_gradients(vertices)[0]),
                free_areas=np.asarray([area(faces) for faces in model.free_faces]),
                interface_areas=np.asarray([area(model.interface_faces_by_pair[pair]) for pair in pairs]))
    if not all(np.all(np.isfinite(value)) for value in result.values()):
        raise FloatingPointError('Mesh readouts must remain finite')
    return result


def _relative_change(after, before):
    difference = abs(after-before)
    if np.any((before == 0) & (difference != 0)):
        raise FloatingPointError('A zero-area patch changed area without a topology change')
    ratios = np.zeros_like(difference)
    np.divide(difference, abs(before), out=ratios, where=before != 0)
    return float(np.max(ratios)) if ratios.size else 0.


def _normal_changes(before, after, faces, old_cross, reference_length):
    lengths = np.linalg.norm(old_cross, axis=1)
    normals = old_cross/lengths[:, None]
    displacement = after-before
    normal = np.einsum('fij,fj->fi', displacement[faces], normals)
    new_cross = _cross(after, faces)
    new_lengths = np.linalg.norm(new_cross, axis=1)
    cosine = np.einsum('ij,ij->i', old_cross, new_cross)/(lengths*new_lengths)
    return dict(maximum_incident_face_normal_displacement_scaled=float(np.max(abs(normal))/reference_length),
                maximum_face_normal_angle=float(np.max(np.arccos(np.clip(cosine, -1., 1.)))),
                no_face_orientation_flip=bool(np.all(np.einsum('ij,ij->i', old_cross, new_cross) > 0)))


def redistribute_triple_lines(model, vertices, triple_lines=None, policy=None, energy_ceiling=None):
    """Apply one bounded representation map, or leave a healthy mesh unchanged.

    The raw map interpolates only interior samples along their current ordered
    piecewise-linear curves. It keeps all current line endpoints and off-line
    vertices exactly fixed. The existing volume-only Newton retraction may
    subsequently move any coordinate; its endpoint and normal shifts are saved.
    A triggered failure raises ``VertexMeshError`` without accepting a map.

    Input floating arrays are copied into the model's float64 arithmetic.
    Integer/complex/nonfinite arrays are rejected, never modified in place.
    This function calls neither ``step`` nor ``integrate`` and does not infer
    that a finite curved remapping preserves the exact original surface.
    """
    return _redistribute(model, vertices, triple_lines, policy, energy_ceiling, False)


def redistribute_interface_mesh(model, vertices, triple_lines=None, policy=None, energy_ceiling=None):
    """Redistribute triple lines and conforming shared-interface interiors.

    Stage A is the unchanged current-polyline map. Stage B forms each interface
    interior vertex's neighbor centroid from all Stage A coordinates, relaxes
    toward it using the same alpha, and projects onto that vertex's OLD incident
    interface triangles. All Stage B assignments are simultaneous. Interface
    boundaries and all free-patch samples are unchanged by Stage B. No fitted
    plane, curvature force, spring energy or free-surface redistribution is used.
    The unchanged four-volume retraction and all finite bounds then apply.
    """
    policy = InterfaceMeshPolicy() if policy is None else policy
    if not isinstance(policy, InterfaceMeshPolicy):
        raise TypeError('policy must be an InterfaceMeshPolicy')
    return _redistribute(model, vertices, triple_lines, policy, energy_ceiling, True)


def _redistribute(model, vertices, triple_lines, policy, energy_ceiling, interface_interiors):
    policy = TripleLinePolicy() if policy is None else policy
    if not isinstance(policy, TripleLinePolicy):
        raise TypeError('policy must be a TripleLinePolicy')
    if energy_ceiling is not None:
        if isinstance(energy_ceiling, (bool, np.bool_)) or not isinstance(energy_ceiling, Real) or not math.isfinite(energy_ceiling) or energy_ceiling <= 0:
            raise ValueError('energy_ceiling must be a positive finite number or None')
        energy_ceiling = float(energy_ceiling)
    value = np.asarray(vertices)
    if value.dtype.kind != 'f' or value.ndim != 2 or value.shape[1] != 3 or not np.all(np.isfinite(value)):
        raise ValueError('vertices must be a finite floating Nx3 array')
    x = np.asarray(value, dtype=np.float64).copy()
    if not np.all(np.isfinite(x)) or x.shape != model.initial_vertices.shape:
        raise ValueError('vertices must match the model with finite float64 coordinates')
    L = float(model.reference_length)
    if not math.isfinite(L) or L <= 0:
        raise ValueError('Model reference_length must be positive and finite')
    if policy.quality_trigger <= model.minimum_triangle_quality:
        raise ValueError('quality_trigger must exceed the unchanged physical quality guard')
    quality_before = model.quality(x)
    if not quality_before['passed']:
        raise ValueError('Mesh maintenance must start from a physically admissible mesh')
    volumes = np.asarray(model.volumes_and_gradients(x)[0])
    if np.max(abs(volumes-model.target_volumes)/model.target_volumes) > model.volume_tolerance:
        raise ValueError('Mesh maintenance must start on the existing volume constraints')
    record = dict(method='triple-line-arclength-volume-only-v1', physical_elapsed_time=0.,
                  physical_step_calls=0, force_law_changed=False, added_elastic_energy=False,
                  physical_dissipation_not_assigned=True, policy=asdict(policy),
                  energy_ceiling=energy_ceiling,
                  reference_length=L, vertex_count=len(x), cell_count=len(model.target_volumes),
                  quality_before=float(quality_before['minimum_triangle_quality']),
                  physical_quality_before=quality_before, triggered=False, applied=False,
                  attempts=[], embedding_checked=False, topology_changed=False,
                  surface_geometry_preservation='exact only in special planar cases; finite changes measured',
                  normal_indicator_scope='vertex displacement against old incident face normals; not a Hausdorff bound')
    if interface_interiors:
        record['method'] = 'triple-and-interface-interior-current-facet-v2'
    if quality_before['minimum_triangle_quality'] >= policy.quality_trigger:
        record['status'] = 'not_triggered'
        return MeshRedistribution(x.copy(), x.copy(), _clean(record), False, False)
    record['triggered'] = True
    lines, endpoints, interiors = _lines(model, triple_lines, len(x))
    targets = _arclength_targets(x, lines)
    neighborhoods, patch_interiors = _interface_neighborhoods(model) if interface_interiors else ([], np.empty(0, dtype=np.intp))
    movable_ids = np.union1d(interiors, patch_interiors) if interface_interiors else interiors
    if interface_interiors and np.intersect1d(interiors, patch_interiors).size:
        raise ValueError('Triple lines cannot be shared-interface interiors')
    before = _readout(model, x)
    if not math.isfinite(before['energy']) or before['energy'] <= 0:
        raise ValueError('Mesh energy must be positive and finite for relative remapping bounds')
    faces = np.asarray(model.physical_faces)
    old_cross = _cross(x, faces)
    record.update(triple_lines=[ids.tolist() for ids in lines], endpoint_ids=endpoints.tolist(),
                  interior_ids=interiors.tolist(), interface_pairs=[list(pair) for pair in sorted(model.interface_faces_by_pair)],
                  target_volumes=np.asarray(model.target_volumes).tolist(),
                  energy_before=before['energy'], volumes_before=before['volumes'].tolist(),
                  free_areas_before=before['free_areas'].tolist(), interface_areas_before=before['interface_areas'].tolist())
    if interface_interiors:
        record.update(interface_interior_ids=patch_interiors.tolist(), movable_ids=movable_ids.tolist(),
            interface_interior_patches=[dict(pair=list(pair), interior_ids=inside.tolist(), boundary_ids=boundary.tolist())
                                        for pair, inside, boundary, _ in neighborhoods],
            interface_interior_projection='Nearest point on OLD incident triangles; neighbor centroids from Stage A; simultaneous updates')
    last_raw = x.copy()
    for halvings in range(policy.maximum_halvings+1):
        alpha = float(policy.alpha/(2**halvings))
        raw = x.copy()
        for ids, target in zip(lines, targets):
            raw[ids[1:-1]] = x[ids[1:-1]]+alpha*(target[1:-1]-x[ids[1:-1]])
        if interface_interiors:
            raw = _redistribute_interface_interiors(x, raw, neighborhoods, alpha)
        last_raw = raw
        attempt = dict(alpha=alpha, halvings=halvings, accepted=False, operational_error=None)
        try:
            raw_quality = model.quality(raw)
            raw_orientation = _normal_changes(x, raw, faces, old_cross, L)
            attempt.update(quality_raw=float(raw_quality['minimum_triangle_quality']),
                           raw_quality_passed=bool(raw_quality['passed']),
                           raw_no_face_orientation_flip=raw_orientation['no_face_orientation_flip'])
            if not raw_quality['passed'] or not raw_orientation['no_face_orientation_flip']:
                attempt['reason'] = 'raw physical quality or face orientation'
                record['attempts'].append(_clean(attempt))
                continue
            mapped, projection = model.retract_volumes(raw)
            mapped = np.asarray(mapped, dtype=np.float64)
            if mapped.shape != x.shape or not np.all(np.isfinite(mapped)):
                raise FloatingPointError('Volume-only retraction returned invalid vertices')
            quality_after = model.quality(mapped)
            raw_readout = _readout(model, raw)
            after = _readout(model, mapped)
            normal = _normal_changes(x, mapped, faces, old_cross, L)
            metrics = dict(energy_jump=after['energy']-before['energy'],
                energy_jump_relative=abs(after['energy']-before['energy'])/before['energy'],
                maximum_free_area_relative_change=_relative_change(after['free_areas'], before['free_areas']),
                maximum_interface_area_relative_change=_relative_change(after['interface_areas'], before['interface_areas']),
                maximum_projection_displacement_scaled=float(np.max(np.linalg.norm(mapped-raw, axis=1))/L),
                maximum_endpoint_projection_displacement_scaled=float(np.max(np.linalg.norm(mapped[endpoints]-raw[endpoints], axis=1))/L),
                maximum_raw_vertex_displacement_scaled=float(np.max(np.linalg.norm(raw-x, axis=1))/L),
                maximum_vertex_displacement_scaled=float(np.max(np.linalg.norm(mapped-x, axis=1))/L),
                volume_relative=float(np.max(abs(after['volumes']-model.target_volumes)/model.target_volumes)),
                **normal)
            checks = dict(physical_quality=bool(quality_after['passed']),
                quality_improves=float(quality_after['minimum_triangle_quality'])-float(quality_before['minimum_triangle_quality']) >= policy.minimum_quality_improvement,
                raw_endpoints_fixed=bool(np.array_equal(raw[endpoints], x[endpoints])),
                raw_off_line_vertices_fixed=bool(np.array_equal(raw[np.setdiff1d(np.arange(len(x)), movable_ids)], x[np.setdiff1d(np.arange(len(x)), movable_ids)])),
                no_face_orientation_flip=normal['no_face_orientation_flip'],
                existing_volume_tolerance=metrics['volume_relative'] <= model.volume_tolerance,
                energy_ceiling=energy_ceiling is None or after['energy'] <= energy_ceiling,
                energy_jump=metrics['energy_jump_relative'] <= policy.maximum_energy_jump_relative,
                free_area=metrics['maximum_free_area_relative_change'] <= policy.maximum_free_area_relative_change,
                interface_area=metrics['maximum_interface_area_relative_change'] <= policy.maximum_interface_area_relative_change,
                normal_displacement=metrics['maximum_incident_face_normal_displacement_scaled'] <= policy.maximum_incident_face_normal_displacement_scaled,
                volume_projection_displacement=metrics['maximum_projection_displacement_scaled'] <= policy.maximum_projection_displacement_scaled)
            if interface_interiors:
                checks['raw_nonmovable_vertices_fixed'] = checks['raw_off_line_vertices_fixed']
            attempt.update(quality_after=float(quality_after['minimum_triangle_quality']), metrics=metrics,
                           checks=checks, projection=projection, accepted=bool(all(checks.values())))
            record['attempts'].append(_clean(attempt))
            if not attempt['accepted']:
                continue
            record.update(status='applied', applied=True, alpha=alpha, halvings=halvings,
                quality_raw=float(raw_quality['minimum_triangle_quality']),
                quality_after=float(quality_after['minimum_triangle_quality']),
                physical_quality_after=quality_after, energy_raw=raw_readout['energy'], energy_after=after['energy'],
                volumes_raw=raw_readout['volumes'], volumes_after=after['volumes'],
                free_areas_raw=raw_readout['free_areas'], free_areas_after=after['free_areas'],
                interface_areas_raw=raw_readout['interface_areas'], interface_areas_after=after['interface_areas'],
                raw_normal_changes=raw_orientation, projection=projection, checks=checks, **metrics)
            return MeshRedistribution(mapped.copy(), raw.copy(), _clean(record), True, True)
        except (FloatingPointError, ValueError, np.linalg.LinAlgError) as error:
            attempt['operational_error'] = type(error).__name__+': '+str(error)
            record['attempts'].append(_clean(attempt))
    record['status'] = 'failed'
    message = ('Interface mesh redistribution' if interface_interiors else 'Triple-line mesh redistribution')
    raise VertexMeshError(message+' exhausted its registered mapping budget',
                          _clean(record), x, last_raw)
