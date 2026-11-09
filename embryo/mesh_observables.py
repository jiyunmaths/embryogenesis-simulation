"""Sampling-independent line-integral observations of polygonal contact rims.

Wire centroid and covariance are exact integrals over straight 3D polygon
edges, not equal-weight vertex statistics. ``wire_axis_ratio`` is a covariance
shape statistic; it is not the exact semiaxis ratio of an ellipse.

Circle fitting observes the polygon projected into its least-squares wire
plane. Its geometric residual uses explicitly approximate Gauss-Legendre
arclength quadrature, not node weights. The radial extrema then include every
projected chord interior exactly. These observations neither change meshes nor
certify that a polygon is embedded or that a mechanical trajectory is accepted.
"""

from __future__ import annotations

from functools import lru_cache
import math

import numpy as np
from scipy.optimize import least_squares


def _index_array(values, width, name):
    values = np.asarray(values)
    if values.ndim != 2 or values.shape[1] != width or not np.issubdtype(values.dtype, np.integer):
        raise ValueError(f"{name} must be an integer Nx{width} array")
    if not len(values) or np.min(values) < 0:
        raise ValueError(f"{name} must contain nonnegative indices")
    if np.any(np.diff(np.sort(values, axis=1), axis=1) == 0):
        raise ValueError(f"{name} contains a repeated vertex")
    return values.astype(np.int64, copy=False)


def cycle_from_edges(edges):
    """Order one simple, connected closed boundary graph from unordered edges.

    This checks graph topology, not geometric self-intersection. The first ID
    is the smallest boundary ID; traversal direction is otherwise immaterial.
    """
    edges = _index_array(edges, 2, "edges")
    canonical = np.sort(edges, axis=1)
    if len(np.unique(canonical, axis=0)) != len(edges):
        raise ValueError("boundary contains duplicate undirected edges")
    neighbors = {}
    for left, right in edges:
        neighbors.setdefault(int(left), []).append(int(right))
        neighbors.setdefault(int(right), []).append(int(left))
    if len(neighbors) < 3 or any(len(adjacent) != 2 for adjacent in neighbors.values()):
        raise ValueError("boundary must be a closed cycle with degree two at every vertex")
    start = min(neighbors)
    ordered, previous, current = [start], start, min(neighbors[start])
    while current != start:
        if current in ordered:
            raise ValueError("boundary has a repeated vertex before closure")
        ordered.append(current)
        adjacent = neighbors[current]
        next_vertex = adjacent[0] if adjacent[0] != previous else adjacent[1]
        previous, current = current, next_vertex
    if len(ordered) != len(neighbors):
        raise ValueError("boundary has more than one disconnected cycle")
    return np.asarray(ordered, dtype=int)


def boundary_cycle(interface_faces):
    """Extract the sole closed boundary of a connected oriented triangle patch."""
    faces = _index_array(interface_faces, 3, "interface_faces")
    if len(np.unique(np.sort(faces, axis=1), axis=0)) != len(faces):
        raise ValueError("interface patch contains duplicate triangles")
    edges = np.concatenate((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
    owners = np.tile(np.arange(len(faces)), 3)
    unique, inverse, counts = np.unique(np.sort(edges, axis=1), axis=0,
                                       return_inverse=True, return_counts=True)
    if np.any(counts > 2):
        raise ValueError("interface patch has a nonmanifold edge")
    winding = np.bincount(inverse, weights=np.where(edges[:, 0] < edges[:, 1], 1, -1))
    if np.any(winding[counts == 2] != 0):
        raise ValueError("interface triangles must be consistently oriented")
    adjacency = [set() for _ in faces]
    for edge_id in np.flatnonzero(counts == 2):
        pair = owners[inverse == edge_id]
        adjacency[int(pair[0])].add(int(pair[1]))
        adjacency[int(pair[1])].add(int(pair[0]))
    visited, pending = set(), [0]
    while pending:
        face = pending.pop()
        if face not in visited:
            visited.add(face)
            pending.extend(adjacency[face]-visited)
    if len(visited) != len(faces):
        raise ValueError("interface patch must be connected through shared edges")
    return cycle_from_edges(unique[counts == 1])


@lru_cache(maxsize=8)
def _gauss_rule(order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    return (nodes+1)/2, weights/2


def polygon_observables(points, circle_quadrature_order=32):
    """Observe an ordered closed 3D polygon (implicit last-to-first edge).

    Exact line integrals are invariant to subdividing its straight edges.
    Circle fitting uses physical 3D arclength weights after plane projection;
    the quadrature order and fitted residual are reported explicitly. Polygon
    radial minima include the closest interior point of each projected edge.
    Returned scalars/lists are JSON-compatible and carry no acceptance flags.
    """
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or len(points) < 3 or not np.all(np.isfinite(points)):
        raise ValueError("points must contain at least three finite 3D polygon vertices")
    if (isinstance(circle_quadrature_order, (bool, np.bool_))
            or not isinstance(circle_quadrature_order, (int, np.integer))
            or not 4 <= circle_quadrature_order <= 128):
        raise ValueError("circle_quadrature_order must be an integer from 4 to 128")
    # Work in translated coordinates to avoid subtracting two large raw moments.
    anchor = points[0]
    local = points-anchor
    following = np.roll(local, -1, axis=0)
    lengths = np.linalg.norm(following-local, axis=1)
    if np.any(lengths <= 0) or not np.all(np.isfinite(lengths)):
        raise ValueError("polygon edges must have positive finite lengths")
    total_length = float(lengths.sum())
    centroid_local = np.sum(lengths[:, None]*(local+following)/2, axis=0)/total_length
    centered = local-centroid_local
    next_centered = np.roll(centered, -1, axis=0)
    covariance = (np.einsum('i,ij,ik->jk', lengths, centered, centered)/3
                  +np.einsum('i,ij,ik->jk', lengths, next_centered, next_centered)/3
                  +np.einsum('i,ij,ik->jk', lengths, centered, next_centered)/6
                  +np.einsum('i,ij,ik->jk', lengths, next_centered, centered)/6)/total_length
    eigenvalues, vectors = np.linalg.eigh(covariance)
    if eigenvalues[2] <= 0 or eigenvalues[1] <= 1e-14*eigenvalues[2]:
        raise ValueError("polygon must span a nondegenerate two-dimensional rim")
    if eigenvalues[0] < -1e-12*eigenvalues[2]:
        raise FloatingPointError("wire covariance is not positive semidefinite")
    normal = vectors[:, 0].copy()
    oriented_area = np.cross(centered, next_centered).sum(axis=0)
    if normal@oriented_area < 0:
        normal *= -1
    # Evaluate the same least-squares-plane residual as a positive integral.
    # sqrt(lambda_min) loses precision when a planar covariance has a tiny
    # roundoff eigenvalue; direct normal residuals retain near-zero planarity.
    normal_start, normal_end = centered@normal, next_centered@normal
    plane_variance = float(lengths@(normal_start*normal_start+normal_start*normal_end
                                     +normal_end*normal_end)/(3*total_length))
    basis = vectors[:, [2, 1]]
    projected = centered@basis
    scale = math.sqrt(float(eigenvalues[1]+eigenvalues[2]))
    projected_scaled = projected/scale
    t, quadrature_weights = _gauss_rule(int(circle_quadrature_order))
    edges_2d = np.roll(projected_scaled, -1, axis=0)-projected_scaled
    samples = (projected_scaled[:, None, :]+t[None, :, None]*edges_2d[:, None, :]).reshape((-1, 2))
    weights = (lengths[:, None]/total_length*quadrature_weights[None, :]).ravel()
    root_weights = np.sqrt(weights)
    design = np.column_stack((2*samples, np.ones(len(samples))))
    algebraic = np.linalg.lstsq(design*root_weights[:, None],
                               np.sum(samples*samples, axis=1)*root_weights, rcond=None)[0]
    radius_squared = float(algebraic[2]+algebraic[:2]@algebraic[:2])
    if radius_squared <= 0:
        raise ValueError("polygon has no positive initial geometric circle radius")

    def residual(parameters):
        return root_weights*(np.linalg.norm(samples-parameters[:2], axis=1)-parameters[2])

    def jacobian(parameters):
        delta = parameters[:2]-samples
        distances = np.linalg.norm(delta, axis=1)
        if np.any(distances == 0):
            raise ValueError("circle center coincides with a quadrature point")
        return root_weights[:, None]*np.column_stack((delta/distances[:, None], -np.ones(len(samples))))

    fit = least_squares(residual, np.r_[algebraic[:2], math.sqrt(radius_squared)], jac=jacobian,
                        bounds=([-np.inf, -np.inf, np.finfo(float).tiny], [np.inf]*3),
                        xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=200)
    if not fit.success or not np.all(np.isfinite(fit.x)):
        raise ValueError("arclength-weighted geometric circle fit failed its fixed budget")
    # At any fitted center the radius minimizer is the weighted mean distance.
    # Evaluate that linear subproblem exactly instead of retaining an optimizer
    # stopping error in radius when its irreducible polygon residual is nonzero.
    fitted_distances = np.linalg.norm(samples-fit.x[:2], axis=1)
    fitted_radius = float(weights@fitted_distances)
    fitted_parameters = np.r_[fit.x[:2], fitted_radius]
    fitted_residual = residual(fitted_parameters)
    optimality = float(np.max(np.abs(jacobian(fitted_parameters).T@fitted_residual)))
    circle_center_2d = fit.x[:2]*scale
    radial_vectors = projected-circle_center_2d
    chords = np.roll(projected, -1, axis=0)-projected
    square_lengths = np.sum(chords*chords, axis=1)
    fractions = np.divide(-np.sum(radial_vectors*chords, axis=1), square_lengths,
                          out=np.zeros(len(chords)), where=square_lengths > 0)
    fractions = np.clip(fractions, 0, 1)  # Closest point on a finite segment.
    closest = radial_vectors+fractions[:, None]*chords
    radial_min = float(np.linalg.norm(closest, axis=1).min())
    radial_max = float(np.linalg.norm(radial_vectors, axis=1).max())
    if radial_min <= 0:
        raise ValueError("projected polygon touches or crosses its fitted circle center")
    centroid = anchor+centroid_local
    return dict(wire_length=total_length, wire_centroid=centroid.tolist(),
                wire_covariance=covariance.tolist(), wire_eigenvalues=eigenvalues.tolist(),
                plane_normal=normal.tolist(), plane_rms=math.sqrt(max(0, plane_variance)),
                wire_axis_ratio=math.sqrt(float(eigenvalues[2]/eigenvalues[1])),
                circle_center=(centroid+basis@circle_center_2d).tolist(),
                circle_radius=fitted_radius*scale,
                circle_rms=float(np.sqrt(np.sum(fitted_residual*fitted_residual))*scale),
                circle_optimality=optimality, circle_fit_evaluations=int(fit.nfev),
                circle_quadrature_order=int(circle_quadrature_order),
                radial_min=radial_min, radial_max=radial_max,
                radial_range=radial_max/radial_min,
                node_count=len(points), geometric_self_intersection_checked=False)


def rim_observables(vertices, interface_faces=None, edges=None, circle_quadrature_order=32):
    """Observe one boundary supplied by a triangle patch or an edge list."""
    if (interface_faces is None) == (edges is None):
        raise ValueError("supply exactly one of interface_faces or edges")
    vertices = np.asarray(vertices, dtype=float)
    if vertices.ndim != 2 or vertices.shape[1] != 3 or not np.all(np.isfinite(vertices)):
        raise ValueError("vertices must be a finite Nx3 array")
    cycle = boundary_cycle(interface_faces) if interface_faces is not None else cycle_from_edges(edges)
    if np.max(cycle) >= len(vertices):
        raise ValueError("boundary references a missing vertex")
    record = polygon_observables(vertices[cycle], circle_quadrature_order=circle_quadrature_order)
    record["boundary_indices"] = cycle.tolist()
    return record
