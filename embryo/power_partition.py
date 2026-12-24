"""Restricted force-driven 3D power partitions and conservative contact exchange.

This is a small, explicitly confined contact/transport bridge. Seed coordinates
are mechanical degrees of freedom; surface vertices are derived intersections
of planes, not independent free-surface coordinates. Cells remain convex with
flat faces. A medium owner is a real partition compartment, not a proximity
threshold or a film-drainage model. This module does not replace the production
phase-field mechanics or qualify general multicell free-surface mechanics.
"""
from __future__ import annotations

from itertools import combinations
from fractions import Fraction
from numbers import Real
import math

import numpy as np
from scipy.linalg import expm
from scipy.spatial import ConvexHull, QhullError

_CARTESIAN_BASIS = np.asarray(((1., 0., 0.), (0., 1., 0.), (0., 0., 1.)))
_CARTESIAN_BASIS.setflags(write=False)


def _diagonal_matrix(values):
    # NumPy 2.4.0's np.diag(vector) retains flatiter references on every call.
    # Indexed assignment constructs the identical diagonal without that leak.
    values = np.asarray(values)
    result = np.zeros((len(values), len(values)), dtype=values.dtype)
    indices = np.arange(len(values))
    result[indices, indices] = values
    return result


def _positive(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real) or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be positive and finite")
    return float(value)


def _finite_array(value, shape, name):
    result = np.asarray(value, dtype=float)
    if result.shape != shape or not np.all(np.isfinite(result)):
        raise ValueError(f"{name} must be finite with shape {shape}")
    return result.copy()


def _distinct_points(points, tolerance):
    # Keep actual intersections; never round coordinates to a spatial lattice.
    retained = []
    for point in points:
        if not retained or np.min(np.linalg.norm(np.asarray(retained)-point, axis=1)) > tolerance:
            retained.append(point)
    return np.asarray(retained, dtype=float)


def polygon_area(vertices, normal):
    """Ordered planar convex polygon and its Euclidean area, without triangulation."""
    vertices = np.asarray(vertices, dtype=float)
    normal = np.asarray(normal, dtype=float)
    if len(vertices) < 3:
        return 0., vertices
    normal = normal/np.linalg.norm(normal)
    u = np.cross(normal, _CARTESIAN_BASIS[np.argmin(np.abs(normal))])
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    center = vertices.mean(axis=0)
    xy = np.column_stack(((vertices-center)@u, (vertices-center)@v))
    try:
        order = ConvexHull(xy).vertices
    except QhullError:
        return 0., vertices[:0]
    polygon, xy = vertices[order], xy[order]
    area = .5*abs(float(xy[:, 0]@np.roll(xy[:, 1], -1)-xy[:, 1]@np.roll(xy[:, 0], -1)))
    return area, polygon


class UnresolvedContactError(FloatingPointError):
    """A numerically unresolved face must not be consumed as absent contact."""
    def __init__(self, diagnostics):
        super().__init__('unresolved power-cell contacts at geometric reconstruction resolution')
        self.diagnostics = diagnostics


def require_resolved_contacts(geometry):
    """Reject diagnostic-only geometry before mechanics/volume consumption."""
    diagnostics = geometry.get('contact_resolution')
    if diagnostics is not None and not diagnostics['resolved']:
        raise UnresolvedContactError(diagnostics)


def _det3(rows):
    a, b, c = rows
    return (a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))


def _exact_face_dimension(owner, neighbor, sites, weights, lower, upper):
    """Exact dimension for a near-degenerate face of the input binary floats.

    This is a diagnostic predicate, not a replacement reconstruction or area
    calculation. Rational power inequalities distinguish a true edge/point from
    a positive face collapsed by intersection reconciliation tolerance.
    """
    q = lambda value: Fraction.from_float(float(value))
    points = [[q(value) for value in row] for row in sites]
    values = [q(value) for value in weights]
    normals, offsets, pair_index = [], [], None
    for j in range(len(points)):
        if j == owner:
            continue
        if j == neighbor:
            pair_index = len(normals)
        normals.append(tuple(2*(points[j][a]-points[owner][a]) for a in range(3)))
        offsets.append(sum(v*v for v in points[j])-sum(v*v for v in points[owner])-values[j]+values[owner])
    for axis in range(3):
        unit = tuple(Fraction(int(a == axis)) for a in range(3))
        normals.extend((unit, tuple(-v for v in unit)))
        offsets.extend((q(upper[axis]), -q(lower[axis])))
    first, second = None, None
    for a, b in combinations([k for k in range(len(normals)) if k != pair_index], 2):
        rows = [normals[k] for k in (pair_index, a, b)]
        rhs = [offsets[k] for k in (pair_index, a, b)]
        determinant = _det3(rows)
        if determinant == 0:
            continue
        point = []
        for axis in range(3):
            replaced = [tuple(rhs[r] if c == axis else rows[r][c] for c in range(3)) for r in range(3)]
            point.append(_det3(replaced)/determinant)
        point = tuple(point)
        if any(sum(normal[k]*point[k] for k in range(3)) > offset for normal, offset in zip(normals, offsets)):
            continue
        if first is None:
            first = point
        elif point != first and second is None:
            second = point
        elif second is not None:
            u = tuple(second[k]-first[k] for k in range(3))
            v = tuple(point[k]-first[k] for k in range(3))
            if any(u[(k+1)%3]*v[(k+2)%3]-u[(k+2)%3]*v[(k+1)%3] != 0 for k in range(3)):
                return 2
    return -1 if first is None else 0 if second is None else 1


class PowerPartition:
    """Closed convex power cells in an axis-aligned enclosing box.

    Cell i consists of x with ||x-s_i||^2-w_i <= ||x-s_j||^2-w_j.
    Weights have units of length squared. Numerical geometric tolerance controls
    intersection reconciliation only; it is not a fitted physical gap cutoff.
    Every positive reconstructed face area is retained. Near-degenerate contact
    uncertainty fails closed; allow_unresolved=True is diagnostic-only and must
    not feed mechanical or transport calculations.
    """
    def __init__(self, n_cells, lower=(-1., -1., -1.), upper=(1., 1., 1.), geometric_tolerance=2e-11):
        if isinstance(n_cells, (bool, np.bool_)) or not isinstance(n_cells, (int, np.integer)) or n_cells < 2:
            raise ValueError("n_cells must be an integer >=2")
        self.n_cells = int(n_cells)
        self.lower = _finite_array(lower, (3,), "lower")
        self.upper = _finite_array(upper, (3,), "upper")
        if np.any(self.lower >= self.upper):
            raise ValueError("lower must be strictly below upper")
        self.reference_length = float(np.max(self.upper-self.lower))
        self.box_volume = float(np.prod(self.upper-self.lower))
        self.geometric_tolerance = _positive(geometric_tolerance, "geometric_tolerance")
        self._triples = np.asarray(list(combinations(range(self.n_cells+5), 3)), dtype=int)

    def _sites_weights(self, sites, weights):
        sites = _finite_array(sites, (self.n_cells, 3), "sites")
        weights = np.zeros(self.n_cells) if weights is None else _finite_array(weights, (self.n_cells,), "weights")
        distances = np.linalg.norm(sites[:, None]-sites[None, :], axis=2)
        distances[np.diag_indices(self.n_cells)] = np.inf
        if np.min(distances) <= self.geometric_tolerance*self.reference_length:
            raise ValueError("power sites must be distinct at geometric resolution")
        return sites, weights

    def halfspaces(self, owner, sites, weights=None):
        """Return unit outward normals, offsets, and neighboring-owner labels."""
        sites, weights = self._sites_weights(sites, weights)
        if isinstance(owner, (bool, np.bool_)) or not isinstance(owner, (int, np.integer)) or not 0 <= owner < self.n_cells:
            raise ValueError("invalid cell owner")
        others = np.asarray([j for j in range(self.n_cells) if j != owner], dtype=int)
        normals = 2*(sites[others]-sites[owner])
        offsets = np.sum(sites[others]**2, axis=1)-sites[owner]@sites[owner]-weights[others]+weights[owner]
        lengths = np.linalg.norm(normals, axis=1)
        normals = np.vstack((normals/lengths[:, None], _CARTESIAN_BASIS, -_CARTESIAN_BASIS))
        offsets = np.r_[offsets/lengths, self.upper, -self.lower]
        return normals, offsets, np.r_[others, np.full(6, -1, dtype=int)]

    def geometry(self, sites, weights=None, *, allow_unresolved=False):
        sites, weights = self._sites_weights(sites, weights)
        side_areas = np.zeros((self.n_cells, self.n_cells))
        volumes, wall_areas = np.zeros(self.n_cells), np.zeros(self.n_cells)
        cells, polygons = [], {}
        resolution_candidates = set()
        tolerance = self.geometric_tolerance*self.reference_length
        max_residual, max_planarity = 0., 0.
        for owner in range(self.n_cells):
            normals, offsets, labels = self.halfspaces(owner, sites, weights)
            matrices = normals[self._triples]
            nonsingular = np.abs(np.linalg.det(matrices)) > 1e-12
            intersections = np.linalg.solve(matrices[nonsingular], offsets[self._triples[nonsingular]][..., None])[..., 0]
            intersections = intersections[np.max(intersections@normals.T-offsets, axis=1) <= tolerance]
            vertices = _distinct_points(intersections, tolerance)
            if len(vertices) < 4:
                raise FloatingPointError("empty or lower-dimensional power cell")
            try:
                hull = ConvexHull(vertices)
            except QhullError as error:
                raise FloatingPointError("unresolved degenerate power cell") from error
            volumes[owner] = hull.volume
            if not math.isfinite(hull.volume) or hull.volume <= 0:
                raise FloatingPointError("power cells require positive finite volume")
            cell_polygons = []
            for normal, offset, label in zip(normals, offsets, labels):
                raw_face = intersections[np.abs(intersections@normal-offset) <= 4*tolerance]
                face = vertices[np.abs(vertices@normal-offset) <= 4*tolerance]
                area, ordered = polygon_area(face, normal)
                if label >= 0:
                    narrow = bool(len(raw_face)) and area <= 8*tolerance*max(np.ptp(raw_face, axis=0).max(), tolerance)
                    residual = float(np.max(np.abs(ordered@normal-offset))) if len(ordered) else 0.
                    nonroundoff = residual > 256*np.finfo(float).eps*max(1., abs(offset), self.reference_length)
                    if (area == 0 and len(raw_face)) or narrow or nonroundoff:
                        resolution_candidates.add(tuple(sorted((owner, int(label)))))
                if area <= 0:
                    continue
                max_planarity = max(max_planarity, float(np.max(np.abs(ordered@normal-offset))))
                record = dict(owner=owner, neighbor=int(label), vertices=ordered, area=area, normal=normal.copy(), offset=float(offset))
                cell_polygons.append(record)
                if label >= 0:
                    side_areas[owner, label] = area
                    polygons[owner, int(label)] = ordered
                else:
                    wall_areas[owner] += area
            max_residual = max(max_residual, float(np.max(vertices@normals.T-offsets)))
            triangles = hull.simplices.copy()
            crosses = np.cross(vertices[triangles[:, 1]]-vertices[triangles[:, 0]],
                               vertices[triangles[:, 2]]-vertices[triangles[:, 0]])
            reverse = np.einsum('ij,ij->i', crosses, hull.equations[:, :3]) < 0
            triangles[reverse] = triangles[reverse][:, [0, 2, 1]]
            cells.append(dict(vertices=vertices, triangles=triangles, polygons=cell_polygons,
                              halfspace_normals=normals, halfspace_offsets=offsets))
        reciprocity = float(np.max(np.abs(side_areas-side_areas.T)))
        if reciprocity > 1e-8*self.reference_length**2:
            raise FloatingPointError("reciprocal shared-face reconstruction disagrees")
        areas = .5*(side_areas+side_areas.T)
        exact_checks, unresolved = [], []
        for owner, neighbor in sorted(resolution_candidates):
            dimension = _exact_face_dimension(owner, neighbor, sites, weights, self.lower, self.upper)
            record = dict(owners=[owner, neighbor], exact_face_dimension=dimension,
                          reconstructed_area=float(areas[owner, neighbor]))
            exact_checks.append(record)
            if dimension == 2 or areas[owner, neighbor] > 0:
                unresolved.append(dict(record, reason='face_at_geometric_reconstruction_resolution'))
        diagnostics = dict(resolved=not unresolved, unresolved_pairs=unresolved,
                           near_degenerate_exact_checks=exact_checks,
                           geometric_tolerance=self.geometric_tolerance,
                           physical_contact_cutoff_applied=False)
        result = dict(sites=sites, weights=weights, areas=areas, side_areas=side_areas, volumes=volumes,
                    wall_areas=wall_areas, cells=cells, polygons=polygons,
                    maximum_reciprocal_area_error=reciprocity,
                    maximum_halfspace_residual=max_residual, maximum_face_planarity_error=max_planarity,
                    partition_volume_relative_error=abs(float(volumes.sum())/self.box_volume-1),
                    minimum_positive_area=float(np.min(areas[areas > 0])) if np.any(areas > 0) else 0.,
                    contact_resolution=diagnostics)
        if not allow_unresolved:
            require_resolved_contacts(result)
        return result

    def volume_weight_jacobian(self, sites, geometry):
        """Exact dV/dw at a nondegenerate power partition; gauge has one null mode."""
        require_resolved_contacts(geometry)
        sites = _finite_array(sites, (self.n_cells, 3), "sites")
        distances = np.linalg.norm(sites[:, None]-sites[None, :], axis=2)
        distances[np.diag_indices(self.n_cells)] = 1.
        conductance = np.asarray(geometry["areas"])/(2*distances)
        conductance[np.diag_indices(self.n_cells)] = 0.
        return _diagonal_matrix(conductance.sum(axis=1))-conductance

    def constrain_volumes(self, sites, target_volumes, weights=None, relative_tolerance=2e-10, maximum_iterations=30):
        sites, weights = self._sites_weights(sites, weights)
        targets = _finite_array(target_volumes, (self.n_cells,), "target_volumes")
        if np.any(targets <= 0) or abs(float(targets.sum())/self.box_volume-1) > 1e-10:
            raise ValueError("target volumes must be positive and fill the enclosing box")
        tolerance = _positive(relative_tolerance, "relative_tolerance")
        weights -= weights[-1]
        for iteration in range(maximum_iterations):
            geometry = self.geometry(sites, weights)
            require_resolved_contacts(geometry)
            residual = geometry["volumes"]-targets
            error = float(np.max(np.abs(residual)/targets))
            if error <= tolerance:
                return geometry, dict(iterations=iteration, maximum_volume_relative_error=error)
            jacobian = self.volume_weight_jacobian(sites, geometry)
            try:
                delta = np.r_[np.linalg.solve(jacobian[:-1, :-1], -residual[:-1]), 0.]
            except np.linalg.LinAlgError as error:
                raise FloatingPointError("disconnected weight Jacobian") from error
            for backtrack in range(16):
                candidate = weights+delta*2.**(-backtrack)
                try:
                    new_geometry = self.geometry(sites, candidate)
                except FloatingPointError:
                    continue
                if np.linalg.norm(new_geometry["volumes"]-targets) < np.linalg.norm(residual):
                    weights = candidate
                    break
            else:
                raise FloatingPointError("volume-constraint Newton line search failed")
        raise FloatingPointError("volume-constraint Newton iteration limit exceeded")


class PowerPartitionMechanics:
    """Volume-constrained seed-gradient dynamics of declared partition energy."""
    def __init__(self, partition, sites, surface_tensions, wall_tensions, anchors, tether_stiffness,
                 force_epsilon=2e-5, mobility=1., volume_tolerance=2e-10, armijo=1e-4):
        self.partition = partition
        n = partition.n_cells
        self.initial_sites, _ = partition._sites_weights(sites, None)
        self.surface_tensions = _finite_array(surface_tensions, (n, n), "surface_tensions")
        if np.any(self.surface_tensions < 0) or not np.array_equal(self.surface_tensions, self.surface_tensions.T):
            raise ValueError("surface tensions must be nonnegative and exactly symmetric")
        if np.any(np.diag(self.surface_tensions) != 0):
            raise ValueError("surface tension diagonal must be zero")
        self.wall_tensions = _finite_array(wall_tensions, (n,), "wall_tensions")
        self.anchors = _finite_array(anchors, (n, 3), "anchors")
        self.tether_stiffness = _finite_array(tether_stiffness, (n,), "tether_stiffness")
        if np.any(self.wall_tensions < 0) or np.any(self.tether_stiffness < 0):
            raise ValueError("wall tensions and tether stiffness must be nonnegative")
        self.force_epsilon = _positive(force_epsilon, "force_epsilon")
        self.mobility = _positive(mobility, "mobility")
        self.volume_tolerance = _positive(volume_tolerance, "volume_tolerance")
        self.armijo = _positive(armijo, "armijo")
        if self.armijo >= 1:
            raise ValueError("armijo must be less than one")
        initial = partition.geometry(self.initial_sites)
        self.target_volumes = initial["volumes"].copy()

    def evaluate(self, sites, weights=None):
        geometry, constraint = self.partition.constrain_volumes(
            sites, self.target_volumes, weights, relative_tolerance=self.volume_tolerance)
        require_resolved_contacts(geometry)
        energy = (.5*float(np.sum(self.surface_tensions*geometry["areas"]))
                  +float(self.wall_tensions@geometry["wall_areas"])
                  +.5*float(np.sum(self.tether_stiffness[:, None]*(geometry["sites"]-self.anchors)**2)))
        return energy, geometry, constraint

    def gradient(self, sites, weights=None, epsilon=None):
        sites = _finite_array(sites, (self.partition.n_cells, 3), "sites")
        epsilon = self.force_epsilon if epsilon is None else _positive(epsilon, "epsilon")
        gradient = np.empty_like(sites)
        for owner in range(len(sites)):
            for axis in range(3):
                displacement = np.zeros_like(sites)
                displacement[owner, axis] = epsilon
                e_plus = self.evaluate(sites+displacement, weights)[0]
                e_minus = self.evaluate(sites-displacement, weights)[0]
                gradient[owner, axis] = (e_plus-e_minus)/(2*epsilon)
        return gradient

    def step(self, sites, dt, weights=None, maximum_backtracks=16):
        dt = _positive(dt, "dt")
        energy, geometry, _ = self.evaluate(sites, weights)
        gradient = self.gradient(sites, geometry["weights"])
        velocity = -self.mobility*gradient
        dissipation = self.mobility*float(np.sum(gradient*gradient))
        attempts = []
        for backtrack in range(maximum_backtracks+1):
            actual_dt = dt*2.**(-backtrack)
            candidate = geometry["sites"]+actual_dt*velocity
            try:
                after, new_geometry, constraint = self.evaluate(candidate, geometry["weights"])
                accepted = after <= energy-self.armijo*actual_dt*dissipation
                reason = "accepted" if accepted else "armijo_energy"
            except FloatingPointError as error:
                after, accepted, reason = math.nan, False, str(error)
            attempts.append(dict(dt=actual_dt, energy_after=after, accepted=accepted, reason=reason))
            if accepted:
                return candidate, new_geometry, dict(energy_before=energy, energy_after=after,
                    accepted_dt=actual_dt, backtracks=backtrack, attempts=attempts,
                    gradient=gradient, velocity=velocity, dissipation_rate=dissipation,
                    maximum_volume_relative_error=constraint["maximum_volume_relative_error"],
                    energy_decrease=energy-after)
        raise FloatingPointError("restricted seed-mechanics line search exhausted")


def amount_generator(volumes, conductances):
    """d m/dt = -K M^-1 m for symmetric nonnegative pair conductances."""
    volumes = np.asarray(volumes, dtype=float)
    if volumes.ndim != 1 or len(volumes) < 1 or not np.all(np.isfinite(volumes)) or np.any(volumes <= 0):
        raise ValueError("positive finite compartment volumes required")
    conductances = _finite_array(conductances, (len(volumes), len(volumes)), "conductances")
    if np.any(conductances < 0) or not np.array_equal(conductances, conductances.T) or np.any(np.diag(conductances) != 0):
        raise ValueError("conductances must be exactly symmetric, nonnegative, with zero diagonal")
    stiffness = _diagonal_matrix(conductances.sum(axis=1))-conductances
    return -stiffness/volumes[None, :]


def exchange_amounts(amounts, volumes, conductances, dt):
    """Exact frozen-geometry linear exchange, with no amount clipping or renormalization."""
    dt = _positive(dt, "dt")
    generator = amount_generator(volumes, conductances)
    amounts = _finite_array(amounts, (len(generator),), "amounts")
    if np.any(amounts < 0):
        raise ValueError("amounts must be nonnegative")
    return expm(dt*generator)@amounts


def four_cell_medium_fixture(force_epsilon=2e-5):
    """Declared confined loading fixture, not a biological or spontaneous-shape model."""
    sites = np.asarray([[-.55, -.5, -.2], [.5, -.5, .12], [.55, .5, -.1], [-.5, .5, .23], [.89, .05, .4]])
    tensions = np.full((5, 5), .6)
    tensions[4, :], tensions[:, 4] = 1., 1.
    tensions[np.diag_indices(5)] = 0.
    anchors = sites.copy()
    anchors[4] = [-.7, .1, -.1]
    return PowerPartitionMechanics(PowerPartition(5), sites, tensions, np.full(5, .2), anchors,
                                   np.asarray([1., 1., 1., 1., 12.]), force_epsilon=force_epsilon)


def exchange_amounts_with_flux(amounts, volumes, conductances, dt):
    """Frozen-generator amount update plus integrated signed pair transfers.

    transfer[i,j] is amount sent from i to j during this interval. It is exactly
    zero when conductances[i,j] is zero, even if indirect paths alter both cells.
    No clipping, rebalancing or conductance cutoff is applied.
    """
    dt = _positive(dt, 'dt')
    generator = amount_generator(volumes, conductances)
    amounts = _finite_array(amounts, (len(generator),), 'amounts')
    if np.any(amounts < 0):
        raise ValueError('amounts must be nonnegative')
    n = len(amounts)
    block = np.zeros((2*n, 2*n))
    block[:n, :n] = generator
    block[n:, :n] = _diagonal_matrix(1/np.asarray(volumes))
    result = expm(dt*block)@np.r_[amounts, np.zeros(n)]
    concentrations_integrated = result[n:]
    transfers = np.asarray(conductances)*(concentrations_integrated[:, None]-concentrations_integrated[None, :])
    return result[:n], transfers
