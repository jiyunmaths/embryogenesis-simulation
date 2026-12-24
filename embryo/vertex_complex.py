"""A free shared-vertex cell complex with fixed bonded topology.

The tetrahedral initializer constructs four closed cells and one curved outer
envelope. Its sphere geometry is used only during initialization. Subsequent motion
reuses the validated area/volume arithmetic, areal friction, constrained force
projection, volume-only Newton retraction and bounded energy-budget controller.
No outer shape, interface plane, contact angle or triple line is prescribed
during mechanics. Contact creation, detachment and division are not implemented.
"""
from __future__ import annotations

from collections import defaultdict
from itertools import combinations
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares

from . import vertex_mechanics_budgeted as _budgeted

_reference = _budgeted._reference
_fast = _budgeted._fast
VertexIntegrationError = _budgeted.VertexIntegrationError


_TETRA = np.array([[1., 1., 1.], [1., -1., -1.], [-1., 1., -1.], [-1., -1., 1.]])/math.sqrt(3)


def tetrahedral_reference(q=.6, cell_volume=1., gamma_medium=1.):
    """Stationary equal-cell balls clipped by central Voronoi planes.

    Here q=gamma_contact/(2*gamma_medium). Unit-radius free area beta and
    interface area alpha give V=(beta+3*q*alpha)/3 by the divergence theorem.
    This is a stationary reference, not a proof of stability or global minimum.
    At q=0 it is a coincident-center limit retaining tetrahedral plane directions.
    Its filled central topology requires q<sqrt(2/3). Quadrature and local force
    balance have an independently implemented reference audit.
    """
    if isinstance(q, (bool, np.bool_)) or not np.isfinite(q) or not 0 <= q < math.sqrt(2/3):
        raise ValueError('Require 0<=q<sqrt(2/3) for the filled tetrahedral topology')
    cell_volume = _reference._positive(cell_volume, 'cell_volume')
    gamma_medium = _reference._positive(gamma_medium, 'gamma_medium')
    q = float(q); radius_disk = math.sqrt(1-q*q); c = q/math.sqrt(3)
    delta = 2*math.pi-2*math.acos(c/radius_disk)-math.acos(1/3)
    zeta = math.acos((.5-q*q)/(1-q*q))
    beta = 2*math.pi+3*q*delta-3*zeta
    def width(x):
        y = math.sqrt(max(0., radius_disk**2-x*x))
        return y+min(y, (3*c-x)/(2*math.sqrt(2)))
    alpha, quadrature_error = quad(width, -radius_disk, c, epsabs=2e-12, epsrel=2e-12, limit=200)
    unit_volume = (beta+3*q*alpha)/3
    radius = (cell_volume/unit_volume)**(1/3)
    return dict(q=q, cell_volume=cell_volume, gamma_medium=gamma_medium,
        gamma_contact=2*gamma_medium*q, alpha=alpha, beta=beta,
        unit_cell_volume=unit_volume, interface_quadrature_error=quadrature_error,
        radius=radius, sphere_centers=math.sqrt(6)/2*q*radius*_TETRA,
        free_area_per_cell=beta*radius**2, interface_area_per_pair=alpha*radius**2,
        total_energy=gamma_medium*radius**2*(4*beta+12*q*alpha),
        young_angle=2*math.acos(q), triple_angle=2*math.pi/3,
        common_pressure=2*gamma_medium/radius,
        stationary_only=True, filled_topology=True)


def _triangle_quadrature(vertices, faces):
    triangles = np.asarray(vertices)[faces]
    areas = np.linalg.norm(np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0]), axis=1)/2
    if np.any(areas <= 0):
        raise ValueError('Observation quadrature requires positive triangles')
    bary = np.full((3, 3), 1/6); bary[np.diag_indices(3)] = 2/3
    return np.einsum('qa,fad->fqd', bary, triangles).reshape((-1, 3)), np.repeat(areas/3, 3)


def _plane_readout(vertices, faces):
    points, weights = _triangle_quadrature(vertices, faces)
    center = np.average(points, axis=0, weights=weights); local = points-center
    covariance = np.einsum('i,ij,ik->jk', weights, local, local)/weights.sum()
    values, vectors = np.linalg.eigh(covariance)
    return dict(center=center, normal=vectors[:, 0], rms=math.sqrt(max(0., float(values[0]))),
                area=float(weights.sum()), covariance=covariance)


def _sphere_readout(vertices, faces):
    """Unconstrained geometric fit; targets never enter the least squares."""
    # Vertices of an exact spherical initializer lie on its generating sphere;
    # fitting only facet quadrature would introduce an O(h^2) chord bias. Lumped
    # adjacent facet areas avoid equal weighting of nonuniform vertex density.
    quadrature, area_weights = _triangle_quadrature(vertices, faces)
    mass = np.zeros(len(vertices))
    np.add.at(mass, faces.ravel(), np.repeat(area_weights.reshape((-1, 3)).sum(axis=1)/3, 3))
    ids = np.unique(faces); points, weights = vertices[ids], mass[ids]
    origin = np.average(points, axis=0, weights=weights); local = points-origin
    root = np.sqrt(weights/weights.sum())
    algebraic, _, rank, _ = np.linalg.lstsq(root[:, None]*np.column_stack((2*local, np.ones(len(local)))),
        root*np.sum(local*local, axis=1), rcond=None)
    if rank < 4:
        raise ValueError('Free-patch vertices do not determine a geometric sphere')
    radius_squared = float(algebraic[:3]@algebraic[:3]+algebraic[3])
    if radius_squared <= 0:
        raise FloatingPointError('Initial geometric sphere estimate is not positive')
    initial = np.r_[origin+algebraic[:3], math.sqrt(radius_squared)]
    fit = least_squares(lambda q: root*(np.linalg.norm(points-q[:3], axis=1)-q[3]), initial,
        bounds=([-np.inf]*3+[1e-15], [np.inf]*4), xtol=1e-12, ftol=1e-12,
        gtol=1e-12, max_nfev=100)
    if not fit.success or not np.all(np.isfinite(fit.x)):
        raise FloatingPointError('Area-weighted sphere observation failed')
    facet_radial = np.linalg.norm(quadrature-fit.x[:3], axis=1)-fit.x[3]
    return dict(center=fit.x[:3], radius=float(fit.x[3]), rms=float(np.linalg.norm(fit.fun)),
                fit_measure='vertices with lumped adjacent triangle area weights',
                facet_radial_rms=math.sqrt(float(np.average(facet_radial**2, weights=area_weights))),
                facet_quadrature_order=2, nfev=fit.nfev)


def _boundary_edges(faces):
    return set(_boundary_face_map(faces))


def _boundary_face_map(faces):
    edges = defaultdict(int)
    adjacent = {}
    for face in faces:
        for k in range(3):
            edge = tuple(sorted((int(face[k]), int(face[(k+1) % 3]))))
            edges[edge] += 1
            adjacent[edge] = face
    return {edge: adjacent[edge] for edge, count in edges.items() if count == 1}


def _edge_conormal(vertices, edge, face):
    start, end = vertices[list(edge)]
    tangent = (end-start)/np.linalg.norm(end-start)
    third = next(int(i) for i in face if i not in edge)
    direction = vertices[third]-(start+end)/2
    direction -= (direction@tangent)*tangent
    return direction/np.linalg.norm(direction)


def _closed_manifold(faces):
    """Require a single circular vertex link, as well as oriented edge pairs.

    Edge multiplicity alone accepts two closed shells pinched at one vertex.
    Such a boundary has no unique local cell interior at the pinch point.
    """
    if not _reference._closed_oriented(faces):
        return False
    links = defaultdict(lambda: defaultdict(set))
    for face in faces:
        for k, vertex in enumerate(face):
            left, right = face[(k+1) % 3], face[(k+2) % 3]
            links[int(vertex)][int(left)].add(int(right))
            links[int(vertex)][int(right)].add(int(left))
    for adjacency in links.values():
        if any(len(neighbors) != 2 for neighbors in adjacency.values()):
            return False
        visited, stack = set(), [next(iter(adjacency))]
        while stack:
            vertex = stack.pop()
            if vertex not in visited:
                visited.add(vertex)
                stack.extend(adjacency[vertex]-visited)
        if len(visited) != len(adjacency):
            return False
    return True


def _grid_triangles(n):
    result = []
    for b in range(n):
        for c in range(n-b):
            result.append(((b, c), (b+1, c), (b, c+1)))
            if b+c < n-1:
                result.append(((b+1, c), (b+1, c+1), (b, c+1)))
    return result


def tetrahedral_mesh(subdivisions=3, cell_volume=1., q=0.):
    """Conforming spherical-triangle patches and six radial sector interfaces.

    Integer barycentric keys identify all shared outer arcs and radial triple
    lines exactly. The origin is the shared quadruple point. Returned cell
    boundaries are closed oriented triangle complexes, not overlapping spheres.
    """
    n = _reference._integer(subdivisions, 'subdivisions', 2)
    target = _reference._positive(cell_volume, 'cell_volume')
    reference = tetrahedral_reference(q, target)
    corners = -_TETRA
    offset = math.sqrt(6)/2*reference['q']
    def extent(direction):
        if q == 0: return 1.
        axial = offset*float(np.max(_TETRA@direction))
        return axial+math.sqrt(1-offset*offset+axial*axial)
    vertices, lookup = [], {}
    def vertex(key, coordinate):
        if key not in lookup:
            lookup[key] = len(vertices); vertices.append(np.asarray(coordinate, dtype=float))
        elif not np.allclose(vertices[lookup[key]], coordinate, atol=2e-15, rtol=0):
            raise RuntimeError('Canonical shared-vertex coordinates disagree')
        return lookup[key]
    def outer(weights):
        point = np.asarray(weights)@corners
        direction = point/np.linalg.norm(point)
        return vertex(('outer', *weights), extent(direction)*direction)
    def oriented(triangle, normal):
        points = np.asarray([vertices[i] for i in triangle])
        if np.dot(np.cross(points[1]-points[0], points[2]-points[0]), normal) < 0:
            return [triangle[0], triangle[2], triangle[1]]
        return list(triangle)
    cells, free = [[] for _ in range(4)], []
    grid = _grid_triangles(n)
    for owner in range(4):
        indices = [i for i in range(4) if i != owner]
        mapping = {}
        for b in range(n+1):
            for c in range(n-b+1):
                weights = np.zeros(4, dtype=int); weights[indices] = [n-b-c, b, c]
                mapping[b, c] = outer(tuple(weights))
        faces = []
        for triangle in grid:
            ids = [mapping[key] for key in triangle]
            normal = np.mean([vertices[i] for i in ids], axis=0)
            faces.append(oriented(ids, normal))
        free.append(np.asarray(faces, dtype=int)); cells[owner].extend(faces)
    origin = vertex(('origin',), np.zeros(3))
    interfaces, interface_interior = {}, {}
    for left, right in combinations(range(4), 2):
        k, l = [i for i in range(4) if i not in (left, right)]
        mapping, interior = {}, []
        for b in range(n+1):
            for c in range(n-b+1):
                radial = b+c
                if radial == 0:
                    identifier = origin
                elif radial == n:
                    weights = np.zeros(4, dtype=int); weights[k], weights[l] = b, c
                    identifier = outer(tuple(weights))
                else:
                    direction = b*corners[k]+c*corners[l]
                    direction = direction/np.linalg.norm(direction)
                    point = (radial/n)*extent(direction)*direction
                    if b == 0 or c == 0:
                        identifier = vertex(('triple', l if b == 0 else k, radial), point)
                    else:
                        identifier = vertex(('interface', left, right, b, c), point); interior.append(identifier)
                mapping[b, c] = identifier
        faces = np.asarray([oriented([mapping[key] for key in triangle], corners[left]-corners[right]) for triangle in grid], dtype=int)
        interfaces[left, right] = faces
        interface_interior[left, right] = np.asarray(interior, dtype=int)
        cells[left].extend(faces.tolist()); cells[right].extend(faces[:, [0, 2, 1]].tolist())
    vertices = np.asarray(vertices)
    cells = [np.asarray(faces, dtype=int) for faces in cells]
    volumes = np.asarray([_reference.signed_volume_gradient(vertices, faces)[0] for faces in cells])
    if np.any(volumes <= 0) or not np.allclose(volumes, volumes.mean(), rtol=1e-13, atol=0):
        raise RuntimeError('Tetrahedral cells do not have equal positive oriented volumes')
    discrete_radius = (target/volumes.mean())**(1/3)
    vertices *= discrete_radius
    triple_lines = {}
    for corner in range(4):
        weights = np.zeros(4, dtype=int); weights[corner] = n
        triple_lines[corner] = np.asarray([origin]+[lookup['triple', corner, s] for s in range(1, n)]
                                          +[lookup[('outer', *weights)]], dtype=int)
    return dict(vertices=vertices, cell_faces=cells, interface_faces=interfaces,
        free_faces=free, target_volumes=np.full(4, target),
        observation_ids=dict(quadruple_points=np.array([origin], dtype=int), triple_lines=triple_lines,
            interface_interior=interface_interior,
            free_patches={i: np.unique(faces) for i, faces in enumerate(free)}),
        subdivisions=n, q=float(q), mesh_sphere_radius=discrete_radius,
        mesh_sphere_centers=offset*discrete_radius*_TETRA,
        continuum_reference=reference,
        initializer='tetrahedral clipped-ball partition; no post-initialization projection')


class SharedVertexComplex(_budgeted.VertexDoublet):
    """Any number of closed cells sharing declared interfaces exactly once.

    Reused inherited algorithms are dimension-independent in their volume KKT
    system. This constructor removes the old two-cell topology restriction;
    its overrides retain all cell volumes in accepted-step diagnostics. Uniform
    free-surface and shared-interface tensions are explicit model assumptions.
    """
    def __init__(self, vertices, cell_faces, interface_faces, gamma_medium=1.,
                 gamma_contact=1.2, mobility=.05, target_volumes=None,
                 volume_tolerance=2e-13, minimum_triangle_quality=.05,
                 minimum_area_scaled=1e-10, minimum_edge_scaled=1e-8,
                 maximum_backtracks=12, maximum_newton_iterations=10,
                 maximum_newton_backtracks=12, armijo=1e-4, energy_fraction=.01,
                 observation_ids=None):
        self.initial_vertices = np.asarray(vertices, dtype=float).copy()
        if self.initial_vertices.ndim != 2 or self.initial_vertices.shape[1] != 3 or not np.all(np.isfinite(self.initial_vertices)):
            raise ValueError('vertices must be a finite Nx3 array')
        if not isinstance(cell_faces, (list, tuple)) or len(cell_faces) < 2:
            raise ValueError('At least two closed cell boundaries are required')
        n_vertices = len(self.initial_vertices)
        self.cell_faces = [_reference._faces(faces, n_vertices, 'cell_faces') for faces in cell_faces]
        self.n_cells = len(self.cell_faces)
        if not all(_closed_manifold(faces) for faces in self.cell_faces):
            raise ValueError('Every cell boundary must be a closed, connected, consistently oriented manifold')
        ownership = defaultdict(list)
        oriented_faces = []
        for owner, faces in enumerate(self.cell_faces):
            oriented_faces.append({tuple(sorted(face)): tuple(face) for face in faces})
            for face in faces: ownership[tuple(sorted(face))].append(owner)
        if any(len(owners) > 2 for owners in ownership.values()):
            raise ValueError('Physical triangles may belong to one cell or one cell pair only')
        if not hasattr(interface_faces, 'items'):
            raise ValueError('interface_faces must map ordered cell pairs to triangles')
        self.interface_faces_by_pair = {}; declared = set()
        for pair, faces in interface_faces.items():
            if not isinstance(pair, tuple) or len(pair) != 2 or not 0 <= pair[0] < pair[1] < self.n_cells:
                raise ValueError('Interface keys must be ordered distinct cell pairs')
            faces = _reference._faces(faces, n_vertices, 'interface_faces')
            for face in faces:
                key = tuple(sorted(face))
                if key in declared or ownership.get(key) != list(pair):
                    raise ValueError('Declared interfaces must exactly match their two owners')
                left = oriented_faces[pair[0]][key]; right = oriented_faces[pair[1]][key]
                cyclic = {tuple(face), tuple(np.roll(face, 1)), tuple(np.roll(face, 2))}
                if left not in cyclic or right in cyclic:
                    raise ValueError('Shared faces require opposite cell orientations')
                declared.add(key)
            self.interface_faces_by_pair[pair] = faces
        if declared != {key for key, owners in ownership.items() if len(owners) == 2}:
            raise ValueError('Every actual shared face must be declared')
        self.interface_faces = np.vstack(list(self.interface_faces_by_pair.values())) if declared else np.empty((0, 3), dtype=int)
        self.free_faces = [faces[[tuple(sorted(face)) not in declared for face in faces]] for faces in self.cell_faces]
        self.physical_faces = np.vstack((*self.free_faces, self.interface_faces))
        if len(np.unique(self.physical_faces)) != n_vertices:
            raise ValueError('Every supplied vertex must belong to a physical surface')
        for key, value in dict(gamma_medium=gamma_medium, gamma_contact=gamma_contact, mobility=mobility,
            volume_tolerance=volume_tolerance, minimum_triangle_quality=minimum_triangle_quality,
            minimum_area_scaled=minimum_area_scaled, minimum_edge_scaled=minimum_edge_scaled, armijo=armijo).items():
            setattr(self, key, _reference._positive(value, key))
        if self.armijo >= 1 or not np.isfinite(energy_fraction) or not 0 < energy_fraction <= .01:
            raise ValueError('Require Armijo<1 and 0<energy_fraction<=.01')
        self.energy_accounting_fraction = float(energy_fraction)
        for key, value, minimum in (('maximum_backtracks', maximum_backtracks, 0),
            ('maximum_newton_iterations', maximum_newton_iterations, 1),
            ('maximum_newton_backtracks', maximum_newton_backtracks, 0)):
            setattr(self, key, _reference._integer(value, key, minimum))
        volumes, _ = self.volumes_and_gradients(self.initial_vertices)
        self.target_volumes = volumes.copy() if target_volumes is None else np.asarray(target_volumes, dtype=float).copy()
        if self.target_volumes.shape != (self.n_cells,) or np.any(self.target_volumes <= 0) or not np.all(np.isfinite(self.target_volumes)) or np.any(volumes <= 0):
            raise ValueError('All cell and target volumes must be positive and finite')
        self.reference_length = (3*float(np.mean(self.target_volumes))/(4*math.pi))**(1/3)
        self.observation_ids = {} if observation_ids is None else observation_ids
        if not self.quality(self.initial_vertices)['passed']:
            raise ValueError('Initial mesh fails declared quality guards')

    @classmethod
    def tetrahedral(cls, subdivisions=3, cell_volume=1., q=0., **kwargs):
        mesh = tetrahedral_mesh(subdivisions, cell_volume, q)
        result = cls(mesh['vertices'], mesh['cell_faces'], mesh['interface_faces'],
            target_volumes=mesh['target_volumes'], observation_ids=mesh['observation_ids'], **kwargs)
        result.initialization = dict(q=mesh['q'], mesh_sphere_radius=mesh['mesh_sphere_radius'],
            mesh_sphere_centers=mesh['mesh_sphere_centers'], continuum_reference=mesh['continuum_reference'])
        return result

    def energy_gradient(self, vertices):
        vertices = self._vertices(vertices)
        return _fast._surface(vertices, self.physical_faces, sum(map(len, self.free_faces)), self.gamma_medium, self.gamma_contact)

    def volumes_and_gradients(self, vertices):
        values = [_fast._volume(self._vertices(vertices), faces) for faces in self.cell_faces]
        return np.asarray([value[0] for value in values]), np.asarray([value[1] for value in values])

    def perturb_vertices(self, epsilon=.06, displacements=None):
        """An initial affine distortion and optional explicit vertex offsets.

        The final correction enforces volumes only; it does not restore sphere,
        plane, angle or axial symmetry. The actual initial deformation is saved.
        """
        if not np.isfinite(epsilon) or epsilon <= -1:
            raise ValueError('epsilon must be finite and greater than -1')
        result = self.initial_vertices.copy(); result[:, 0] *= 1+epsilon; result[:, 1] /= 1+epsilon
        if displacements is not None:
            displacement = np.asarray(displacements, dtype=float)
            if displacement.shape != result.shape or not np.all(np.isfinite(displacement)):
                raise ValueError('Explicit displacements must match every vertex coordinate')
            result += displacement
        result, record = self.retract_volumes(result)
        return result, dict(record, epsilon=epsilon, correction_scope='cell volumes only')

    def step(self, vertices, dt):
        result, record = super().step(vertices, dt)
        record['volumes'] = self.volumes_and_gradients(result)[0]
        for owner, volume in enumerate(record['volumes']): record['volume'+str(owner)] = float(volume)
        return result, record

    def geometry(self, vertices):
        vertices = self._vertices(vertices)
        area = lambda faces: float(_reference.triangle_areas_gradients(vertices, faces)[0].sum()) if len(faces) else 0.
        return dict(energy=self.energy_gradient(vertices)[0], volumes=self.volumes_and_gradients(vertices)[0],
            free_areas=np.asarray([area(faces) for faces in self.free_faces]),
            interface_areas={pair: area(faces) for pair, faces in self.interface_faces_by_pair.items()},
            quality=self.quality(vertices), observation_ids=self.observation_ids,
            self_intersection_checked=False, topology_changes=0, shape_projection=False)

    def shape_readout(self, vertices):
        """Observe arbitrary cells without imposing a reference shape.

        Free patches have independent geometric sphere fits when determined by
        their vertices; a missing or planar patch reports an unavailable fit.
        Interface planes, local facet rim forces and all interface junctions
        use the actual triangles. A sphere fit is descriptive even when its
        residual is large, and no fitted quantity enters a force or step.
        """
        vertices = self._vertices(vertices)
        spheres = []
        for faces in self.free_faces:
            if not len(faces):
                spheres.append(dict(available=False, reason='cell has no free surface'))
                continue
            try:
                spheres.append(dict(_sphere_readout(vertices, faces), available=True))
            except (ValueError, FloatingPointError, np.linalg.LinAlgError) as error:
                spheres.append(dict(available=False, reason=str(error)))
        planes = {pair: _plane_readout(vertices, faces) for pair, faces in self.interface_faces_by_pair.items()}
        free_boundary = [_boundary_face_map(faces) for faces in self.free_faces]
        rims, boundary_incidence = {}, defaultdict(list)
        nodes, weights = np.polynomial.legendre.leggauss(8)
        for pair, faces in self.interface_faces_by_pair.items():
            boundary = _boundary_face_map(faces)
            for edge, face in boundary.items():
                boundary_incidence[edge].append((pair, face))
            rim = set(boundary) & set(free_boundary[pair[0]]) & set(free_boundary[pair[1]])
            if not rim:
                continue
            edges = np.asarray(sorted(rim), dtype=int)
            a, b = vertices[edges[:, 0]], vertices[edges[:, 1]]
            edge_lengths = np.linalg.norm(b-a, axis=1)
            raw_forces, raw_angles = [], []
            for edge_array in edges:
                edge = tuple(edge_array)
                directions = [_edge_conormal(vertices, edge, free_boundary[i][edge]) for i in pair]
                raw_angles.append(math.acos(float(np.clip(directions[0]@directions[1], -1, 1))))
                force = self.gamma_medium*(directions[0]+directions[1])
                force += self.gamma_contact*_edge_conormal(vertices, edge, boundary[edge])
                raw_forces.append(np.linalg.norm(force)/self.gamma_medium)
            record = dict(edges=edges, edge_lengths=edge_lengths, length=float(edge_lengths.sum()),
                raw_facet_opening_angles=np.asarray(raw_angles),
                raw_facet_opening_angle_mean=float(np.average(raw_angles, weights=edge_lengths)),
                raw_facet_force_scaled=np.asarray(raw_forces),
                raw_facet_force_rms_scaled=math.sqrt(float(np.average(np.asarray(raw_forces)**2, weights=edge_lengths))),
                raw_facet_force_max_scaled=float(max(raw_forces)),
                fitted_angle_available=all(spheres[i]['available'] for i in pair))
            if record['fitted_angle_available']:
                points = (a[:, None, :]+((nodes+1)/2)[None, :, None]*(b-a)[:, None, :]).reshape((-1, 3))
                length_weights = (edge_lengths[:, None]*(weights/2)[None, :]).ravel()
                normals = [points-spheres[i]['center'] for i in pair]
                normals = [normal/np.linalg.norm(normal, axis=1)[:, None] for normal in normals]
                angles = np.arccos(np.clip(-np.sum(normals[0]*normals[1], axis=1), -1, 1))
                mean = float(np.average(angles, weights=length_weights))
                record.update(mean=mean,
                    rms_spread=math.sqrt(float(np.average((angles-mean)**2, weights=length_weights))),
                    quadrature_order=8)
            rims[pair] = record
        triple_angles, triple_weights, junctions = [], [], []
        for edge, incidence in sorted(boundary_incidence.items()):
            if len(incidence) < 2:
                continue
            cells = sorted(set(i for pair, _ in incidence for i in pair))
            conormals = [_edge_conormal(vertices, edge, face) for _, face in incidence]
            angles = np.asarray([math.acos(float(np.clip(left@right, -1, 1)))
                for left, right in combinations(conormals, 2)])
            length = float(np.linalg.norm(vertices[edge[1]]-vertices[edge[0]]))
            is_triple = len(incidence) == 3 and len(cells) == 3
            junctions.append(dict(edge=np.asarray(edge), interface_pairs=np.asarray([pair for pair, _ in incidence]),
                cells=np.asarray(cells), length=length, angles=angles,
                interface_force_norm_scaled=float(np.linalg.norm(np.sum(conormals, axis=0))),
                is_three_cell_triple_line=is_triple))
            if is_triple:
                triple_angles.extend(angles); triple_weights.extend([length]*len(angles))
        free = [faces for faces in self.free_faces if len(faces)]
        centroid = moments = axis_ratio = None
        if free:
            points, area_weights = _triangle_quadrature(vertices, np.vstack(free))
            centroid = np.average(points, axis=0, weights=area_weights); local = points-centroid
            moments = np.linalg.eigvalsh(np.einsum('i,ij,ik->jk', area_weights, local, local)/area_weights.sum())
            axis_ratio = math.sqrt(float(moments[-1]/moments[0])) if moments[0] > 0 else None
        return dict(spheres=spheres, planes=planes, fitted_rim_angles=rims, interface_junctions=junctions,
            triple_angles=np.asarray(triple_angles), triple_angle_weights=np.asarray(triple_weights),
            envelope_centroid=centroid, envelope_moment_eigenvalues=moments, envelope_axis_ratio=axis_ratio,
            self_intersection_checked=False, shape_projection=False)

    def reference_readout(self, vertices, q=None):
        """Compare geometric observations to the equal-cell stationary reference.

        The reference applies only to four equal-volume mutually contacting
        cells. It supplies comparison targets, never fit or motion constraints.
        No intersections, minimum character or stability are certified here.
        """
        vertices = self._vertices(vertices)
        if self.n_cells != 4 or len(self.interface_faces_by_pair) != 6 or not np.allclose(self.target_volumes, self.target_volumes[0], atol=0, rtol=1e-13):
            raise ValueError('Reference readout requires four equal-volume mutually contacting cells')
        q = self.gamma_contact/(2*self.gamma_medium) if q is None else q
        reference = tetrahedral_reference(q, float(self.target_volumes[0]), self.gamma_medium)
        observations = self.shape_readout(vertices)
        spheres, planes, rim_angles = (observations[key] for key in ('spheres', 'planes', 'fitted_rim_angles'))
        if not all(sphere['available'] for sphere in spheres):
            raise ValueError('Reference comparison requires four determined free-surface sphere fits')
        if len(rim_angles) != 6 or not all(rim['fitted_angle_available'] for rim in rim_angles.values()):
            raise ValueError('Reference comparison requires six fitted free contact rims')
        triple_angles, triple_weights = observations['triple_angles'], observations['triple_angle_weights']
        if not len(triple_angles):
            raise ValueError('Reference topology requires internal triple-line edges')
        areas = np.asarray([_triangle_quadrature(vertices, faces)[1].sum() for faces in self.free_faces])
        radius = reference['radius']
        return dict(observations, reference=reference,
            free_area_relative=float(np.max(abs(areas/reference['free_area_per_cell']-1))),
            interface_area_relative=max(abs(value['area']/reference['interface_area_per_pair']-1) for value in planes.values()),
            total_energy_relative=abs(self.energy_gradient(vertices)[0]/reference['total_energy']-1),
            sphere_radius_relative=max(abs(value['radius']/radius-1) for value in spheres),
            sphere_rms_scaled=max(value['rms']/radius for value in spheres),
            sphere_facet_radial_rms_scaled=max(value['facet_radial_rms']/radius for value in spheres),
            interface_planarity_rms_scaled=max(value['rms']/radius for value in planes.values()),
            fitted_young_angle_absolute=max(abs(value['mean']-reference['young_angle']) for value in rim_angles.values()),
            raw_facet_rim_force_rms_scaled=max(value['raw_facet_force_rms_scaled'] for value in rim_angles.values()),
            triple_angle_rms=math.sqrt(float(np.average((triple_angles-reference['triple_angle'])**2, weights=triple_weights))),
            reference_stability_proved=False)
