"""Free-vertex surface-energy mechanics for one bonded, fixed-topology doublet.

All three coordinates of every vertex are mechanical degrees of freedom.
Cell surfaces share actual vertex IDs and triangles at their bonded interface;
the interface contributes to energy and areal friction exactly once. No cap,
plane, symmetry, contact-angle or axis projection enters the dynamics.

The diagonal friction metric is incident physical triangle area / 3 per vertex.
Overdamped energy descent is projected onto two signed-volume constraints in
this metric. A Newton correction enforces those same volume constraints after
each explicit step. Backtracking and volume corrections are reported rather
than concealed as shape fitting. Mesh quality guards do not remesh, nucleate
contacts, change topology or repair self intersections. Nonlocal embeddedness
must be audited separately; positive signed volume alone does not prove it.
"""

from __future__ import annotations

import math
from numbers import Real

import numpy as np


class VertexIntegrationError(FloatingPointError):
    """Operational failure with the last valid mesh and completed audit trail."""

    def __init__(self, message, partial_result):
        super().__init__(message)
        self.partial_result = partial_result


class _VertexStepError(FloatingPointError):
    def __init__(self, message, attempts):
        super().__init__(message)
        self.attempts = attempts


def _positive(value, name):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise ValueError(f"{name} must be a positive finite number")
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be a positive finite number")
    return value


def _integer(value, name, minimum=0):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)) or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return int(value)


def _faces(value, n_vertices, name):
    faces = np.asarray(value)
    if faces.ndim != 2 or faces.shape[1] != 3 or not np.issubdtype(faces.dtype, np.integer):
        raise ValueError(f"{name} must contain integer triangles")
    faces = faces.astype(np.int64, copy=True)
    if not len(faces) or np.min(faces) < 0 or np.max(faces) >= n_vertices:
        raise ValueError(f"{name} contains missing or invalid vertex indices")
    if np.any(np.diff(np.sort(faces, axis=1), axis=1) == 0):
        raise ValueError(f"{name} contains repeated vertices in a triangle")
    if len(np.unique(np.sort(faces, axis=1), axis=0)) != len(faces):
        raise ValueError(f"{name} contains duplicate triangles")
    return faces


def _closed_oriented(faces):
    edges = np.concatenate((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
    _, inverse, count = np.unique(np.sort(edges, axis=1), axis=0, return_inverse=True, return_counts=True)
    signs = np.where(edges[:, 0] < edges[:, 1], 1, -1)
    if not np.all(count == 2) or not np.all(np.bincount(inverse, weights=signs) == 0):
        return False
    adjacency = {}
    for left, right in edges:
        adjacency.setdefault(int(left), set()).add(int(right))
        adjacency.setdefault(int(right), set()).add(int(left))
    visited, stack = set(), [int(faces[0, 0])]
    while stack:
        vertex = stack.pop()
        if vertex not in visited:
            visited.add(vertex)
            stack.extend(adjacency[vertex]-visited)
    return len(visited) == len(adjacency)


def triangle_areas_gradients(vertices, faces):
    """Exact Euclidean triangle areas and coordinate gradient of their sum."""
    triangles = vertices[faces]
    ab, ac = triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0]
    crosses = np.cross(ab, ac)
    lengths = np.linalg.norm(crosses, axis=1)
    if np.any(lengths <= 0) or not np.all(np.isfinite(lengths)):
        raise FloatingPointError("degenerate or nonfinite triangle")
    normals = crosses/lengths[:, None]
    gradients = np.empty_like(triangles)
    gradients[:, 1] = np.cross(ac, normals)/2
    gradients[:, 2] = np.cross(normals, ab)/2
    gradients[:, 0] = -gradients[:, 1]-gradients[:, 2]
    total_gradient = np.zeros_like(vertices)
    np.add.at(total_gradient, faces.ravel(), gradients.reshape((-1, 3)))
    return lengths/2, total_gradient


def signed_volume_gradient(vertices, faces):
    """Signed volume and exact gradient for one closed, oriented cell."""
    triangles = vertices[faces]
    a, b, c = triangles[:, 0], triangles[:, 1], triangles[:, 2]
    volume = np.einsum('ij,ij->i', a, np.cross(b, c)).sum()/6
    gradient = np.zeros_like(vertices)
    np.add.at(gradient, faces[:, 0], np.cross(b, c)/6)
    np.add.at(gradient, faces[:, 1], np.cross(c, a)/6)
    np.add.at(gradient, faces[:, 2], np.cross(a, b)/6)
    return float(volume), gradient


class VertexDoublet:
    """Two closed triangular cell surfaces with a fixed bonded shared patch."""

    def __init__(self, vertices, cell_faces, interface_faces, gamma_medium=1.0,
                 gamma_contact=1.2, mobility=0.05, target_volumes=None,
                 volume_tolerance=2e-13, minimum_triangle_quality=0.05,
                 minimum_area_scaled=1e-10, minimum_edge_scaled=1e-8,
                 maximum_backtracks=12, maximum_newton_iterations=10,
                 maximum_newton_backtracks=12, armijo=1e-4):
        self.initial_vertices = np.asarray(vertices, dtype=float).copy()
        if self.initial_vertices.ndim != 2 or self.initial_vertices.shape[1] != 3 or not np.all(np.isfinite(self.initial_vertices)):
            raise ValueError("vertices must be a finite Nx3 array")
        n = len(self.initial_vertices)
        if not isinstance(cell_faces, (list, tuple)) or len(cell_faces) != 2:
            raise ValueError("exactly two closed cell face lists are required")
        self.cell_faces = [_faces(faces, n, f"cell_faces[{i}]") for i, faces in enumerate(cell_faces)]
        if not all(_closed_oriented(faces) for faces in self.cell_faces):
            raise ValueError("each cell must be a connected, closed, consistently oriented mesh")
        self.interface_faces = _faces(interface_faces, n, "interface_faces")
        keys = [set(map(tuple, np.sort(faces, axis=1))) for faces in self.cell_faces]
        patch_keys = set(map(tuple, np.sort(self.interface_faces, axis=1)))
        if keys[0] & keys[1] != patch_keys:
            raise ValueError("shared triangles must match exactly the declared bonded interface")
        self.free_faces = [faces[np.array([tuple(sorted(face)) not in patch_keys for face in faces])]
                           for faces in self.cell_faces]
        self.physical_faces = np.vstack((*self.free_faces, self.interface_faces))
        if len(np.unique(self.physical_faces)) != n:
            raise ValueError("all supplied vertices must belong to the physical surface")
        self.gamma_medium = _positive(gamma_medium, "gamma_medium")
        self.gamma_contact = _positive(gamma_contact, "gamma_contact")
        self.mobility = _positive(mobility, "mobility")
        self.volume_tolerance = _positive(volume_tolerance, "volume_tolerance")
        self.minimum_triangle_quality = _positive(minimum_triangle_quality, "minimum_triangle_quality")
        self.minimum_area_scaled = _positive(minimum_area_scaled, "minimum_area_scaled")
        self.minimum_edge_scaled = _positive(minimum_edge_scaled, "minimum_edge_scaled")
        self.maximum_backtracks = _integer(maximum_backtracks, "maximum_backtracks")
        self.maximum_newton_iterations = _integer(maximum_newton_iterations, "maximum_newton_iterations", 1)
        self.maximum_newton_backtracks = _integer(maximum_newton_backtracks, "maximum_newton_backtracks")
        self.armijo = _positive(armijo, "armijo")
        if self.armijo >= 1:
            raise ValueError("armijo must be less than one")
        volumes, _ = self.volumes_and_gradients(self.initial_vertices)
        if np.any(volumes <= 0):
            raise ValueError("both cell meshes must have positive outward signed volume")
        self.target_volumes = volumes.copy() if target_volumes is None else np.asarray(target_volumes, dtype=float).copy()
        if self.target_volumes.shape != (2,) or not np.all(np.isfinite(self.target_volumes)) or np.any(self.target_volumes <= 0):
            raise ValueError("target_volumes requires two positive finite volumes")
        self.reference_length = (3*float(np.mean(self.target_volumes))/(4*math.pi))**(1/3)
        self._edge_faces = self._contact_edges()
        quality = self.quality(self.initial_vertices)
        if not quality["passed"]:
            raise ValueError(f"initial mesh fails declared quality guards: {quality}")

    @classmethod
    def from_cap_mesh(cls, mesh, target_volume=4*math.pi/3, **kwargs):
        """Use cap meshes only as initial geometry, merging exact shared IDs.

        One common uniform scale sets each initially equal cell's mesh volume
        to target_volume. Subsequent mechanics never reads the cap model.
        """
        if not isinstance(mesh, dict) or len(mesh.get("cells", [])) != 2:
            raise ValueError("a pair of closed cell meshes is required")
        target_volume = _positive(target_volume, "target_volume")
        merged, lookup, remapped = [], {}, []
        for cell in mesh["cells"]:
            mapping = []
            for vertex in np.asarray(cell["vertices"], dtype=float):
                key = tuple(vertex)
                if key not in lookup:
                    lookup[key] = len(merged)
                    merged.append(vertex.copy())
                mapping.append(lookup[key])
            remapped.append(np.asarray(mapping, dtype=int)[np.asarray(cell["faces"], dtype=int)])
        patch = mesh["shared_patch"]
        try:
            patch_mapping = np.asarray([lookup[tuple(v)] for v in patch["vertices"]], dtype=int)
        except KeyError as error:
            raise ValueError("shared patch vertices must exactly match closed cell vertices") from error
        interface = patch_mapping[np.asarray(patch["upper_faces"], dtype=int)]
        vertices = np.asarray(merged, dtype=float)
        volumes = np.asarray([signed_volume_gradient(vertices, faces)[0] for faces in remapped])
        if np.any(volumes <= 0) or not np.allclose(volumes, volumes[0], rtol=1e-12, atol=0):
            raise ValueError("cap initializer requires equal positive mesh volumes")
        vertices *= (target_volume/float(volumes.mean()))**(1/3)
        return cls(vertices, remapped, interface, target_volumes=[target_volume]*2, **kwargs)

    def _vertices(self, vertices):
        vertices = np.asarray(vertices, dtype=float)
        if vertices.shape != self.initial_vertices.shape or not np.all(np.isfinite(vertices)):
            raise ValueError("vertices must match the model's finite Nx3 coordinate array")
        return vertices

    def perturb_vertices(self, epsilon=0.08, interface_bump=0.04):
        """Registered initial-condition perturbation, followed by volume-only correction.

        This initializer stretches x/y with determinant one, then displaces the
        sole interior shared-patch vertex by ``interface_bump*reference_length``
        along positive world z. It imposes no constraint during later dynamics.
        The actual shared vertex is moved in both cell surfaces at once.
        """
        if isinstance(epsilon, (bool, np.bool_)) or not isinstance(epsilon, Real) or not math.isfinite(epsilon) or epsilon <= -1:
            raise ValueError("epsilon must be finite and greater than -1")
        if isinstance(interface_bump, (bool, np.bool_)) or not isinstance(interface_bump, Real) or not math.isfinite(interface_bump):
            raise ValueError("interface_bump must be finite")
        vertices = self.initial_vertices.copy()
        vertices[:, 0] *= 1+float(epsilon)
        vertices[:, 1] /= 1+float(epsilon)
        boundary = np.unique(self._edge_faces[0])
        interior = np.setdiff1d(np.unique(self.interface_faces), boundary)
        if len(interior) != 1:
            raise ValueError("this perturbation requires exactly one shared interior interface vertex")
        vertices[interior[0], 2] += float(interface_bump)*self.reference_length
        result, record = self.retract_volumes(vertices)
        record.update(epsilon=float(epsilon), interface_bump=float(interface_bump),
                      shared_interior_vertex=int(interior[0]))
        return result, record

    def energy_gradient(self, vertices):
        vertices = self._vertices(vertices)
        energy, gradient = 0.0, np.zeros_like(vertices)
        surfaces = [(faces, self.gamma_medium) for faces in self.free_faces]
        surfaces.append((self.interface_faces, self.gamma_contact))
        for faces, tension in surfaces:
            areas, local_gradient = triangle_areas_gradients(vertices, faces)
            energy += tension*float(areas.sum())
            gradient += tension*local_gradient
        return energy, gradient

    def volumes_and_gradients(self, vertices):
        vertices = self._vertices(vertices)
        values = [signed_volume_gradient(vertices, faces) for faces in self.cell_faces]
        return np.asarray([value[0] for value in values]), np.asarray([value[1] for value in values])

    def metric_weights(self, vertices):
        vertices = self._vertices(vertices)
        triangles = vertices[self.physical_faces]
        areas = np.linalg.norm(np.cross(triangles[:, 1]-triangles[:, 0],
                                       triangles[:, 2]-triangles[:, 0]), axis=1)/2
        masses = np.zeros(len(vertices))
        np.add.at(masses, self.physical_faces.ravel(), np.repeat(areas/3, 3))
        if np.any(masses <= 0) or not np.all(np.isfinite(masses)):
            raise FloatingPointError("all physical vertices require positive finite areal friction")
        return masses

    def velocity(self, vertices):
        """Areal-metric gradient descent tangent to both volume constraints."""
        vertices = self._vertices(vertices)
        energy, gradient = self.energy_gradient(vertices)
        volumes, volume_gradients = self.volumes_and_gradients(vertices)
        masses = self.metric_weights(vertices)
        weights = 1/masses
        gram = np.einsum('kij,lij,i->kl', volume_gradients, volume_gradients, weights)
        load = np.einsum('kij,ij,i->k', volume_gradients, gradient, weights)
        multipliers = np.linalg.solve(gram, load)
        residual = gradient-np.einsum('k,kij->ij', multipliers, volume_gradients)
        velocity = -self.mobility*weights[:, None]*residual
        dissipation = float(np.sum(velocity*velocity/weights[:, None])/self.mobility)
        volume_rate = np.einsum('kij,ij->k', volume_gradients, velocity)
        return velocity, dict(energy=energy, volumes=volumes, multipliers=multipliers,
                              dissipation_rate=dissipation,
                              energy_rate=float(np.sum(gradient*velocity)),
                              maximum_volume_rate=float(np.max(np.abs(volume_rate))),
                              maximum_speed=float(np.max(np.linalg.norm(velocity, axis=1))),
                              rms_speed=float(np.sqrt(np.sum(masses[:, None]*velocity*velocity)/masses.sum())),
                              projected_force_rms=float(np.sqrt(np.sum(masses[:, None]*velocity*velocity)/masses.sum())/self.mobility),
                              minimum_dual_area=float(masses.min()),
                              kkt_residual=float(np.max(np.abs(residual+masses[:, None]*velocity/self.mobility))),
                              gram_condition=float(np.linalg.cond(gram)))

    def quality(self, vertices):
        vertices = self._vertices(vertices)
        triangles = vertices[self.physical_faces]
        lengths_squared = np.stack([np.sum((triangles[:, k]-triangles[:, (k+1) % 3])**2, axis=1)
                                    for k in range(3)], axis=1)
        areas = np.linalg.norm(np.cross(triangles[:, 1]-triangles[:, 0],
                                       triangles[:, 2]-triangles[:, 0]), axis=1)/2
        denominator = lengths_squared.sum(axis=1)
        qualities = np.divide(4*math.sqrt(3)*areas, denominator,
                              out=np.zeros_like(areas), where=denominator > 0)
        volumes = np.asarray([signed_volume_gradient(vertices, faces)[0] for faces in self.cell_faces])
        record = dict(minimum_triangle_quality=float(qualities.min()),
                      minimum_area_scaled=float(areas.min()/self.reference_length**2),
                      minimum_edge_scaled=float(np.sqrt(lengths_squared.min())/self.reference_length),
                      positive_signed_volumes=bool(np.all(volumes > 0)),
                      self_intersection_checked=False)
        record["passed"] = bool(all(math.isfinite(record[key]) for key in
                                    ("minimum_triangle_quality", "minimum_area_scaled", "minimum_edge_scaled"))
                                and record["minimum_triangle_quality"] >= self.minimum_triangle_quality
                                and record["minimum_area_scaled"] >= self.minimum_area_scaled
                                and record["minimum_edge_scaled"] >= self.minimum_edge_scaled
                                and record["positive_signed_volumes"])
        return record

    def retract_volumes(self, vertices):
        """Weighted Newton correction of only the two volume constraints."""
        start = self._vertices(vertices)
        if not self.quality(start)["passed"]:
            raise FloatingPointError("volume retraction starts from a mesh that fails declared quality guards")
        result = start.copy()
        backtracks = 0
        for iteration in range(self.maximum_newton_iterations+1):
            volumes, gradients = self.volumes_and_gradients(result)
            residual = volumes-self.target_volumes
            error = float(np.max(np.abs(residual)/self.target_volumes))
            if error <= self.volume_tolerance:
                return result, dict(newton_iterations=iteration, newton_backtracks=backtracks,
                                    maximum_volume_relative_error=error,
                                    correction_norm=float(np.linalg.norm(result-start)),
                                    maximum_vertex_correction=float(np.max(np.linalg.norm(result-start, axis=1))))
            if iteration == self.maximum_newton_iterations:
                break
            weights = 1/self.metric_weights(result)
            gram = np.einsum('kij,lij,i->kl', gradients, gradients, weights)
            correction = -weights[:, None]*np.einsum('k,kij->ij', np.linalg.solve(gram, residual), gradients)
            accepted = False
            for trial in range(self.maximum_newton_backtracks+1):
                candidate = result+correction/(2**trial)
                if self.quality(candidate)["passed"]:
                    next_volumes, _ = self.volumes_and_gradients(candidate)
                    next_error = float(np.max(np.abs(next_volumes-self.target_volumes)/self.target_volumes))
                    if next_error < error:
                        result, accepted = candidate, True
                        backtracks += trial
                        break
            if not accepted:
                raise FloatingPointError("volume-only Newton retraction failed bounded quality/backtracking guards")
        raise FloatingPointError("volume-only Newton retraction exceeded its iteration budget")

    def step(self, vertices, dt):
        """One explicit constrained step, returning its actual accepted dt."""
        vertices = self._vertices(vertices)
        dt = _positive(dt, "dt")
        if not self.quality(vertices)["passed"]:
            raise FloatingPointError("step starts from a mesh that fails declared quality guards")
        initial_volumes, _ = self.volumes_and_gradients(vertices)
        if np.max(abs(initial_volumes-self.target_volumes)/self.target_volumes) > self.volume_tolerance:
            raise ValueError("step must start on the declared volume constraints")
        velocity, before = self.velocity(vertices)
        old_triangles = vertices[self.physical_faces]
        old_cross = np.cross(old_triangles[:, 1]-old_triangles[:, 0],
                             old_triangles[:, 2]-old_triangles[:, 0])
        last_failure = "energy decrease"
        attempts = []
        for backtrack in range(self.maximum_backtracks+1):
            actual_dt = dt/(2**backtrack)
            predictor = vertices+actual_dt*velocity
            attempt = dict(dt=actual_dt, accepted=False, reason="pending",
                           newton_iterations=-1, newton_backtracks=-1,
                           minimum_triangle_quality=-1.0, energy=-1.0)
            try:
                predictor_quality = self.quality(predictor)
                attempt["minimum_triangle_quality"] = predictor_quality["minimum_triangle_quality"]
                if not predictor_quality["passed"]:
                    last_failure = "predictor quality"
                    attempt["reason"] = last_failure
                    attempts.append(attempt)
                    continue
                candidate, projection = self.retract_volumes(predictor)
                attempt.update(newton_iterations=projection["newton_iterations"],
                               newton_backtracks=projection["newton_backtracks"])
                triangles = candidate[self.physical_faces]
                new_cross = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
                if np.any(np.einsum('ij,ij->i', old_cross, new_cross) <= 0):
                    last_failure = "more than 90 degrees face rotation in one step"
                    attempt["reason"] = last_failure
                    attempts.append(attempt)
                    continue
                energy, _ = self.energy_gradient(candidate)
                attempt["energy"] = energy
                tolerance = 128*np.finfo(float).eps*max(1, abs(before["energy"]))
                if energy > before["energy"]-self.armijo*actual_dt*before["dissipation_rate"]+tolerance:
                    last_failure = "energy decrease"
                    attempt["reason"] = last_failure
                    attempts.append(attempt)
                    continue
                after_volumes, _ = self.volumes_and_gradients(candidate)
                quality = self.quality(candidate)
                attempt.update(accepted=True, reason="accepted",
                               minimum_triangle_quality=quality["minimum_triangle_quality"])
                attempts.append(attempt)
                return candidate, dict(requested_dt=dt, accepted_dt=actual_dt,
                    backtracks=backtrack, energy_before=before["energy"], energy_after=energy,
                    energy_change=energy-before["energy"], dissipation_rate=before["dissipation_rate"],
                    maximum_speed=before["maximum_speed"], maximum_volume_rate=before["maximum_volume_rate"],
                    rms_speed=before["rms_speed"], projected_force_rms=before["projected_force_rms"],
                    minimum_dual_area=before["minimum_dual_area"], kkt_residual=before["kkt_residual"],
                    gram_condition=before["gram_condition"],
                    volume0=float(after_volumes[0]), volume1=float(after_volumes[1]),
                    maximum_volume_relative_error=float(np.max(abs(after_volumes-self.target_volumes)/self.target_volumes)),
                    minimum_triangle_quality=quality["minimum_triangle_quality"],
                    minimum_area_scaled=quality["minimum_area_scaled"],
                    minimum_edge_scaled=quality["minimum_edge_scaled"],
                    volume_correction_norm=projection["correction_norm"],
                    maximum_vertex_volume_correction=projection["maximum_vertex_correction"],
                    maximum_vertex_volume_correction_scaled=projection["maximum_vertex_correction"]/self.reference_length,
                    newton_iterations=projection["newton_iterations"],
                    newton_backtracks=projection["newton_backtracks"],
                    radius_or_shape_clipping_count=0, attempts=attempts)
            except (FloatingPointError, np.linalg.LinAlgError) as error:
                last_failure = str(error)
                attempt["reason"] = last_failure
                attempts.append(attempt)
        raise _VertexStepError(f"constrained vertex step exhausted backtracking: {last_failure}", attempts)

    def integrate(self, duration, dt, initial_vertices=None, sample_interval=0.25,
                  store_internal=False, maximum_steps=200000):
        """Run one trajectory with reported adaptive substeps and fixed observations.

        Each sample clock is an explicit step endpoint. The supplied dt is a
        ceiling; every actual accepted interval and every correction are saved.
        Integration is never extended automatically if relaxation is slow.
        """
        duration, dt = _positive(duration, "duration"), _positive(dt, "dt")
        sample_interval = _positive(sample_interval, "sample_interval")
        maximum_steps = _integer(maximum_steps, "maximum_steps", 1)
        count = round(duration/sample_interval)
        if count < 1 or not math.isclose(count*sample_interval, duration, rel_tol=1e-12, abs_tol=0):
            raise ValueError("duration must be an integer number of sample intervals")
        vertices = self.initial_vertices.copy() if initial_vertices is None else self._vertices(initial_vertices).copy()
        volumes, _ = self.volumes_and_gradients(vertices)
        if np.max(abs(volumes-self.target_volumes)/self.target_volumes) > self.volume_tolerance:
            raise ValueError("initial_vertices must satisfy target volumes; call retract_volumes explicitly")
        times = np.linspace(0, duration, count+1)
        samples, internal_times, sample_indices, diagnostics = [vertices.copy()], [0.0], [0], []
        attempt_log = []
        internals = [vertices.copy()] if store_internal else None
        clock = 0.0

        def result(complete, error=None):
            records = ({key: np.asarray([record[key] for record in diagnostics]) for key in diagnostics[0]}
                       if diagnostics else {})
            attempts = ({key: np.asarray([record[key] for record in attempt_log]) for key in attempt_log[0]}
                        if attempt_log else {})
            payload = dict(times=times[:len(samples)], states=np.asarray(samples),
                           final_vertices=vertices.copy(), final_time=float(clock),
                           internal_times=np.asarray(internal_times),
                           sample_indices=np.asarray(sample_indices, dtype=int),
                           diagnostics=records, attempt_diagnostics=attempts, complete=complete,
                           metric="lumped unique physical triangle area / 3 per vertex; interface counted once",
                           self_intersection_checked=False, topology_changes=0, cap_or_symmetry_projection=False)
            if store_internal:
                payload["internal_states"] = np.asarray(internals)
            if error is not None:
                payload["error"] = error
            return payload

        try:
            for target in times[1:]:
                while clock < target:
                    if len(diagnostics) >= maximum_steps:
                        raise FloatingPointError("vertex trajectory exceeded its declared maximum step budget")
                    requested = min(dt, float(target-clock))
                    try:
                        candidate, record = self.step(vertices, requested)
                    except _VertexStepError as error:
                        for attempt in error.attempts:
                            attempt_log.append(dict(step=len(diagnostics), time=clock, **attempt))
                        raise
                    for attempt in record.pop("attempts"):
                        attempt_log.append(dict(step=len(diagnostics), time=clock, **attempt))
                    new_clock = clock+record["accepted_dt"]
                    if not new_clock > clock:
                        raise FloatingPointError("accepted vertex timestep cannot advance the clock")
                    if record["accepted_dt"] == target-clock:
                        new_clock = float(target)
                    vertices, clock = candidate, new_clock
                    diagnostics.append(record)
                    internal_times.append(clock)
                    if store_internal:
                        internals.append(vertices.copy())
                samples.append(vertices.copy())
                sample_indices.append(len(internal_times)-1)
        except (FloatingPointError, ValueError, np.linalg.LinAlgError) as error:
            message = f"{type(error).__name__}: {error}"
            raise VertexIntegrationError(message, result(False, message)) from error
        return result(True)

    def _contact_edges(self):
        edges = {}
        for face in self.interface_faces:
            for k in range(3):
                edge = tuple(sorted((int(face[k]), int(face[(k+1) % 3]))))
                edges[edge] = edges.get(edge, 0)+1
        boundary = [edge for edge, count in edges.items() if count == 1]
        if not boundary:
            raise ValueError("bonded interface must have a contact-line boundary")
        adjacent = []
        for edge in boundary:
            pair = []
            for faces in self.free_faces:
                found = np.flatnonzero(np.sum(np.isin(faces, edge), axis=1) == 2)
                if len(found) != 1:
                    raise ValueError("each interface boundary edge requires one free face per cell")
                pair.append(faces[found[0]])
            adjacent.append(pair)
        return np.asarray(boundary, dtype=int), np.asarray(adjacent, dtype=int)

    def geometry(self, vertices):
        """Mesh readouts, including facet-based contact-line opening angles."""
        vertices = self._vertices(vertices)
        energy, _ = self.energy_gradient(vertices)
        volumes, _ = self.volumes_and_gradients(vertices)
        free_areas = np.asarray([triangle_areas_gradients(vertices, faces)[0].sum() for faces in self.free_faces])
        interface_area = float(triangle_areas_gradients(vertices, self.interface_faces)[0].sum())
        edges, adjacent = self._edge_faces
        triangles = vertices[adjacent]
        normals = np.cross(triangles[:, :, 1]-triangles[:, :, 0], triangles[:, :, 2]-triangles[:, :, 0])
        normals /= np.linalg.norm(normals, axis=2)[:, :, None]
        # Clamp only a normalized dot-product readout, never coordinates/forces.
        opening = np.arccos(np.clip(-np.einsum('ij,ij->i', normals[:, 0], normals[:, 1]), -1, 1))
        edge_lengths = np.linalg.norm(vertices[edges[:, 0]]-vertices[edges[:, 1]], axis=1)
        mean_angle = float(np.average(opening, weights=edge_lengths))
        angle_std = float(np.sqrt(np.average((opening-mean_angle)**2, weights=edge_lengths)))
        rim_vertices = vertices[np.unique(edges)]
        covariance = np.cov(rim_vertices, rowvar=False, bias=True)
        eigenvalues = np.linalg.eigvalsh(covariance)
        anisotropy = float((eigenvalues[2]-eigenvalues[1])/(eigenvalues[2]+eigenvalues[1]))
        patch_vertices = vertices[np.unique(self.interface_faces)]
        patch_covariance = np.cov(patch_vertices, rowvar=False, bias=True)
        planarity = float(np.sqrt(max(0, np.linalg.eigvalsh(patch_covariance)[0]))/self.reference_length)
        return dict(energy=energy, volumes=volumes, free_areas=free_areas,
                    interface_area=interface_area, equivalent_a=math.sqrt(interface_area/math.pi),
                    young_opening_angles=opening, mean_opening_angle=mean_angle,
                    std_opening_angle=angle_std, contactline_anisotropy=anisotropy,
                    interface_planarity=planarity, quality=self.quality(vertices))
