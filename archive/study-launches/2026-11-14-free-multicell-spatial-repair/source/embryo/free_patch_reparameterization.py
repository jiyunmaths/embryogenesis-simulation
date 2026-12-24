"""Bounded zero-time ALE candidate for free-patch interior samples.

The physical energy, four volume constraints, mobility and physical velocity
are unchanged. This is a representation map, never a physical step. Shared
interfaces and every patch boundary stay bitwise fixed, including during its
restricted volume-only retraction. Its finite energy/geometry defects must be
accounted separately from physical dissipation. No fitted shape is used.
"""
from __future__ import annotations

from collections import defaultdict

import numpy as np


def area_gradient(vertices, faces):
    x = np.asarray(vertices, float); f = np.asarray(faces, int)
    a, b, c = (x[f[:, i]] for i in range(3))
    cross = np.cross(b-a, c-a); norm = np.linalg.norm(cross, axis=1)
    if np.any(norm <= 0) or not np.isfinite(norm).all():
        raise ValueError('Positive finite triangles required')
    normal = cross/norm[:, None]; gradient = np.zeros_like(x)
    for i, local in enumerate((np.cross(b-c, normal), np.cross(c-a, normal), np.cross(a-b, normal))):
        np.add.at(gradient, f[:, i], local/2)
    return norm/2, gradient


def volume_gradient(vertices, faces):
    x = np.asarray(vertices, float); f = np.asarray(faces, int)
    a, b, c = (x[f[:, i]] for i in range(3)); gradient = np.zeros_like(x)
    for i, local in enumerate((np.cross(b, c), np.cross(c, a), np.cross(a, b))):
        np.add.at(gradient, f[:, i], local/6)
    return float(np.sum(a*np.cross(b, c))/6), gradient


def edge_faces(faces):
    result = defaultdict(list)
    for face in np.asarray(faces, int):
        for a, b in zip(face, np.roll(face, -1)):
            result[tuple(sorted((int(a), int(b))))].append(face)
    if any(len(adjacent) > 2 for adjacent in result.values()):
        raise ValueError('Every individual physical patch must be edge-manifold')
    return dict(result)


def conormal(vertices, edge, face):
    x = np.asarray(vertices); a, b = x[list(edge)]
    length = float(np.linalg.norm(b-a))
    if length <= 0: raise ValueError('Positive edge required')
    tangent = (b-a)/length; third = next(int(i) for i in face if i not in edge)
    inward = x[third]-(a+b)/2; inward -= (inward@tangent)*tangent
    norm = np.linalg.norm(inward)
    if norm <= 0: raise ValueError('Nondegenerate adjacent triangle required')
    return inward/norm, length


def mechanics(vertices, cells, free_faces, interfaces, gamma_medium=1., gamma_contact=1.2, mobility=.05):
    """Independent literal gradient, original areal metric and four-volume KKT."""
    x = np.asarray(vertices, float); gradient = np.zeros_like(x); mass = np.zeros(len(x)); energy = 0.
    for faces, gamma in [(f, gamma_medium) for f in free_faces]+[(f, gamma_contact) for f in interfaces.values()]:
        if not len(faces): continue
        areas, g = area_gradient(x, faces); gradient += gamma*g; energy += gamma*areas.sum()
        for k in range(3): np.add.at(mass, np.asarray(faces)[:, k], areas/3)
    if np.any(mass <= 0): raise ValueError('Positive physical area mass required')
    values = [volume_gradient(x, faces) for faces in cells]
    volumes = np.asarray([v for v, _ in values]); vg = np.asarray([g for _, g in values])
    flat = vg.reshape(len(cells), -1); inverse = np.repeat(1/mass, 3)
    gram = (flat*inverse)@flat.T
    pressure = np.linalg.solve(gram, (flat*inverse)@gradient.ravel())
    pressure_gradient = np.einsum('k,kij->ij', pressure, vg)
    residual = gradient-pressure_gradient; velocity = -mobility*residual/mass[:, None]
    dissipation = float(np.sum(mass[:, None]*velocity**2)/mobility)
    return dict(energy=float(energy), gradient=gradient, mass=mass, volumes=volumes,
                volume_gradients=vg, pressure=pressure, pressure_gradient=pressure_gradient,
                residual=residual, velocity=velocity, dissipation=dissipation,
                volume_rate=np.einsum('kij,ij->k', vg, velocity))


def rim_balance(vertices, free_faces, interfaces, gamma_medium=1., gamma_contact=1.2):
    """Reconstruct strong edge forces and their exact weak boundary loads.

    The complete surface gradient is the sum of boundary-edge conormal loads
    and internal crease loads. The pressure contribution is separate. A raw
    facet Young residual alone is not this complete variational residual.
    """
    x = np.asarray(vertices); maps = [edge_faces(f) for f in free_faces]
    rim_edges = {}; rows = []
    for pair, faces in sorted(interfaces.items()):
        shared = edge_faces(faces)
        rim = {e for e, adj in shared.items() if len(adj) == 1 and
               e in maps[pair[0]] and len(maps[pair[0]][e]) == 1 and
               e in maps[pair[1]] and len(maps[pair[1]][e]) == 1}
        lengths, forces = [], []
        for edge in sorted(rim):
            force = np.zeros(3)
            for face, gamma in ((maps[pair[0]][edge][0], gamma_medium),
                                (maps[pair[1]][edge][0], gamma_medium), (shared[edge][0], gamma_contact)):
                direction, length = conormal(x, edge, face); force += gamma*direction
            lengths.append(length); forces.append(force)
            rim_edges[edge] = force
        if lengths:
            w, f = np.asarray(lengths), np.asarray(forces)
            rows.append(dict(pair=list(pair), raw_facet_rms=float(np.sqrt(np.average(np.sum(f*f, axis=1), weights=w)))/gamma_medium,
                             edge_count=len(w), length=float(w.sum())))
    loads = {name: np.zeros_like(x) for name in ('contact_rim', 'other_boundary', 'interior_crease')}
    for faces, gamma in [(f, gamma_medium) for f in free_faces]+[(f, gamma_contact) for f in interfaces.values()]:
        for edge, adjacent in edge_faces(faces).items():
            kind = ('contact_rim' if edge in rim_edges else 'other_boundary') if len(adjacent) == 1 else 'interior_crease'
            for face in adjacent:
                inward, length = conormal(x, edge, face)
                for vertex in edge: loads[kind][vertex] -= .5*gamma*length*inward
    return dict(pairs=rows, maximum_raw_facet_rms=max((r['raw_facet_rms'] for r in rows), default=0.),
                contact_rim_edges=np.asarray(sorted(rim_edges), int).reshape(-1, 2), loads=loads)


def patch_samples(faces):
    f = np.asarray(faces, int); edges = edge_faces(f)
    boundary = np.unique([i for edge, adjacent in edges.items() if len(adjacent) == 1 for i in edge])
    interior = np.setdiff1d(np.unique(f), boundary)
    rows = []
    for i in interior:
        incident = f[np.any(f == i, axis=1)]
        rows.append((int(i), np.setdiff1d(np.unique(incident), [i]), incident))
    return interior, np.asarray(boundary, int), rows


def closest_facet(point, triangles):
    """Euclidean closest point on actual old triangles, never a fitted sphere."""
    tri = np.asarray(triangles, float); a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    ab, ac, ap = b-a, c-a, point-a
    aa = np.einsum('ij,ij->i', ab, ab); bb = np.einsum('ij,ij->i', ab, ac); cc = np.einsum('ij,ij->i', ac, ac)
    pa = np.einsum('ij,ij->i', ap, ab); pc = np.einsum('ij,ij->i', ap, ac); determinant = aa*cc-bb*bb
    if np.any(determinant <= 0): raise ValueError('Nondegenerate old triangles required')
    u = (cc*pa-bb*pc)/determinant; v = (aa*pc-bb*pa)/determinant
    plane = a+u[:, None]*ab+v[:, None]*ac
    candidates = [plane]; distances = [np.where((u >= 0)&(v >= 0)&(u+v <= 1), np.sum((plane-point)**2, axis=1), np.inf)]
    for left, right in ((a, b), (b, c), (c, a)):
        edge = right-left; parameter = np.clip(np.einsum('ij,ij->i', point-left, edge)/np.sum(edge*edge, axis=1), 0., 1.)
        value = left+parameter[:, None]*edge; candidates.append(value); distances.append(np.sum((value-point)**2, axis=1))
    index = int(np.argmin(np.concatenate(distances)))
    return np.concatenate(candidates)[index].copy()


def retract_free_volumes(vertices, cells, allowed, target, tolerance=2e-13, maximum_iterations=10):
    """Volume-only Newton projection restricted to free-patch interior samples."""
    x = np.asarray(vertices, float).copy(); allowed = np.asarray(allowed, int); target = np.asarray(target)
    if not len(allowed): raise ValueError('Free interior samples required for volume correction')
    for iteration in range(maximum_iterations+1):
        pairs = [volume_gradient(x, f) for f in cells]; volumes = np.asarray([v for v, _ in pairs]); error = volumes-target
        relative = float(np.max(abs(error)/target))
        if relative <= tolerance: return x, dict(iterations=iteration, relative_volume_error=relative)
        if iteration == maximum_iterations: break
        gradient = np.asarray([g[allowed].ravel() for _, g in pairs]); gram = gradient@gradient.T
        if np.linalg.cond(gram) > 1e8: raise FloatingPointError('Ill-conditioned restricted volume projection')
        displacement = -(gradient.T@np.linalg.solve(gram, error)).reshape(-1, 3)
        accepted = False
        for halving in range(13):
            trial = x.copy(); trial[allowed] += displacement/(2**halving)
            vv = np.asarray([volume_gradient(trial, f)[0] for f in cells])
            if float(np.max(abs(vv-target)/target)) < relative:
                x = trial; accepted = True; break
        if not accepted: raise FloatingPointError('Restricted volume Newton backtracking exhausted')
    raise FloatingPointError('Restricted volume-only projection budget exhausted')


def candidate_map(vertices, cells, free_faces, reference_length, strength, trust_coefficient=.01, target_volumes=None):
    """One declared current-facet ALE map; no time advance or physical force.

    The unscaled trust radius is0.01*h_max**2/L, giving a geometric consistency
    bound that vanishes under spatial refinement. Strength scales the proposal
    before nearest-facet projection; every tested strength starts from the same
    original snapshot. All interface and boundary coordinates remain fixed.
    """
    x = np.asarray(vertices, float).copy(); L = float(reference_length)
    if not np.isfinite([L, strength, trust_coefficient]).all() or L <= 0 or not 0 < strength <= 1 or trust_coefficient <= 0:
        raise ValueError('Positive fixed reference length, strength and trust coefficient required')
    rows = [row for f in free_faces for row in patch_samples(f)[2]]
    allowed = np.asarray([row[0] for row in rows], int)
    if len(np.unique(allowed)) != len(allowed): raise ValueError('Free interiors must belong to exactly one patch')
    faces = np.vstack(free_faces); edges = np.vstack((faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]))
    h = float(np.max(np.linalg.norm(x[edges[:, 0]]-x[edges[:, 1]], axis=1))); radius = trust_coefficient*h*h/L
    raw = x.copy()
    for i, neighbors, incident in rows:
        delta = np.mean(x[neighbors], axis=0)-x[i]; length = float(np.linalg.norm(delta))
        if length > radius: delta *= radius/length
        raw[i] = closest_facet(x[i]+strength*delta, x[incident])
    target = np.asarray([volume_gradient(x, f)[0] for f in cells]) if target_volumes is None else np.asarray(target_volumes)
    corrected, projection = retract_free_volumes(raw, cells, allowed, target)
    fixed = np.setdiff1d(np.arange(len(x)), allowed)
    if not np.array_equal(raw[fixed], x[fixed]) or not np.array_equal(corrected[fixed], x[fixed]):
        raise AssertionError('ALE map moved a rim, junction or shared interface')
    # Equal face connectivity supplies an explicit barycentric correspondence:
    # every point moves <=maxvertex displacement, a two-sided Hausdorff bound.
    displacement = np.linalg.norm(corrected-x, axis=1)
    return corrected, dict(strength=float(strength), trust_coefficient=float(trust_coefficient),
        mesh_h=h, raw_vertices=raw, free_interior_ids=allowed, fixed_ids=fixed,
        hausdorff_upper_bound=float(displacement.max()),
        raw_maximum_displacement=float(np.linalg.norm(raw-x, axis=1).max()),
        volume_projection_maximum_displacement=float(np.linalg.norm(corrected-raw, axis=1).max()),
        fixed_coordinates_exact=True, projection=projection, physical_elapsed_time=0., physical_steps=0,
        physical_force_law_changed=False, physical_tangential_velocity_deleted=False,
        energy_jump_is_numerical_representation_defect=True)
