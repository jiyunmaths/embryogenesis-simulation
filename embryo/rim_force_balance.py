"""Saved-state force balance at contact rims of the free four-cell complex.

Independent of the mechanics modules: topology, vertex classes, the constrained
discrete force and three rim estimators are rebuilt from vertices and faces.

* ``one_facet`` reproduces the parent's raw facet readout: per rim edge, the
  tension-weighted sum of the in-plane conormals of the single triangle on each
  of the three patches meeting at that edge.
* ``quadratic`` replaces each single-triangle conormal by the conormal of a
  local quadratic height field fitted to that patch near the edge.
* ``discrete`` is the actual constrained force at rim vertices (area gradient
  minus volume-pressure terms, with the mobility metric's multipliers), divided
  by the vertex's rim dual length.

Velocity is split into a reparameterization part (tangent to the surface at
patch interiors, along the curve at rims/triple lines) and the remainder.
Junction velocities are kept whole. Nothing here advances time.
"""
from __future__ import annotations
import math
from collections import defaultdict
import numpy as np

CLASSES = ('free_interior', 'interface_interior', 'rim', 'triple_line', 'outer_junction', 'quadruple')


def canonical(face):
    return tuple(sorted(int(i) for i in face))


def topology(cell_faces):
    """Free patches per cell and interfaces per ordered pair from face ownership."""
    owners = defaultdict(list)
    for cell, faces in enumerate(cell_faces):
        for face in np.asarray(faces, dtype=int):
            owners[canonical(face)].append((cell, tuple(int(i) for i in face)))
    free = [[] for _ in cell_faces]
    interfaces = defaultdict(list)
    for key, incidence in owners.items():
        if len(incidence) == 1:
            free[incidence[0][0]].append(incidence[0][1])
        elif len(incidence) == 2:
            (a, fa), (b, _) = sorted(incidence)
            interfaces[(a, b)].append(fa)
        else:
            raise ValueError('Non-manifold triangle')
    patches = {('free', i): np.asarray(f, dtype=int).reshape(-1, 3) for i, f in enumerate(free)}
    patches.update({('interface', pair): np.asarray(f, dtype=int).reshape(-1, 3) for pair, f in sorted(interfaces.items())})
    return patches


def boundary_edges(faces):
    count, adjacent = defaultdict(int), {}
    for face in faces:
        for k in range(3):
            edge = tuple(sorted((int(face[k]), int(face[(k+1) % 3]))))
            count[edge] += 1
            adjacent[edge] = tuple(int(i) for i in face)
    return {edge: adjacent[edge] for edge, c in count.items() if c == 1}


def classify(patches, n_vertices):
    """Vertex classes from patch membership and patch-boundary membership."""
    member = [set() for _ in range(n_vertices)]
    on_boundary = [set() for _ in range(n_vertices)]
    for key, faces in patches.items():
        for v in np.unique(faces):
            member[v].add(key)
        for edge in boundary_edges(faces):
            for v in edge:
                on_boundary[v].add(key)
    classes = np.empty(n_vertices, dtype=object)
    for v in range(n_vertices):
        n_free = sum(1 for k in member[v] if k[0] == 'free')
        n_int = sum(1 for k in member[v] if k[0] == 'interface')
        if not on_boundary[v]:
            classes[v] = 'free_interior' if n_free else 'interface_interior'
        elif n_free == 0:
            classes[v] = 'quadruple' if n_int >= 6 else 'triple_line'
        elif n_free == 2 and n_int == 1:
            classes[v] = 'rim'
        elif n_free == 3:
            classes[v] = 'outer_junction'
        else:
            raise ValueError(f'Unexpected vertex membership at {v}: {n_free} free, {n_int} interfaces')
    return classes


def rim_edges(patches):
    """Edges on one interface boundary and two free-patch boundaries, with their three triangles."""
    free_boundaries = {k: boundary_edges(f) for k, f in patches.items() if k[0] == 'free'}
    result = {}
    for key, faces in patches.items():
        if key[0] != 'interface':
            continue
        a, b = key[1]
        for edge, face in boundary_edges(faces).items():
            if edge in free_boundaries[('free', a)] and edge in free_boundaries[('free', b)]:
                result[edge] = dict(pair=key[1], interface=face,
                    free=(free_boundaries[('free', a)][edge], free_boundaries[('free', b)][edge]),
                    patches=(('free', a), ('free', b), key))
    return result


def curve_edges(patches, classes):
    """Boundary edges joining two curve vertices: rims and internal triple lines."""
    edges = set()
    for faces in patches.values():
        edges.update(boundary_edges(faces))
    curve = {'rim', 'triple_line', 'outer_junction', 'quadruple'}
    return sorted(e for e in edges if classes[e[0]] in curve and classes[e[1]] in curve)


def facet_conormal(x, edge, face):
    """Unit in-plane direction perpendicular to ``edge``, pointing into ``face``."""
    p, q = x[edge[0]], x[edge[1]]
    tangent = (q-p)/np.linalg.norm(q-p)
    third = next(i for i in face if i not in edge)
    d = x[third]-(p+q)/2
    d = d-(d@tangent)*tangent
    return d/np.linalg.norm(d)


def area_gradient(x, faces):
    a, b, c = (x[faces[:, i]] for i in range(3))
    cross = np.cross(b-a, c-a)
    norm = np.linalg.norm(cross, axis=1)
    n = cross/norm[:, None]
    g = np.zeros_like(x)
    for i, local in enumerate((np.cross(b-c, n)/2, np.cross(c-a, n)/2, np.cross(a-b, n)/2)):
        np.add.at(g, faces[:, i], local)
    return norm/2, g


def volume_gradient(x, faces):
    a, b, c = (x[faces[:, i]] for i in range(3))
    g = np.zeros_like(x)
    for i, local in enumerate((np.cross(b, c), np.cross(c, a), np.cross(a, b))):
        np.add.at(g, faces[:, i], local/6)
    return float(np.sum(a*np.cross(b, c))/6), g


def constrained_force(x, cell_faces, patches, gamma_medium, gamma_contact):
    """Residual r = dE - sum p_k dV_k with areal-metric multipliers, as in the mechanics."""
    physical = np.vstack(list(patches.values()))
    masses = np.zeros(len(x))
    areas, _ = area_gradient(x, physical)
    np.add.at(masses, physical.ravel(), np.repeat(areas/3, 3))
    gradient = np.zeros_like(x)
    energy = 0.
    for key, faces in patches.items():
        gamma = gamma_medium if key[0] == 'free' else gamma_contact
        a, g = area_gradient(x, faces)
        gradient += gamma*g
        energy += gamma*a.sum()
    vols, vgrads = zip(*(volume_gradient(x, np.asarray(f, dtype=int)) for f in cell_faces))
    vgrads = np.asarray(vgrads)
    w = 1/masses
    gram = np.einsum('kij,lij,i->kl', vgrads, vgrads, w)
    load = np.einsum('kij,ij,i->k', vgrads, gradient, w)
    p = np.linalg.solve(gram, load)
    residual = gradient-np.einsum('k,kij->ij', p, vgrads)
    return dict(residual=residual, masses=masses, pressures=p, energy=energy, volumes=np.asarray(vols))


def vertex_normals(x, patches, n_vertices):
    normals = np.zeros((n_vertices, 3))
    for faces in patches.values():
        a, b, c = (x[faces[:, i]] for i in range(3))
        cross = np.cross(b-a, c-a)
        for i in range(3):
            # orientation differs between patches; only interior vertices use these
            np.add.at(normals, faces[:, i], cross)
    norm = np.linalg.norm(normals, axis=1)
    return normals/np.where(norm > 0, norm, 1)[:, None]


def curve_tangents(x, edges, n_vertices):
    neighbours = defaultdict(list)
    for a, b in edges:
        neighbours[a].append(b); neighbours[b].append(a)
    tangents = np.zeros((n_vertices, 3))
    for v, nb in neighbours.items():
        if len(nb) == 2:
            t = x[nb[1]]-x[nb[0]]
            tangents[v] = t/np.linalg.norm(t)
    return tangents


def split_velocity(x, velocity, patches, classes):
    """Reparameterization (tangential) and remaining parts of a vertex velocity field."""
    n = len(x)
    normals = vertex_normals(x, patches, n)
    tangents = curve_tangents(x, curve_edges(patches, classes), n)
    remaining = np.zeros_like(velocity)
    for v in range(n):
        c = classes[v]
        if c in ('free_interior', 'interface_interior'):
            remaining[v] = (velocity[v]@normals[v])*normals[v]
        elif c in ('rim', 'triple_line'):
            remaining[v] = velocity[v]-(velocity[v]@tangents[v])*tangents[v]
        else:
            remaining[v] = velocity[v]
    return remaining, velocity-remaining


def _rings(faces, seeds, depth):
    adjacency = defaultdict(set)
    for f in faces:
        for i in range(3):
            adjacency[int(f[i])].update(int(j) for j in f if j != f[i])
    found, frontier = set(seeds), set(seeds)
    for _ in range(depth):
        frontier = {j for i in frontier for j in adjacency[i]}-found
        found |= frontier
    return np.asarray(sorted(found), dtype=int)


def quadratic_conormal(x, edge, face, patch_faces, depth=2):
    """Conormal at the rim-edge midpoint from a quadratic height fit to the patch."""
    p, q = x[edge[0]], x[edge[1]]
    m = (p+q)/2
    e1 = (q-p)/np.linalg.norm(q-p)
    ids = _rings(patch_faces, edge, depth)
    local = [f for f in patch_faces if any(int(i) in edge for i in f)]
    n0 = np.zeros(3)
    for f in local:
        a, b, c = x[f[0]], x[f[1]], x[f[2]]
        cr = np.cross(b-a, c-a)
        n0 += cr if cr@n0 >= 0 else -cr
    n0 -= (n0@e1)*e1
    n0 /= np.linalg.norm(n0)
    e2 = np.cross(n0, e1)
    d = x[ids]-m
    u, w, h = d@e1, d@e2, d@n0
    design = np.column_stack((np.ones_like(u), u, w, u*u, u*w, w*w))
    if len(ids) < 8 or np.linalg.matrix_rank(design) < 6:
        raise ValueError('Too few points for the quadratic rim fit')
    coefficient = np.linalg.lstsq(design, h, rcond=None)[0]
    tu = e1+coefficient[1]*n0
    tw = e2+coefficient[2]*n0
    conormal = tw-(tw@tu)/(tu@tu)*tu
    conormal /= np.linalg.norm(conormal)
    third = next(i for i in face if i not in edge)
    if conormal@(x[third]-m) < 0:
        conormal = -conormal
    return conormal


def rim_estimators(x, patches, gamma_medium, gamma_contact, depth=2):
    """Per-rim edge-length-weighted RMS of the one-facet and quadratic residuals / gamma_medium."""
    rims = rim_edges(patches)
    per_pair = defaultdict(lambda: dict(lengths=[], one=[], quad=[]))
    for edge, rec in rims.items():
        tensions = (gamma_medium, gamma_medium, gamma_contact)
        faces = (*rec['free'], rec['interface'])
        one = sum(t*facet_conormal(x, edge, f) for t, f in zip(tensions, faces))
        quad = sum(t*quadratic_conormal(x, edge, f, patches[k], depth) for t, f, k in zip(tensions, faces, rec['patches']))
        s = per_pair[rec['pair']]
        s['lengths'].append(float(np.linalg.norm(x[edge[1]]-x[edge[0]])))
        s['one'].append(float(np.linalg.norm(one))/gamma_medium)
        s['quad'].append(float(np.linalg.norm(quad))/gamma_medium)
    out = {}
    for pair, s in sorted(per_pair.items()):
        L = np.asarray(s['lengths'])
        out[pair] = dict(edges=len(L),
            one_facet_rms=math.sqrt(float(np.average(np.square(s['one']), weights=L))),
            quadratic_rms=math.sqrt(float(np.average(np.square(s['quad']), weights=L))),
            one_facet_max=float(max(s['one'])), quadratic_max=float(max(s['quad'])))
    return out


def rim_dual_lengths(x, patches, classes):
    rims = rim_edges(patches)
    dual = np.zeros(len(x))
    for a, b in rims:
        length = float(np.linalg.norm(x[b]-x[a]))
        dual[a] += length/2; dual[b] += length/2
    return dual


def snapshot(x, cell_faces, gamma_medium, gamma_contact, mobility, reference_length, depth=2):
    """Every registered observable for one saved state."""
    patches = topology(cell_faces)
    classes = classify(patches, len(x))
    force = constrained_force(x, cell_faces, patches, gamma_medium, gamma_contact)
    r, m = force['residual'], force['masses']
    velocity = -mobility*r/m[:, None]
    remaining, tangential = split_velocity(x, velocity, patches, classes)
    weight = m/m.sum()
    rms = lambda v: math.sqrt(float(np.sum(weight[:, None]*v*v)))
    dual = rim_dual_lengths(x, patches, classes)
    rim_ids = np.flatnonzero(classes == 'rim')
    discrete = np.linalg.norm(r[rim_ids], axis=1)/dual[rim_ids]/gamma_medium
    by_class = {}
    for c in CLASSES:
        ids = np.flatnonzero(classes == c)
        if len(ids):
            by_class[c] = dict(count=int(len(ids)),
                force_per_area_rms=math.sqrt(float(np.average(np.sum((r[ids]/m[ids, None])**2, axis=1), weights=m[ids]))),
                remaining_speed_max_over_L=float(np.max(np.linalg.norm(remaining[ids], axis=1))/reference_length))
    estimators = rim_estimators(x, patches, gamma_medium, gamma_contact, depth)
    return dict(
        rms_speed_over_L=rms(velocity)/reference_length,
        remaining_rms_speed_over_L=rms(remaining)/reference_length,
        tangential_rms_speed_over_L=rms(tangential)/reference_length,
        discrete_rim_force_rms=math.sqrt(float(np.average(discrete**2, weights=dual[rim_ids]))),
        discrete_rim_force_max=float(discrete.max()),
        one_facet_rim_rms_max=max(v['one_facet_rms'] for v in estimators.values()),
        quadratic_rim_rms_max=max(v['quadratic_rms'] for v in estimators.values()),
        rims=estimators, classes=by_class, pressures=force['pressures'].tolist(),
        energy=force['energy'], volumes=force['volumes'].tolist())
