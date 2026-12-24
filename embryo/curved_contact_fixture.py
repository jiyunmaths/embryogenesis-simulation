"""Manufactured curved doublets with prescribed separation, not mechanics.

Two widely separated doublets provide four closed cells.  A doublet consists
of equal-volume spheres clipped at their midplane, with a common disk when
they overlap.  Separation is an external input, not the result of a force law;
the exact geometry is a reference for testing event and transport machinery.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq


def doublet_reference(separation: float, volume: float = 4 * math.pi / 3) -> dict:
    """Exact continuum geometry. Tangency has deliberately unresolved topology."""
    d, volume = float(separation), float(volume)
    if not math.isfinite(d) or d <= 0 or not math.isfinite(volume) or volume <= 0:
        raise ValueError('separation and volume must be positive and finite')
    r0 = (3 * volume / (4 * math.pi)) ** (1 / 3)
    if d == 2 * r0:
        return dict(status='unresolved_tangency', separation=d, radius=r0,
                    contact_area=None, gap=0., volume=volume)
    if d > 2 * r0:
        return dict(status='gap', separation=d, radius=r0, contact_area=0.,
                    gap=d - 2 * r0, volume=volume)

    def cell_volume(r):
        h = r - d / 2
        return 4 * math.pi * r ** 3 / 3 - math.pi * h * h * (r - h / 3)

    radius = brentq(lambda r: cell_volume(r) - volume, r0, r0 * 2 ** (1 / 3),
                    xtol=5e-15, rtol=4 * np.finfo(float).eps)
    area_squared = (radius - d / 2) * (radius + d / 2)
    if area_squared <= 0:
        # A positive-area state that roundoff cannot represent is not a gap.
        return dict(status='unresolved_precision', separation=d, radius=radius,
                    contact_area=None, gap=None, volume=volume)
    return dict(status='contact', separation=d, radius=radius,
                contact_area=math.pi * area_squared, gap=0., volume=volume)


def four_cell_fixture(separation: float, *, control_separation: float = 1.5,
                      subdivisions: int = 12, volume: float = 4 * math.pi / 3) -> dict:
    """Build closed triangle meshes and exact references for two doublets.

    Azimuth count is 2*subdivisions.  Shared disk triangles occur once in
    ``interface_faces`` and with opposite orientation in the two cell shells.
    The doublets are translated apart; no connection between them is inferred.
    Tangency is reported as unresolved rather than assigned a discrete edge.
    """
    if isinstance(subdivisions, bool) or not isinstance(subdivisions, int) or subdivisions < 3:
        raise ValueError('subdivisions must be an integer >= 3')
    refs = [doublet_reference(separation, volume), doublet_reference(control_separation, volume)]
    if any(ref['status'].startswith('unresolved') for ref in refs):
        return dict(status='unresolved', references=refs, prescribed_motion=True)

    vertices, cell_faces, interfaces = [], [], {}
    n = subdivisions
    azimuths = 2 * math.pi * np.arange(2 * n) / (2 * n)
    # The prescribed spacing is scaled to keep the two tissue components apart
    # even when their volumes are not the default. Cell centers are at y=0, 8r0.
    spacing = 8 * (3 * float(volume) / (4 * math.pi)) ** (1 / 3)

    def vertex(point):
        vertices.append(np.asarray(point, dtype=float))
        return len(vertices) - 1

    def oriented(face, outward):
        a, b, c = (vertices[i] for i in face)
        normal = np.cross(b - a, c - a)
        sign = float(np.dot(normal, outward))
        if sign == 0 or not math.isfinite(sign):
            raise FloatingPointError('degenerate manufactured triangle')
        return face if sign > 0 else [face[0], face[2], face[1]]

    for pair_index, ref in enumerate(refs):
        y0 = pair_index * spacing
        d, r = ref['separation'], ref['radius']
        contact = ref['status'] == 'contact'
        theta0 = math.acos(min(1., d / (2 * r))) if contact else 0.
        if contact:
            rad = math.sqrt(ref['contact_area'] / math.pi)
            shared_ring = [vertex([0., y0 + rad * math.cos(a), rad * math.sin(a)]) for a in azimuths]
            disk_center = vertex([0., y0, 0.])
            disk = [oriented([disk_center, shared_ring[k], shared_ring[(k + 1) % (2 * n)]],
                             np.array([1., 0., 0.])) for k in range(2 * n)]
            interfaces[(2 * pair_index, 2 * pair_index + 1)] = np.asarray(disk, dtype=int)

        for side in (-1, 1):
            center = np.array([side * d / 2, y0, 0.])
            toward = -side
            faces = []

            def sphere_face(face):
                outward = sum((vertices[i] for i in face), np.zeros(3)) / 3 - center
                faces.append(oriented(face, outward))

            rings = []
            if contact:
                rings.append(shared_ring)
            else:
                first_pole = vertex(center + np.array([toward * r, 0., 0.]))
            # n intervals in polar angle; theta=pi is a single pole.
            for j in range(1, n):
                theta = theta0 + (math.pi - theta0) * j / n
                rings.append([vertex(center + np.array([toward * r * math.cos(theta),
                                  r * math.sin(theta) * math.cos(a), r * math.sin(theta) * math.sin(a)]))
                              for a in azimuths])
            last_pole = vertex(center + np.array([-toward * r, 0., 0.]))
            if not contact:
                for k in range(2 * n):
                    sphere_face([first_pole, rings[0][k], rings[0][(k + 1) % (2 * n)]])
            for first, second in zip(rings[:-1], rings[1:]):
                for k in range(2 * n):
                    q = (k + 1) % (2 * n)
                    sphere_face([first[k], second[k], second[q]])
                    sphere_face([first[k], second[q], first[q]])
            for k in range(2 * n):
                sphere_face([rings[-1][k], last_pole, rings[-1][(k + 1) % (2 * n)]])
            if contact:
                faces.extend(disk if side == -1 else [[f[0], f[2], f[1]] for f in disk])
            cell_faces.append(np.asarray(faces, dtype=int))

    return dict(status='resolved', vertices=np.asarray(vertices), cell_faces=cell_faces,
                interface_faces=interfaces, references=refs, subdivisions=n,
                prescribed_motion=True, tissue_spacing=spacing)


def mesh_readout(fixture: dict) -> dict:
    """Compute signed shell volumes and physical shared-triangle areas."""
    if fixture['status'] != 'resolved':
        raise ValueError('unresolved geometry has no mesh readout')
    vertices = fixture['vertices']
    volumes = []
    for faces in fixture['cell_faces']:
        p = vertices[faces]
        volumes.append(float(np.einsum('ij,ij->i', p[:, 0], np.cross(p[:, 1], p[:, 2])).sum() / 6))
    areas = {}
    for pair, faces in fixture['interface_faces'].items():
        p = vertices[faces]
        areas[pair] = float(np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum() / 2)
    return dict(volumes=np.asarray(volumes), interface_areas=areas)
