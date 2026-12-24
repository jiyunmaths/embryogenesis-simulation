"""Volume-centroid axial load for the shared-shape gap doublet.

The previous load coordinate q = b:x (mean z of each cell's exclusive
vertices) depends on how vertices are distributed over the surface, so
tangential vertex sliding changes q at no energy cost and the loaded doublet
has no resting state (docs/load_release_relaxation_assessment.md). Here the
load coordinate is geometric:

    q(x, g) = zbar_0(x) - zbar_1(x) + g,   zbar_k = (integral of z dV) / V_k

computed exactly for each closed, outward-oriented triangulated shell. In the
open phase each shell translates rigidly by +-g/2, so dq/dg = 1 exactly.
Moving a vertex within the plane of a flat patch leaves the polyhedron, hence
q, unchanged; on curved patches tangential moves change q only through the
change of the polyhedral surface itself. Uncalibrated model units.
"""
from __future__ import annotations

import numpy as np

from embryo.deformable_gap_contact import SharedShapeGap


def volume_moment(x, faces):
    """Return V, Mz = integral z dV, and their gradients (n, 3)."""
    x = np.asarray(x, dtype=float)
    f = np.asarray(faces, dtype=int)
    a, b, c = x[f[:, 0]], x[f[:, 1]], x[f[:, 2]]
    V = float(np.einsum('ij,ij->', a, np.cross(b, c))/6)
    gV = np.zeros_like(x)
    np.add.at(gV, f[:, 0], np.cross(b, c)/6)
    np.add.at(gV, f[:, 1], np.cross(c, a)/6)
    np.add.at(gV, f[:, 2], np.cross(a, b)/6)
    # integral z dV = 1/2 * closed integral z^2 n_z dA; per triangle
    # (Nz/2) * (1/6)(za^2+zb^2+zc^2+za zb+zb zc+zc za) with Nz = 2 * projected area
    Nz = (b[:, 0]-a[:, 0])*(c[:, 1]-a[:, 1])-(b[:, 1]-a[:, 1])*(c[:, 0]-a[:, 0])
    za, zb, zc = a[:, 2], b[:, 2], c[:, 2]
    S = za*za+zb*zb+zc*zc+za*zb+zb*zc+zc*za
    M = float(np.sum(Nz*S)/24)
    gM = np.zeros_like(x)
    np.add.at(gM, f[:, 0], np.c_[(b[:, 1]-c[:, 1])*S, (c[:, 0]-b[:, 0])*S, Nz*(2*za+zb+zc)]/24)
    np.add.at(gM, f[:, 1], np.c_[(c[:, 1]-a[:, 1])*S, (a[:, 0]-c[:, 0])*S, Nz*(2*zb+zc+za)]/24)
    np.add.at(gM, f[:, 2], np.c_[(a[:, 1]-b[:, 1])*S, (b[:, 0]-a[:, 0])*S, Nz*(2*zc+za+zb)]/24)
    return V, M, gV, gM


def centroid_z(x, faces):
    """Volume-centroid z of one closed shell and its gradient."""
    V, M, gV, gM = volume_moment(x, faces)
    if not V > 0:
        raise FloatingPointError('shell volume must be positive (outward orientation)')
    return M/V, (gM*V-M*gV)/V**2


def centroid_separation(x, cell_faces):
    """q_c = zbar_0 - zbar_1 and its gradient for the bonded shared mesh."""
    z0, g0 = centroid_z(x, cell_faces[0])
    z1, g1 = centroid_z(x, cell_faces[1])
    return z0-z1, g0-g1


class CentroidLoadGap(SharedShapeGap):
    """SharedShapeGap with the load applied to the centroid coordinate.

    Energy, metric, constraints and the open-phase geometry are inherited
    unchanged; only the generalized load direction b(x) = d q_c / d x is
    re-evaluated at each solve. The work of a step is F * (delta q_c + delta g).
    """

    def __init__(self, model, gap_drag_length=.2, depth=.1):
        super().__init__(model, np.zeros_like(model.initial_vertices), gap_drag_length, depth)

    def load_coordinate(self, x, gap=0.):
        return centroid_separation(x, self.model.cell_faces)[0]+float(gap)

    def solve(self, x, gap, force, bonded):
        self.b = centroid_separation(x, self.model.cell_faces)[1]
        return super().solve(x, gap, force, bonded)
