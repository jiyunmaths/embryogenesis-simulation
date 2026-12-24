"""Compiled array loops for the existing constrained surface-energy mechanics.

Only triangle arithmetic is replaced. The inherited step, volume retraction,
friction law, force projection and backtracking are unchanged. No fast-math,
parallel scatter, shape projection or relaxation shortcut is used. This is
an optional CPU implementation, not a new mechanical model.
"""
from __future__ import annotations

import importlib.util
import hashlib
import math
from pathlib import Path
import sys

import numpy as np
from numba import njit

_REFERENCE_PATH = Path(__file__).with_name("vertex_doublet.py").resolve()
_REFERENCE_SHA256 = hashlib.sha256(_REFERENCE_PATH.read_bytes()).hexdigest()
_NAME = "_vertex_mechanics_reference_"+hashlib.sha256((str(_REFERENCE_PATH)+_REFERENCE_SHA256).encode()).hexdigest()
if _NAME not in sys.modules:
    _spec = importlib.util.spec_from_file_location(_NAME, _REFERENCE_PATH)
    _reference = importlib.util.module_from_spec(_spec)
    sys.modules[_NAME] = _reference
    _spec.loader.exec_module(_reference)
else:
    _reference = sys.modules[_NAME]
VertexIntegrationError = _reference.VertexIntegrationError


@njit(nogil=True, fastmath=False)
def _surface(x, faces, free_count, gamma_medium, gamma_contact):
    gradient = np.zeros_like(x)
    energy = 0.
    for face in range(len(faces)):
        ia, ib, ic = faces[face]
        ab0, ab1, ab2 = x[ib, 0]-x[ia, 0], x[ib, 1]-x[ia, 1], x[ib, 2]-x[ia, 2]
        ac0, ac1, ac2 = x[ic, 0]-x[ia, 0], x[ic, 1]-x[ia, 1], x[ic, 2]-x[ia, 2]
        c0, c1, c2 = ab1*ac2-ab2*ac1, ab2*ac0-ab0*ac2, ab0*ac1-ab1*ac0
        norm = math.sqrt(c0*c0+c1*c1+c2*c2)
        if norm <= 0. or not math.isfinite(norm):
            raise FloatingPointError("degenerate or nonfinite triangle")
        tension = gamma_medium if face < free_count else gamma_contact
        energy += tension*norm/2
        n0, n1, n2 = c0/norm, c1/norm, c2/norm
        gb0, gb1, gb2 = (ac1*n2-ac2*n1)/2, (ac2*n0-ac0*n2)/2, (ac0*n1-ac1*n0)/2
        gc0, gc1, gc2 = (n1*ab2-n2*ab1)/2, (n2*ab0-n0*ab2)/2, (n0*ab1-n1*ab0)/2
        gradient[ia, 0] -= tension*(gb0+gc0)
        gradient[ia, 1] -= tension*(gb1+gc1)
        gradient[ia, 2] -= tension*(gb2+gc2)
        gradient[ib, 0] += tension*gb0
        gradient[ib, 1] += tension*gb1
        gradient[ib, 2] += tension*gb2
        gradient[ic, 0] += tension*gc0
        gradient[ic, 1] += tension*gc1
        gradient[ic, 2] += tension*gc2
    return energy, gradient


@njit(nogil=True, fastmath=False)
def _volume(x, faces):
    gradient = np.zeros_like(x)
    volume = 0.
    for face in faces:
        ia, ib, ic = face
        a0, a1, a2 = x[ia, 0], x[ia, 1], x[ia, 2]
        b0, b1, b2 = x[ib, 0], x[ib, 1], x[ib, 2]
        c0, c1, c2 = x[ic, 0], x[ic, 1], x[ic, 2]
        bc0, bc1, bc2 = b1*c2-b2*c1, b2*c0-b0*c2, b0*c1-b1*c0
        volume += (a0*bc0+a1*bc1+a2*bc2)/6
        gradient[ia, 0] += bc0/6
        gradient[ia, 1] += bc1/6
        gradient[ia, 2] += bc2/6
        gradient[ib, 0] += (c1*a2-c2*a1)/6
        gradient[ib, 1] += (c2*a0-c0*a2)/6
        gradient[ib, 2] += (c0*a1-c1*a0)/6
        gradient[ic, 0] += (a1*b2-a2*b1)/6
        gradient[ic, 1] += (a2*b0-a0*b2)/6
        gradient[ic, 2] += (a0*b1-a1*b0)/6
    return volume, gradient


@njit(nogil=True, fastmath=False)
def _weights(x, faces):
    masses = np.zeros(len(x))
    for face in faces:
        ia, ib, ic = face
        ab0, ab1, ab2 = x[ib, 0]-x[ia, 0], x[ib, 1]-x[ia, 1], x[ib, 2]-x[ia, 2]
        ac0, ac1, ac2 = x[ic, 0]-x[ia, 0], x[ic, 1]-x[ia, 1], x[ic, 2]-x[ia, 2]
        c0, c1, c2 = ab1*ac2-ab2*ac1, ab2*ac0-ab0*ac2, ab0*ac1-ab1*ac0
        weight = math.sqrt(c0*c0+c1*c1+c2*c2)/6
        masses[ia] += weight
        masses[ib] += weight
        masses[ic] += weight
    return masses


@njit(nogil=True, fastmath=False)
def _quality(x, faces):
    minimum_quality = math.inf
    minimum_area = math.inf
    minimum_edge_squared = math.inf
    for face in faces:
        ia, ib, ic = face
        ab0, ab1, ab2 = x[ib, 0]-x[ia, 0], x[ib, 1]-x[ia, 1], x[ib, 2]-x[ia, 2]
        ac0, ac1, ac2 = x[ic, 0]-x[ia, 0], x[ic, 1]-x[ia, 1], x[ic, 2]-x[ia, 2]
        bc0, bc1, bc2 = x[ic, 0]-x[ib, 0], x[ic, 1]-x[ib, 1], x[ic, 2]-x[ib, 2]
        c0, c1, c2 = ab1*ac2-ab2*ac1, ab2*ac0-ab0*ac2, ab0*ac1-ab1*ac0
        area = math.sqrt(c0*c0+c1*c1+c2*c2)/2
        lab, lac, lbc = ab0*ab0+ab1*ab1+ab2*ab2, ac0*ac0+ac1*ac1+ac2*ac2, bc0*bc0+bc1*bc1+bc2*bc2
        denominator = lab+lac+lbc
        q = 4*math.sqrt(3)*area/denominator if denominator > 0 else 0.
        minimum_quality = min(minimum_quality, q)
        minimum_area = min(minimum_area, area)
        minimum_edge_squared = min(minimum_edge_squared, lab, lac, lbc)
    return minimum_quality, minimum_area, math.sqrt(minimum_edge_squared)


class VertexDoublet(_reference.VertexDoublet):
    """The original vertex solver with serial compiled triangle kernels."""

    def energy_gradient(self, vertices):
        vertices = self._vertices(vertices)
        free_count = len(self.free_faces[0])+len(self.free_faces[1])
        return _surface(vertices, self.physical_faces, free_count, self.gamma_medium, self.gamma_contact)

    def volumes_and_gradients(self, vertices):
        vertices = self._vertices(vertices)
        v0, g0 = _volume(vertices, self.cell_faces[0])
        v1, g1 = _volume(vertices, self.cell_faces[1])
        return np.array([v0, v1]), np.stack((g0, g1))

    def metric_weights(self, vertices):
        masses = _weights(self._vertices(vertices), self.physical_faces)
        if np.any(masses <= 0) or not np.all(np.isfinite(masses)):
            raise FloatingPointError("all physical vertices require positive finite areal friction")
        return masses

    def quality(self, vertices):
        vertices = self._vertices(vertices)
        q, area, edge = _quality(vertices, self.physical_faces)
        volumes, _ = self.volumes_and_gradients(vertices)
        record = dict(minimum_triangle_quality=float(q),
            minimum_area_scaled=float(area/self.reference_length**2),
            minimum_edge_scaled=float(edge/self.reference_length),
            positive_signed_volumes=bool(np.all(volumes > 0)), self_intersection_checked=False)
        record["passed"] = bool(all(math.isfinite(record[key]) for key in
            ("minimum_triangle_quality", "minimum_area_scaled", "minimum_edge_scaled"))
            and q >= self.minimum_triangle_quality
            and record["minimum_area_scaled"] >= self.minimum_area_scaled
            and record["minimum_edge_scaled"] >= self.minimum_edge_scaled
            and record["positive_signed_volumes"])
        return record
