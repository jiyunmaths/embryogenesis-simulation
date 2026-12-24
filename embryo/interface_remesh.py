"""Exact in-plane reparameterization of a planar shared contact patch.

The shared-shape doublet keeps its contact patch planar. Interior patch
vertices (patch vertices not on the rim) belong only to patch faces, so moving
them within the patch plane, with the rim fixed and no triangle inverted,
leaves the patch as a point set unchanged. Patch area, both cell volumes, the
volume moments (hence the centroid load) and every free face are therefore
unchanged; only the parameterization, and with it the P1 drag metric, changes.

New interior positions solve a cotangent-Laplace problem whose weights come
from the reference (starting) patch and whose boundary values are the current
rim. Cotangent weights of a planar mesh have linear precision, so if the
current rim is an affine image of the reference rim the interior is restored
to exactly the same affine image of the reference interior.
"""
from collections import Counter

import numpy as np


def triangle_quality(x, faces):
    p = x[np.asarray(faces, dtype=int)]
    twice = np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1)
    denom = sum(np.sum((p[:, i]-p[:, (i+1) % 3])**2, axis=1) for i in range(3))
    return 2*np.sqrt(3)*twice/denom


def patch_topology(cells, patch):
    patch = np.asarray(patch, dtype=int)
    edges = Counter(tuple(sorted((int(f[i]), int(f[(i+1) % 3])))) for f in patch for i in range(3))
    if any(c > 2 for c in edges.values()):
        raise ValueError('non-manifold patch edge')
    rim = np.array(sorted({v for e, c in edges.items() if c == 1 for v in e}), dtype=int)
    if len(rim) == 0:
        raise ValueError('patch has no rim')
    verts = np.unique(patch)
    interior = np.setdiff1d(verts, rim)
    if len(interior) == 0:
        raise ValueError('patch has no interior vertex')
    keys = {tuple(sorted(map(int, f))) for f in patch}
    inner = set(interior.tolist())
    for cell in cells:
        for f in cell:
            if tuple(sorted(map(int, f))) not in keys and inner.intersection(map(int, f)):
                raise ValueError('interior patch vertex is used by a free face')
    return dict(patch=patch, vertices=verts, rim=rim, interior=interior)


def plane_frame(points):
    c = points.mean(axis=0)
    _, _, vt = np.linalg.svd(points-c)
    n = vt[2]
    return c, vt[0], vt[1], n, float(np.max(np.abs((points-c)@n)))


def cotangent_laplacian(u, faces):
    """Dense cotangent Laplacian of a planar mesh, u: (m, 2), faces in local indices."""
    m = len(u)
    L = np.zeros((m, m))
    for f in faces:
        for k in range(3):
            i, j, o = f[k], f[(k+1) % 3], f[(k+2) % 3]
            a, b = u[i]-u[o], u[j]-u[o]
            cross = abs(a[0]*b[1]-a[1]*b[0])
            if cross == 0:
                raise ValueError('degenerate reference triangle')
            w = .5*float(a@b)/cross
            L[i, j] -= w; L[j, i] -= w; L[i, i] += w; L[j, j] += w
    return L


class PlanarPatchRemesher:
    def __init__(self, reference_x, cells, patch, plane_tolerance=1e-10):
        self.topology = t = patch_topology(cells, patch)
        self.tolerance = float(plane_tolerance)
        ref = np.asarray(reference_x, dtype=float)
        pts = ref[t['vertices']]
        self.scale = float(np.sqrt(np.mean(np.sum((pts-pts.mean(axis=0))**2, axis=1))))
        c, e1, e2, n, dev = plane_frame(pts)
        if dev > self.tolerance*self.scale:
            raise ValueError(f'reference patch not planar (deviation {dev:.3e})')
        self.local = {int(v): i for i, v in enumerate(t['vertices'])}
        faces = np.vectorize(self.local.get)(t['patch'])
        u = np.c_[(pts-c)@e1, (pts-c)@e2]
        self.faces_local = faces
        self.reference_orientation = np.sign(self._signed(u, faces))
        if np.any(self.reference_orientation != self.reference_orientation[0]):
            raise ValueError('reference patch has mixed orientation')
        L = cotangent_laplacian(u, faces)
        self.I = np.array([self.local[int(v)] for v in t['interior']])
        self.B = np.array([self.local[int(v)] for v in t['rim']])
        self.L_II = L[np.ix_(self.I, self.I)]
        self.L_IB = L[np.ix_(self.I, self.B)]
        self.reference_quality = float(triangle_quality(ref, t['patch']).min())

    @staticmethod
    def _signed(u, faces):
        a, b, c = u[faces[:, 0]], u[faces[:, 1]], u[faces[:, 2]]
        return .5*((b[:, 0]-a[:, 0])*(c[:, 1]-a[:, 1])-(b[:, 1]-a[:, 1])*(c[:, 0]-a[:, 0]))

    def propose(self, x):
        """Return (new_x, report); raises if the current patch is not planar."""
        t = self.topology
        x = np.asarray(x, dtype=float)
        pts = x[t['vertices']]
        c, e1, e2, n, dev = plane_frame(pts)
        if dev > self.tolerance*self.scale:
            raise ValueError(f'current patch not planar (deviation {dev:.3e})')
        u = np.c_[(pts-c)@e1, (pts-c)@e2]
        before = self._signed(u, self.faces_local)
        # orient the current frame like the patch itself, so the check is frame independent
        sign = np.sign(np.sum(before))
        uI = np.linalg.solve(self.L_II, -self.L_IB@u[self.B])
        offsets = (pts[self.I]-c)@n
        y = x.copy()
        y[t['interior']] = c+uI[:, :1]*e1+uI[:, 1:]*e2+offsets[:, None]*n
        unew = u.copy(); unew[self.I] = uI
        after = self._signed(unew, self.faces_local)
        q0 = float(triangle_quality(x, t['patch']).min())
        q1 = float(triangle_quality(y, t['patch']).min())
        report = dict(plane_deviation=dev, quality_before=q0, quality_after=q1,
                      inverted=int(np.sum(sign*after <= 0)),
                      area_before=float(np.sum(np.abs(before))), area_after=float(np.sum(np.abs(after))),
                      maximum_displacement=float(np.max(np.linalg.norm(y-x, axis=1))))
        return y, report

    def apply_if_needed(self, x, trigger):
        """Remap when the minimum patch quality is below trigger and the remap helps."""
        q = float(triangle_quality(x, self.topology['patch']).min())
        if q >= trigger:
            return x, None
        y, report = self.propose(x)
        report['applied'] = bool(report['inverted'] == 0 and report['quality_after'] > q)
        return (y if report['applied'] else x), report
