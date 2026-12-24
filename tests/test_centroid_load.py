import numpy as np
import pytest

from embryo.centroid_load import centroid_separation, centroid_z, volume_moment


def _icosphere(center=(0., 0., 0.), r=1., level=2):
    t = (1+5**.5)/2
    v = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
         (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    f = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    v = [np.array(p, float)/np.linalg.norm(p) for p in v]
    for _ in range(level):
        cache, nf = {}, []
        def mid(i, j):
            k = (min(i, j), max(i, j))
            if k not in cache:
                p = v[i]+v[j]; v.append(p/np.linalg.norm(p)); cache[k] = len(v)-1
            return cache[k]
        for a, b, c in f:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            nf += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        f = nf
    return np.asarray(v)*r+np.asarray(center), np.asarray(f)


def test_sphere_centroid_and_volume():
    x, f = _icosphere(center=(0.3, -0.2, 1.7), r=0.8)
    V, M, _, _ = volume_moment(x, f)
    assert V > 0
    assert M/V == pytest.approx(1.7, abs=1e-12)  # symmetric polyhedron about its center


def test_gradient_matches_finite_difference():
    rng = np.random.default_rng(5)
    x, f = _icosphere(center=(0, 0, .4), level=1)
    x = x+.05*rng.standard_normal(x.shape)
    z, g = centroid_z(x, f)
    d = rng.standard_normal(x.shape)
    h = 1e-6
    fd = (centroid_z(x+h*d, f)[0]-centroid_z(x-h*d, f)[0])/(2*h)
    assert np.sum(g*d) == pytest.approx(fd, rel=1e-7, abs=1e-10)


def test_rigid_translation_and_inplane_sliding():
    x, f = _icosphere(level=1)
    z, g = centroid_z(x, f)
    # rigid z translation moves the centroid one-for-one
    assert np.sum(g[:, 2]) == pytest.approx(1.0, abs=1e-12)
    assert np.allclose(g.sum(axis=0)[:2], 0, atol=1e-12)
    # a flat-faced box: in-plane motion of a face-interior vertex does not change q
    box = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
                    [.5, .5, 1.]])
    top = [(4, 5, 8), (5, 6, 8), (6, 7, 8), (7, 4, 8)]
    faces = np.array([(0, 2, 1), (0, 3, 2), (0, 1, 5), (0, 5, 4), (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6),
                      (3, 0, 4), (3, 4, 7)]+top)
    zb, gb = centroid_z(box, faces)
    assert zb == pytest.approx(0.5, abs=1e-12)
    assert np.allclose(gb[8, :2], 0, atol=1e-12)


def test_separation_of_two_shells():
    a, fa = _icosphere(center=(0, 0, 1), level=1)
    b, fb = _icosphere(center=(0, 0, -1), level=1)
    x = np.vstack([a, b])
    q, g = centroid_separation(x, [fa, fb+len(a)])
    assert q == pytest.approx(2.0, abs=1e-12)
    assert np.sum(g[:len(a), 2]) == pytest.approx(1.0) and np.sum(g[len(a):, 2]) == pytest.approx(-1.0)
