"""Synthetic planar-disk doublet fixtures; no saved outcome data are opened."""
import numpy as np
import pytest

from embryo.centroid_load import volume_moment
from embryo.interface_remesh import PlanarPatchRemesher, patch_topology, triangle_quality


def fixture(h=.8):
    # disk patch at z=0: centre 0, inner ring 1..6 (r=.5), rim 7..18 (r=1); apexes 19 (+h), 20 (-h)
    x = [[0., 0., 0.]]
    x += [[.5*np.cos(a), .5*np.sin(a), 0.] for a in np.arange(6)*np.pi/3]
    x += [[np.cos(a), np.sin(a), 0.] for a in np.arange(12)*np.pi/6]
    x += [[0., 0., h], [0., 0., -h]]
    x = np.array(x)
    inner = lambda i: 1+i % 6
    rim = lambda k: 7+k % 12
    patch = [[0, inner(i), inner(i+1)] for i in range(6)]
    for i in range(6):
        patch += [[inner(i), rim(2*i), rim(2*i+1)], [inner(i), rim(2*i+1), rim(2*i+2)],
                  [inner(i), rim(2*i+2), inner(i+1)]]
    patch = np.array(patch)  # counter-clockwise, normal +z
    top = [[rim(k), rim(k+1), 19] for k in range(12)]
    bottom = [[rim(k+1), rim(k), 20] for k in range(12)]
    cells = [np.vstack([patch[:, ::-1], top]), np.vstack([patch, bottom])]
    return x, cells, patch


def invariants(x, cells, patch):
    out = []
    for c in cells:
        V, M, _, _ = volume_moment(x, c)
        out += [V, M]
    p = x[patch]
    out.append(np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1).sum()/2)
    return np.array(out)


def test_fixture_is_a_valid_closed_doublet():
    x, cells, patch = fixture()
    V = [volume_moment(x, c)[0] for c in cells]
    assert min(V) > 0
    t = patch_topology(cells, patch)
    assert len(t['rim']) == 12 and len(t['interior']) == 7


def test_linear_precision_restores_affine_image_of_reference():
    x0, cells, patch = fixture()
    r = PlanarPatchRemesher(x0, cells, patch)
    t = r.topology
    A = np.array([[.7*np.cos(.3), -.6*np.sin(.3)], [.7*np.sin(.3), .6*np.cos(.3)]])
    A[0, 1] += .1
    shift = np.array([.05, -.02])
    x = x0.copy()
    for v in t['rim']:
        x[v, :2] = A@x0[v, :2]+shift
    rng = np.random.default_rng(3)
    x[t['interior'], :2] += .05*rng.standard_normal((len(t['interior']), 2))
    y, rep = r.propose(x)
    expected = x0[t['interior'], :2]@A.T+shift
    np.testing.assert_allclose(y[t['interior'], :2], expected, rtol=0, atol=1e-13)
    assert rep['inverted'] == 0


def test_remap_leaves_volumes_moments_and_areas_unchanged():
    x0, cells, patch = fixture()
    r = PlanarPatchRemesher(x0, cells, patch)
    x = x0.copy()
    rng = np.random.default_rng(5)
    x[r.topology['interior'], :2] += .04*rng.standard_normal((7, 2))
    rim = r.topology['rim']
    x[rim, :2] *= .8  # shrink the contact; apexes untouched
    y, rep = r.propose(x)
    assert rep['inverted'] == 0
    np.testing.assert_allclose(invariants(y, cells, patch), invariants(x, cells, patch), rtol=0, atol=2e-15)
    # free faces contain no interior vertex, so they are untouched
    moved = np.flatnonzero(np.any(y != x, axis=1))
    assert set(moved) <= set(r.topology['interior'].tolist())


def test_tilted_patch_is_frame_independent():
    x0, cells, patch = fixture()
    a, b = .7, -.4
    R = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]]) @ \
        np.array([[np.cos(b), 0, np.sin(b)], [0, 1, 0], [-np.sin(b), 0, np.cos(b)]])
    xr = x0@R.T+np.array([.3, -.1, .2])
    r = PlanarPatchRemesher(xr, cells, patch)
    x = xr.copy()
    c = xr[r.topology['rim']].mean(axis=0)
    x[r.topology['rim']] = c+.75*(xr[r.topology['rim']]-c)
    y, rep = r.propose(x)
    expected = c+.75*(xr[r.topology['interior']]-c)
    np.testing.assert_allclose(y[r.topology['interior']], expected, rtol=0, atol=2e-14)
    np.testing.assert_allclose(invariants(y, cells, patch), invariants(x, cells, patch), rtol=0, atol=2e-15)


def test_nonplanar_patch_and_free_face_on_interior_are_refused():
    x0, cells, patch = fixture()
    r = PlanarPatchRemesher(x0, cells, patch)
    x = x0.copy(); x[0, 2] += 1e-3
    with pytest.raises(ValueError, match='not planar'):
        r.propose(x)
    bad = [cells[0], np.vstack([cells[1], [[0, 7, 20]]])]
    with pytest.raises(ValueError, match='free face'):
        patch_topology(bad, patch)


def test_trigger_skips_good_meshes_and_restores_reference_quality():
    x0, cells, patch = fixture()
    r = PlanarPatchRemesher(x0, cells, patch)
    same, rep = r.apply_if_needed(x0, trigger=.5)
    assert rep is None and same is x0
    x = x0.copy(); x[r.topology['rim'], :2] *= .62  # rim moves inward, interior lags
    q = float(triangle_quality(x, patch).min())
    assert q < r.reference_quality
    y, rep = r.apply_if_needed(x, trigger=r.reference_quality)
    assert rep['applied'] and rep['inverted'] == 0
    assert abs(rep['quality_after']-r.reference_quality) < 1e-12
