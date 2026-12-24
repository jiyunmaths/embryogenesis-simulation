import numpy as np

from benchmarks.rim_force_metric_diagnostic import (
    assemble, exact_pair, finite_difference, full, icosahedron, octahedron,
    prolongation, refine,
)


def test_octahedron_embedded_same_surface_and_signed_volume():
    x, cells, interface = octahedron()
    a = assemble(x, cells)
    result, (y, refined, _, edges) = exact_pair(x, cells, interface)
    p = prolongation(len(x), len(y), edges)
    assert a['V'][0] > 0
    assert np.allclose(p @ x, y, rtol=0, atol=1e-15)
    assert np.isclose(a['V'][0], assemble(y, refined)['V'][0], rtol=1e-13)
    assert all(result['gates'].values())
    assert result['restricted_constraint_max'] < 1e-12


def test_finite_difference_energy_and_volume():
    for fixture in (octahedron, icosahedron):
        x, cells, _ = fixture()
        assert finite_difference(x, cells, assemble(x, cells), 20261115)['relative_error'] < 1e-7


def test_projected_smooth_is_not_same_polyhedral_surface():
    x, cells, ii = icosahedron()
    y, _, _, edges = refine(x, cells, ii)
    projected, _, _, _ = refine(x, cells, ii, projected=True)
    assert np.max(np.abs(prolongation(len(x), len(y), edges) @ x-y)) < 1e-15
    assert np.max(np.linalg.norm(y-projected, axis=1)) > .01
    assert np.allclose(np.linalg.norm(projected / np.array([1., 1.25, .8]), axis=1), 1.)


def test_dissipation_is_nonnegative_and_volume_constrained():
    x, cells, _ = octahedron()
    r = full(assemble(x, cells))
    assert r['rate'] >= 0
    assert np.max(np.abs(r['constraint'])) < 1e-12
