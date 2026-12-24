import numpy as np
import pytest

from benchmarks.curved_contact_force_pilot import initialize
from benchmarks.rim_graded_subdivision import quality, subdivide
from embryo.vertex_doublet import signed_volume_gradient, triangle_areas_gradients, _closed_oriented


def test_subdivision_preserves_closed_surfaces_volume_and_area():
    model = initialize(2.4)
    old = model.initial_vertices
    cells, interface = model.cell_faces, model.interface_faces
    new, remeshed, inserted = subdivide(old, cells, interface, .1)
    assert inserted
    assert np.array_equal(new[:len(old)], old)
    assert all(_closed_oriented(f) for f in remeshed)
    for before, after in zip(cells, remeshed):
        assert signed_volume_gradient(old, before)[0] == pytest.approx(
            signed_volume_gradient(new, after)[0], abs=1e-12)
        assert triangle_areas_gradients(old, before)[0].sum() == pytest.approx(
            triangle_areas_gradients(new, after)[0].sum(), abs=1e-12)
        assert np.min(quality(new, after)) > 0
    assert all(tuple(sorted(f)) in {tuple(sorted(g)) for g in remeshed[0]} for f in interface)


@pytest.mark.parametrize('fraction', [0, 1, -0.1, 1.1])
def test_invalid_fraction_fails(fraction):
    model = initialize(2.4)
    with pytest.raises(ValueError):
        subdivide(model.initial_vertices, model.cell_faces, model.interface_faces, fraction)
