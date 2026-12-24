"""Synthetic checks; no panel data are consumed."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

from embryo.curved_contact_fixture import four_cell_fixture

path = Path(__file__).with_name('geometry_independent_review.py')
spec = importlib.util.spec_from_file_location('manufactured_independent_review', path)
review = importlib.util.module_from_spec(spec)
spec.loader.exec_module(review)


@pytest.mark.parametrize('d', [1.8, 2.2])
def test_mesh_and_polygon_reference(d):
    n = 4
    f = four_cell_fixture(d, control_separation=1.8, subdivisions=n)
    got = review.inspect_mesh(f['vertices'], f['cell_faces'], f['interface_faces'], d)
    assert got['collisions'] == 0
    assert got['maximum_free_vertex_radius_residual'] < 2e-12
    if d > 2:
        assert got['signed_gap'] == pytest.approx(.2)
    else:
        factor = 2*n*np.sin(np.pi/n)/(2*np.pi)
        assert got['interface_areas']['(0, 1)'] == pytest.approx(factor*review.reference(d)['area'])


def test_broadphase_includes_every_brute_force_aabb_pair():
    f = four_cell_fixture(1.8, control_separation=1.8, subdivisions=3)
    x = f['vertices']
    # Rebuild the physical face list without calling the audit.
    unique = {}
    for cell in f['cell_faces']:
        for face in cell:
            unique.setdefault(tuple(sorted(face)), face)
    faces = np.array(list(unique.values()))
    p = x[faces]
    low, high = p.min(axis=1), p.max(axis=1)
    expected = {(i,j) for i in range(len(faces)) for j in range(i+1,len(faces))
                if np.all(high[i]>=low[j]) and np.all(high[j]>=low[i])}
    got = set(map(tuple, review.candidates(x, faces)))
    assert got == expected


def test_detects_missing_ownership_and_wrong_gap():
    f = four_cell_fixture(2.2, control_separation=1.8, subdivisions=4)
    with pytest.raises(ValueError, match='owner set'):
        review.inspect_mesh(f['vertices'], f['cell_faces'], {}, 2.2)
    f['vertices'][np.unique(f['cell_faces'][1]),0] -= .05
    with pytest.raises(ValueError, match='radii|gap'):
        review.inspect_mesh(f['vertices'], f['cell_faces'], f['interface_faces'], 2.2)


def test_tangency_is_unresolved():
    assert review.reference(2.)['status'] == 'unresolved_tangency'
    assert review.reference(2.)['area'] is None
