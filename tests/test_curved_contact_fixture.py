"""Known-answer checks for prescribed curved contact geometry."""
import math
from collections import Counter

import numpy as np
import pytest

from embryo.curved_contact_fixture import doublet_reference, four_cell_fixture, mesh_readout


def test_exact_contact_volume_and_tangent_gap():
    ref = doublet_reference(1.4)
    r = ref['radius']
    h = r - .7
    assert ref['status'] == 'contact'
    assert 4 * math.pi * r**3 / 3 - math.pi * h*h * (r - h/3) == pytest.approx(4*math.pi/3, abs=2e-13)
    assert ref['contact_area'] == pytest.approx(math.pi * (r*r - .7**2))
    assert doublet_reference(2.)['status'] == 'unresolved_tangency'
    gap = doublet_reference(2.3)
    assert gap['status'] == 'gap'
    assert gap['gap'] == pytest.approx(.3)
    assert gap['contact_area'] == 0


def test_each_cell_closed_oriented_and_contact_shared_once():
    for distance in (1.4, 2.3):
        fixture = four_cell_fixture(distance, subdivisions=8)
        assert fixture['status'] == 'resolved'
        for faces in fixture['cell_faces']:
            edges = Counter()
            for a, b, c in faces:
                for x, y in ((a, b), (b, c), (c, a)):
                    edges[(int(x), int(y))] += 1
            assert all(count == 1 and edges[(y, x)] == 1 for (x, y), count in edges.items())
        for (i, j), shared in fixture['interface_faces'].items():
            left = {tuple(map(int, f)) for f in fixture['cell_faces'][i]}
            right = {tuple(map(int, f)) for f in fixture['cell_faces'][j]}
            assert all(tuple(f) in left and (f[0], f[2], f[1]) in right for f in shared)
        assert ((0, 1) in fixture['interface_faces']) == (distance < 2)
        assert (2, 3) in fixture['interface_faces']
        assert np.all(mesh_readout(fixture)['volumes'] > 0)


def test_refinement_against_known_curved_geometry():
    errors = []
    for n in (6, 12, 24):
        fixture = four_cell_fixture(1.4, subdivisions=n)
        got = mesh_readout(fixture)
        vol_error = np.max(np.abs(got['volumes'] / (4*math.pi/3) - 1))
        area_error = abs(got['interface_areas'][(0, 1)] / fixture['references'][0]['contact_area'] - 1)
        errors.append((vol_error, area_error))
    assert all(errors[i+1][j] < errors[i][j] for i in range(2) for j in range(2))
    assert errors[-1][0] < .01 and errors[-1][1] < .01


def test_tangent_is_not_misclassified_and_control_does_not_change():
    assert four_cell_fixture(2.)['status'] == 'unresolved'
    separated = four_cell_fixture(2.2, subdivisions=6)
    touching = four_cell_fixture(1.8, subdivisions=6)
    assert separated['references'][0]['status'] == 'gap'
    assert touching['references'][0]['status'] == 'contact'
    assert separated['references'][1] == touching['references'][1]
    assert mesh_readout(separated)['interface_areas'][(2, 3)] == pytest.approx(
        mesh_readout(touching)['interface_areas'][(2, 3)])


def test_invalid_inputs_rejected():
    for invalid in (0, -1, math.nan, math.inf):
        with pytest.raises(ValueError):
            doublet_reference(invalid)
    with pytest.raises(ValueError):
        four_cell_fixture(1.5, subdivisions=2)
