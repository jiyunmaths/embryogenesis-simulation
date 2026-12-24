"""Structural and collision controls for the independent mesh audit."""
import copy

import numpy as np
import pytest

from embryo.curved_contact_fixture import four_cell_fixture, mesh_readout
from embryo.curved_contact_mesh_audit import audit_mesh


@pytest.mark.parametrize('separation', [1.4, 2.2])
def test_valid_manufactured_mesh(separation):
    fixture = four_cell_fixture(separation, subdivisions=4)
    report = audit_mesh(fixture)
    expected = mesh_readout(fixture)
    assert report['passed'], report['errors']
    assert report['collision_count'] == 0
    assert report['broadphase_candidate_count'] > 0
    assert report['volumes'] == pytest.approx(expected['volumes'])
    assert report['interface_areas'] == pytest.approx(expected['interface_areas'])
    shared_count = sum(len(faces) for faces in fixture['interface_faces'].values())
    assert report['physical_face_count'] == sum(len(faces) for faces in fixture['cell_faces']) - shared_count


def test_missing_declaration_and_reversed_face_fail():
    fixture = four_cell_fixture(1.4, subdivisions=4)
    bad = copy.deepcopy(fixture)
    del bad['interface_faces'][(0, 1)]
    report = audit_mesh(bad)
    assert not report['passed']
    assert any('not declared' in error for error in report['errors'])
    bad = copy.deepcopy(fixture)
    bad['cell_faces'][1][0] = bad['cell_faces'][1][0][[0, 2, 1]]
    report = audit_mesh(bad)
    assert not report['passed']
    assert any('oriented edge manifold' in error for error in report['errors'])


def test_two_crossing_closed_tetrahedra_are_detected():
    tet = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
    faces = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
    fixture = dict(status='resolved', vertices=np.concatenate((tet, tet + .2)),
                   cell_faces=[faces, faces + 4], interface_faces={})
    report = audit_mesh(fixture)
    assert not report['passed']
    assert report['collision_count'] > 0
    assert any('nonlocal' in error for error in report['errors'])


def test_invalid_or_tangent_geometry_cannot_pass():
    assert not audit_mesh(four_cell_fixture(2.))['passed']
    fixture = four_cell_fixture(1.4, subdivisions=4)
    fixture['vertices'][0] = float('nan')
    assert not audit_mesh(fixture)['passed']
