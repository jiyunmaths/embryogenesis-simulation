"""Manufactured controls for the static edge-flip screen."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location('edge_flip_probe', Path(__file__).with_name('edge_flip_probe.py'))
probe = importlib.util.module_from_spec(spec)
spec.loader.exec_module(probe)


def test_planar_diagonal_swap_preserves_area_and_oriented_volume():
    x = np.array([[0.,0.,0.], [1.,0.,0.], [1.,1.,0.], [0.,1.,0.]])
    before = x.copy()
    result = probe.edge_flip(x, (0,1,2), (0,2,3), {(0,1),(1,2),(0,2),(2,3),(0,3)})
    assert result['accepted']
    assert result['free_area_energy_difference'] == pytest.approx(0., abs=1e-15)
    assert result['signed_cell_volume_difference'] == pytest.approx(0., abs=1e-15)
    assert result['old_local_min_quality'] == pytest.approx(result['new_local_min_quality'])
    assert set.intersection(*(set(t) for t in result['new_faces'])) == {1,3}
    assert np.array_equal(x,before)


def test_existing_opposite_diagonal_and_bad_orientation_rejected():
    x = np.array([[0.,0.,0.], [1.,0.,0.], [1.,1.,0.], [0.,1.,0.]])
    assert probe.edge_flip(x,(0,1,2),(0,2,3),{(1,3)})['reason'] == 'opposite_diagonal_already_present'
    assert probe.edge_flip(x,(0,1,2),(0,3,2),set())['reason'] == 'shared_edge_not_oppositely_oriented'
    assert probe.edge_flip(x,(0,1,2),(0,1,2),set())['reason'] == 'faces_do_not_share_one_edge'


def test_nonconvex_planar_quadrilateral_rejected():
    x = np.array([[0.,0.,0.], [1.,0.,0.], [.2,.1,0.], [0.,1.,0.]])
    result = probe.edge_flip(x,(0,1,2),(0,2,3),set())
    assert not result['accepted']
    assert result['reason'] in ('orientation_test_failed','degenerate_proposed_triangle')
