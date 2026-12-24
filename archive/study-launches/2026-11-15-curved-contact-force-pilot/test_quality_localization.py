"""Checks of the post-result quality localization reader."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

spec = importlib.util.spec_from_file_location('quality_localization', Path(__file__).with_name('quality_localization.py'))
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_shared_faces_counted_once_and_rim_incidence_classified():
    interface = np.array([[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]])
    cells = [np.vstack([interface, [[0, 5, 6], [4, 5, 6]]]),
             np.vstack([interface[:, ::-1], [[2, 7, 8], [7, 8, 9]]])]
    faces, rim = module.classify_faces(cells, interface)
    assert rim == [0, 1, 2, 3]
    assert {k: len(v) for k, v in faces.items()} == {'interface': 4, 'free_rim': 2, 'free_other': 2}
    assert (4, 5, 6) in map(tuple, faces['free_other'])
    assert (0, 5, 6) in map(tuple, faces['free_rim'])


def test_rejects_undeclared_or_duplicate_shared_face():
    iface = np.array([[0, 1, 2]])
    duplicated = np.array([[0, 1, 2], [0, 1, 2]])
    with pytest.raises(ValueError, match='ownership'):
        module.classify_faces([iface, iface], duplicated)


def test_equilateral_triangle_quality_and_area():
    root3 = np.sqrt(3.)
    x = np.array([[0, 0, 0], [1, 0, 0], [.5, root3/2, 0],
                  [0, 0, 1], [1, 0, 1], [.5, root3/2, 1],
                  [0, 0, 2], [1, 0, 2], [.5, root3/2, 2]])
    faces = {'interface': np.array([[0, 1, 2]]), 'free_rim': np.array([[3, 4, 5]]),
             'free_other': np.array([[6, 7, 8]])}
    report = module.region_metrics(x, faces)
    for result in report['regions'].values():
        assert result['minimum_quality'] == pytest.approx(1.)
        assert result['minimum_triangle_area'] == pytest.approx(root3/4)
    assert report['interface_area'] == pytest.approx(root3/4)
