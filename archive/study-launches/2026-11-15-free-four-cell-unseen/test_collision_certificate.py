"""Analytic intersections for the independent sampled-pair certificate."""
import importlib.util
from pathlib import Path


spec = importlib.util.spec_from_file_location('collision_certificate', Path(__file__).with_name('collision_certificate.py'))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def test_touch_only_at_shared_vertex_is_legal():
    v = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (-1, 0, 1), (-1, 0, -1)]
    assert m.certificate(v, [0, 1, 2], [0, 3, 4])['classification'] == 'legal_shared_vertex'


def test_crossing_away_from_shared_vertex_is_nonlocal():
    v = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (.5, .5, 1), (.5, .5, -1)]
    r = m.certificate(v, [0, 1, 2], [0, 3, 4])
    assert r['classification'] == 'nonlocal_intersection'
    assert r['intersection_width']['float'] == .5


def test_disjoint_nonparallel_triangles():
    v = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (2, 0, 1), (2, 1, 1), (2, 0, -1)]
    assert m.certificate(v, [0, 1, 2], [3, 4, 5])['classification'] == 'disjoint'


def test_coplanar_case_is_not_certified():
    v = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (2, 0, 0), (3, 0, 0), (2, 1, 0)]
    assert m.certificate(v, [0, 1, 2], [3, 4, 5])['classification'] == 'unresolved_parallel_or_coplanar'


def test_shared_edge_is_legal():
    v = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    assert m.certificate(v, [0, 1, 2], [0, 1, 3])['classification'] == 'legal_shared_edge'
