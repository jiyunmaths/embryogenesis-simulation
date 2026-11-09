"""Geometric fixtures for exact wire moments and approximate circle readouts."""
import math

import numpy as np
import pytest

from embryo.mesh_observables import (boundary_cycle, cycle_from_edges,
                                     polygon_observables, rim_observables)


def square():
    return np.asarray([[-1., -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]])


def subdivide(points, counts):
    result = []
    for i, count in enumerate(counts):
        a, b = points[i], points[(i+1) % len(points)]
        result.extend(a+(b-a)*fraction/count for fraction in range(count))
    return np.asarray(result)


def test_square_exact_wire_moments_and_full_chord_radius():
    result = polygon_observables(square())
    assert result["wire_length"] == 8
    assert result["wire_centroid"] == [0, 0, 0]
    assert np.allclose(result["wire_covariance"], np.diag([2/3, 2/3, 0]), atol=1e-15)
    assert result["wire_axis_ratio"] == pytest.approx(1)
    expected_mean_radius = (math.sqrt(2)+math.asinh(1))/2
    assert result["circle_radius"] == pytest.approx(expected_mean_radius, rel=1e-13)
    assert result["circle_rms"] == pytest.approx(math.sqrt(4/3-expected_mean_radius**2), rel=1e-12)
    assert result["radial_max"] == pytest.approx(math.sqrt(2))
    assert result["radial_min"] == pytest.approx(1)
    assert result["radial_range"] == pytest.approx(math.sqrt(2))


def test_exact_same_polygon_under_highly_unequal_edge_subdivision():
    original = square()
    dense = subdivide(original, [1, 3, 71, 2])
    a, b = polygon_observables(original), polygon_observables(dense)
    assert b["node_count"] > 15*a["node_count"]
    for key in ("wire_length", "wire_centroid", "wire_covariance", "wire_axis_ratio"):
        assert np.allclose(a[key], b[key], atol=2e-14, rtol=2e-14)
    for key in ("circle_center", "circle_radius", "circle_rms", "radial_min", "radial_max", "radial_range"):
        assert np.allclose(a[key], b[key], atol=2e-12, rtol=2e-12)
    node_covariance = np.cov(dense[:, :2], rowvar=False, bias=True)
    values = np.linalg.eigvalsh(node_covariance)
    assert math.sqrt(values[-1]/values[0]) > 1.2


@pytest.mark.parametrize("nonplanar", [False, True])
def test_rigid_motion_scale_and_near_nonplanar_covariance(nonplanar):
    theta = np.arange(40)*2*math.pi/40
    points = np.column_stack((1.1*np.cos(theta), .9*np.sin(theta),
                              .025*np.sin(3*theta) if nonplanar else np.zeros(len(theta))))
    base = polygon_observables(points)
    rotation = np.asarray([[.36, -.48, .8], [.8, .60, 0], [-.48, .64, .60]])
    shift, scale = np.asarray([12., -8, 3]), 2.7
    moved = polygon_observables(scale*points@rotation.T+shift)
    assert moved["wire_length"] == pytest.approx(scale*base["wire_length"], rel=2e-14)
    assert np.allclose(moved["wire_centroid"], scale*np.asarray(base["wire_centroid"])@rotation.T+shift, atol=2e-14)
    assert np.allclose(moved["wire_covariance"], scale**2*rotation@np.asarray(base["wire_covariance"])@rotation.T, atol=2e-13)
    assert abs(np.asarray(moved["plane_normal"])@(rotation@np.asarray(base["plane_normal"]))) == pytest.approx(1, abs=1e-14)
    assert moved["wire_axis_ratio"] == pytest.approx(base["wire_axis_ratio"], rel=2e-14)
    for key in ("circle_radius", "circle_rms", "radial_min", "radial_max"):
        assert moved[key] == pytest.approx(scale*base[key], rel=2e-10, abs=2e-12)
    assert moved["radial_range"] == pytest.approx(base["radial_range"], rel=2e-10)
    if nonplanar:
        assert base["plane_rms"] > .01
        assert moved["plane_rms"] == pytest.approx(scale*base["plane_rms"], rel=2e-12)


def test_regular_polygon_circle_geometry_includes_edge_sag():
    n, radius = 64, 2.0
    theta = np.arange(n)*2*math.pi/n
    points = np.column_stack((radius*np.cos(theta), radius*np.sin(theta), np.zeros(n)))
    result = polygon_observables(points)
    assert result["wire_axis_ratio"] == pytest.approx(1, abs=1e-14)
    assert np.linalg.norm(result["circle_center"]) < 1e-13
    assert result["radial_max"] == pytest.approx(radius, rel=1e-13)
    assert result["radial_min"] == pytest.approx(radius*math.cos(math.pi/n), rel=1e-13)
    assert result["radial_range"] == pytest.approx(1/math.cos(math.pi/n), rel=1e-13)


def test_ellipse_statistic_not_labeled_exact_semiaxis_ratio():
    theta = np.arange(128)*2*math.pi/128
    points = np.column_stack((2*np.cos(theta), np.sin(theta), np.zeros(len(theta))))
    result = polygon_observables(points)
    assert np.linalg.norm(result["wire_centroid"]) < 1e-14
    assert np.linalg.norm(result["circle_center"]) < 1e-12
    assert 1.5 < result["wire_axis_ratio"] < 1.95
    assert 2 <= result["radial_range"] < 2.01
    assert not result["geometric_self_intersection_checked"]


def test_nonplanar_edge_subdivision_preserves_exact_wire_moments():
    points = np.asarray([[0., 0, 0], [2, 0, .02], [2, 1, -.03], [0, 1, .04]])
    split = subdivide(points, [7, 2, 19, 3])
    a, b = polygon_observables(points), polygon_observables(split)
    for key in ("wire_length", "wire_centroid", "wire_covariance", "plane_rms", "wire_axis_ratio"):
        assert np.allclose(a[key], b[key], rtol=2e-13, atol=2e-14)
    assert np.allclose(a["circle_center"], b["circle_center"], atol=2e-11)
    assert a["radial_range"] == pytest.approx(b["radial_range"], rel=2e-11)


@pytest.mark.parametrize("normal_noise", [0.0, 1e-15])
def test_rotated_nearly_planar_subdivision_preserves_machine_scale_planarity(normal_noise):
    theta = np.arange(24)*2*math.pi/24
    points = np.column_stack((1.01*np.cos(theta), .99*np.sin(theta),
                              normal_noise*np.sin(3*theta)))
    rotation, _ = np.linalg.qr(np.random.default_rng(4).normal(size=(3, 3)))
    points = points@rotation.T
    split = np.vstack([point for i, point in enumerate(points)
                       for point in (point, point+.37*(points[(i+1) % len(points)]-point))])
    a, b = polygon_observables(points), polygon_observables(split)
    assert a["plane_rms"] < 1e-14
    assert b["plane_rms"] < 1e-14
    assert abs(a["plane_rms"]-b["plane_rms"]) < 1e-14


def test_unordered_boundary_extraction_and_shared_interface_wrapper():
    vertices = np.vstack((square(), [0, 0, 0]))
    faces = np.asarray([[4, 0, 1], [4, 1, 2], [4, 2, 3], [4, 3, 0]])
    edges = np.asarray([[2, 1], [0, 3], [1, 0], [3, 2]])
    assert np.array_equal(boundary_cycle(faces), [0, 1, 2, 3])
    assert np.array_equal(cycle_from_edges(edges), [0, 1, 2, 3])
    from_faces = rim_observables(vertices, interface_faces=faces)
    from_edges = rim_observables(vertices, edges=edges)
    assert from_faces == from_edges
    assert from_faces["boundary_indices"] == [0, 1, 2, 3]


@pytest.mark.parametrize("edges", [[], [[0, 1]], [[0, 1], [1, 2], [2, 3]],
                                    [[0, 1], [1, 2], [2, 0], [0, 3]],
                                    [[0, 1], [1, 2], [2, 0], [0, 1]],
                                    [[0, 1], [1, 2], [2, 0], [3, 4], [4, 5], [5, 3]]])
def test_bad_boundary_graphs(edges):
    with pytest.raises(ValueError):
        cycle_from_edges(np.asarray(edges, dtype=int).reshape((-1, 2)))


@pytest.mark.parametrize("faces", [[[0, 1, 2], [0, 1, 2]],
                                    [[0, 1, 2], [0, 1, 3]],
                                    [[0, 1, 2], [1, 0, 3], [0, 1, 4]],
                                    [[0, 1, 2], [3, 4, 5]]])
def test_bad_triangle_patch(faces):
    with pytest.raises(ValueError):
        boundary_cycle(np.asarray(faces))


@pytest.mark.parametrize("points", [[], [[0, 0, 0], [1, 0, 0]],
                                     [[0, 0, 0], [1, 0, 0], [2, 0, 0]],
                                     [[0, 0, 0], [1, 0, 0], [1, 0, 0]],
                                     [[0, 0, 0], [1, 0, 0], [0, float('nan'), 0]]])
def test_degenerate_or_nonfinite_polygons(points):
    with pytest.raises(ValueError):
        polygon_observables(points)


def test_circle_quadrature_is_explicit_and_near_circle_refinement_small():
    theta = np.arange(24)*2*math.pi/24
    points = np.column_stack((1.01*np.cos(theta), .99*np.sin(theta), np.zeros(len(theta))))
    low, high = polygon_observables(points, 16), polygon_observables(points, 32)
    assert low["circle_quadrature_order"] == 16
    assert high["circle_quadrature_order"] == 32
    assert np.allclose(low["circle_center"], high["circle_center"], atol=1e-13)
    assert low["circle_radius"] == pytest.approx(high["circle_radius"], abs=1e-13)
    assert low["circle_rms"] == pytest.approx(high["circle_rms"], abs=1e-13)
    with pytest.raises(ValueError):
        polygon_observables(points, 2)
