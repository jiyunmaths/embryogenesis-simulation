"""Topology and reporting safety checks for explicit contact geometry.

These tests exercise supplied meshes, not inference from diffuse phase fields.
The successful geometric measurements are run only after protocol registration.
"""

from copy import deepcopy
import importlib.util
import inspect
import json
from pathlib import Path

import numpy as np
import pytest

from embryo import contact_geometry as geometry


def _record(vertices=None, triangles=None, relationship="shared"):
    if vertices is None:
        vertices = [[-1., -1., 0.], [1., -1., 0.], [1., 1., 0.], [-1., 1., 0.]]
    if triangles is None:
        triangles = [[0, 1, 2], [0, 2, 3]]
    triangle_array = np.asarray(triangles)
    return dict(
        relationship=relationship,
        owners=[7, 9],
        shared_interface_id="unit-interface-7-9",
        medium_region_id="unit-medium-7-9",
        side_a=dict(vertices=np.asarray(vertices, dtype=float).tolist(), triangles=triangle_array.tolist()),
        side_b=dict(vertices=np.asarray(vertices, dtype=float).tolist(), triangles=triangle_array[:, [0, 2, 1]].tolist()),
    )


def _assert_unresolved(result):
    assert result["status"] == "UNRESOLVED"
    assert result["area"] is None
    assert result["conductance_over_P"] is None
    assert result["reason"]


def test_candidate_api_receives_only_geometry_record():
    assert list(inspect.signature(geometry.measure_interface).parameters) == ["record"]


@pytest.mark.parametrize("defect", [
    "nonfinite", "fractional_indices", "out_of_bounds", "duplicate_face",
    "degenerate_face", "inconsistent_edge_orientation", "same_side_orientation",
    "different_topology", "missing_side", "unknown_relationship",
])
def test_corrupt_geometry_is_unresolved(defect):
    record = _record()
    if defect == "nonfinite":
        record["side_a"]["vertices"][0][0] = np.nan
    elif defect == "fractional_indices":
        record["side_a"]["triangles"][0][0] = 0.5
    elif defect == "out_of_bounds":
        record["side_a"]["triangles"][0][0] = 99
    elif defect == "duplicate_face":
        record["side_a"]["triangles"].append([0, 1, 2])
        record["side_b"]["triangles"].append([0, 2, 1])
    elif defect == "degenerate_face":
        record["side_a"]["triangles"][0] = [0, 0, 2]
        record["side_b"]["triangles"][0] = [0, 2, 0]
    elif defect == "inconsistent_edge_orientation":
        record["side_a"]["triangles"][1] = [0, 3, 2]
        record["side_b"]["triangles"][1] = [0, 2, 3]
    elif defect == "same_side_orientation":
        record["side_b"]["triangles"] = deepcopy(record["side_a"]["triangles"])
    elif defect == "different_topology":
        record["side_b"]["triangles"] = [[0, 3, 1], [1, 3, 2]]
    elif defect == "missing_side":
        record.pop("side_b")
    elif defect == "unknown_relationship":
        record["relationship"] = "looks_close"
    _assert_unresolved(geometry.measure_interface(record))


@pytest.mark.parametrize("owners", [[7, 7], [-1, 9], [7], [7, 9, 10], [7.5, 9], [True, 9], ["7", 9]])
def test_invalid_owners_do_not_define_contact(owners):
    record = _record()
    record["owners"] = owners
    _assert_unresolved(geometry.measure_interface(record))


@pytest.mark.parametrize("relationship,token_key", [("shared", "shared_interface_id"), ("medium_layer", "medium_region_id")])
@pytest.mark.parametrize("token", [None, "", "   ", 99])
def test_material_relationship_requires_nonempty_token(relationship, token_key, token):
    record = _record(relationship=relationship)
    record[token_key] = token
    _assert_unresolved(geometry.measure_interface(record))


def test_collinear_triangle_is_unresolved_even_with_distinct_indices():
    vertices = [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]]
    _assert_unresolved(geometry.measure_interface(_record(vertices, [[0, 1, 2]])))


def test_complex_coordinates_are_rejected_without_discarding_imaginary_part():
    record = _record()
    vertices = np.asarray(record["side_a"]["vertices"], dtype=complex)
    vertices[0, 0] += 1j
    record["side_a"]["vertices"] = vertices
    _assert_unresolved(geometry.measure_interface(record))


def test_three_faces_on_one_edge_are_not_accepted_as_surface():
    vertices = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., -1., 0.], [0., 0., 1.]]
    record = _record(vertices, [[0, 1, 2], [1, 0, 3], [0, 1, 4]])
    _assert_unresolved(geometry.measure_interface(record))


def test_patches_touching_only_at_vertex_are_not_manifold_patch():
    vertices = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [-1., 0., 0.], [0., -1., 0.]]
    _assert_unresolved(geometry.measure_interface(_record(vertices, [[0, 1, 2], [0, 3, 4]])))


@pytest.mark.parametrize("permeability", [0., 1.])
def test_unknown_topology_is_not_imputed_even_for_coincident_surfaces(permeability):
    result = geometry.measure_interface(_record(relationship="unknown"))
    _assert_unresolved(result)
    with pytest.raises(ValueError):
        geometry.direct_conductance(result, permeability)


@pytest.mark.parametrize("permeability", [-1., np.nan, np.inf, "bad"])
def test_invalid_permeability_is_rejected(permeability):
    # A synthetic reporting record isolates the conductance contract.
    result = dict(status="CONTACT", area=4., conductance_over_P=4.)
    with pytest.raises(ValueError):
        geometry.direct_conductance(result, permeability)


def test_hole_is_not_filled_by_convex_hull():
    outer = [[-1., -1., 0.], [1., -1., 0.], [1., 1., 0.], [-1., 1., 0.]]
    inner = [[-.5, -.5, 0.], [.5, -.5, 0.], [.5, .5, 0.], [-.5, .5, 0.]]
    triangles = []
    for index in range(4):
        next_index = (index + 1) % 4
        triangles.extend([[index, next_index, 4 + next_index], [index, 4 + next_index, 4 + index]])
    result = geometry.measure_interface(_record(outer + inner, triangles))
    assert result["status"] == "CONTACT"
    assert result["area"] == pytest.approx(3., abs=1e-13)
    assert geometry.direct_conductance(result, 2.) == pytest.approx(6., abs=1e-13)


def test_owner_swap_and_rigid_motion_preserve_contact_area():
    record = _record()
    original = geometry.measure_interface(record)
    swapped = deepcopy(record)
    swapped["owners"] = swapped["owners"][::-1]
    swapped["side_a"], swapped["side_b"] = swapped["side_b"], swapped["side_a"]
    angle = .71
    rotation = np.array([[np.cos(angle), -np.sin(angle), 0.], [np.sin(angle), np.cos(angle), 0.], [0., 0., 1.]])
    for side in ("side_a", "side_b"):
        points = np.asarray(swapped[side]["vertices"])
        swapped[side]["vertices"] = (points @ rotation.T + [100., -200., 50.]).tolist()
    transformed = geometry.measure_interface(swapped)
    assert original["status"] == transformed["status"] == "CONTACT"
    assert original["area"] == pytest.approx(transformed["area"], rel=1e-12, abs=1e-12)


def test_zero_width_medium_layer_is_not_a_resolved_gap():
    _assert_unresolved(geometry.measure_interface(_record(relationship="medium_layer")))


def test_nonuniform_side_displacement_is_not_a_certified_medium_layer():
    record = _record(relationship="medium_layer")
    for point in record["side_b"]["vertices"]:
        point[2] += .1
    record["side_b"]["vertices"][0][2] += .01
    _assert_unresolved(geometry.measure_interface(record))


def test_internal_failure_is_not_relabelled_as_geometric_uncertainty(monkeypatch):
    def fail_internally(*args, **kwargs):
        raise RuntimeError("injected computational failure")

    monkeypatch.setattr(geometry, "_mesh", fail_internally)
    with pytest.raises(RuntimeError, match="injected computational failure"):
        geometry.measure_interface(_record())


def _runner():
    root = Path(__file__).resolve().parents[1]
    path = root / "benchmarks/contact_geometry.py"
    specification = importlib.util.spec_from_file_location("contact_geometry_test_runner", path)
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    config = json.loads((root / "docs/contact_geometry_config.json").read_text())
    return module, config


def test_fixture_identity_survives_json_round_trip():
    runner, config = _runner()
    expected = runner.fixture_specs(config)
    assert runner.fixture_specs(json.loads(json.dumps(config, sort_keys=True))) == expected
    assert len({item["case_id"] for item in expected}) == len(expected)


def _reporting_record(spec, unresolved=False):
    """Fabricated reports: no geometric candidate or quadrature is executed."""
    unknown = spec["kind"] == "unknown"
    status = "UNRESOLVED" if unknown else "CONTACT" if spec["gap_ratio"] == 0 else "GAP"
    area = None if unknown or unresolved else 1. if status == "CONTACT" else 0.
    return dict(
        spec=spec,
        measurement=dict(status="UNRESOLVED" if unresolved else status, area=area, conductance_over_P=area),
        truth=dict(touching_area=1., status=status, quadrature_relative_difference=0., analytic_quadrature_relative_difference=0.),
        transport=dict(maximum_discrepancy=0., maximum_mass_error=0., maximum_relative_mass_error=0., minimum_concentration=.2),
        unresolved_exchange_rejected=True,
        mesh_hashes=None,
        operational_error=None,
    )


def _reporting_panel(monkeypatch, all_unresolved=False):
    runner, config = _runner()
    # Reporting tests do not score the separate interpolation demonstration.
    monkeypatch.setattr(runner, "ambiguity_demo", lambda *args, **kwargs: dict(passed=True))
    records = [_reporting_record(spec, unresolved=all_unresolved) for spec in runner.fixture_specs(config)]
    return runner, config, records


def test_all_unresolved_core_fails_coverage_even_with_correct_unknown_controls(monkeypatch):
    runner, config, records = _reporting_panel(monkeypatch, all_unresolved=True)
    summary = runner.summarize(records, config)
    assert summary["complete"]
    assert summary["core_total"] == 180
    assert summary["core_resolved"] == 0
    assert summary["unknown_rejected"] == 15
    assert not summary["supplied_curved_geometry_passed"]
    assert not summary["developmental_promotion_allowed"]


def test_worker_error_is_not_successful_unknown_rejection(monkeypatch):
    runner, config, records = _reporting_panel(monkeypatch)
    assert runner.summarize(records, config)["supplied_curved_geometry_passed"]
    failed = next(record for record in records if record["spec"]["kind"] == "unknown")
    failed["operational_error"] = "RuntimeError: injected worker failure"
    summary = runner.summarize(records, config)
    assert summary["operational_errors"] == 1
    assert summary["unknown_rejected"] == 14
    assert not summary["supplied_curved_geometry_passed"]


def test_negative_gap_area_cannot_pass_saved_report_acceptance(monkeypatch):
    runner, config, records = _reporting_panel(monkeypatch)
    failed = next(record for record in records if record["spec"]["kind"] == "core" and record["spec"]["gap_ratio"] > 0)
    failed["measurement"].update(area=-1., conductance_over_P=-1.)
    summary = runner.summarize(records, config)
    row = next(row for row in summary["case_checks"] if row["case_id"] == failed["spec"]["case_id"])
    assert not row["passed"]
    assert not summary["supplied_curved_geometry_passed"]


def test_duplicate_fixture_cannot_replace_missing_fixture(monkeypatch):
    runner, config, records = _reporting_panel(monkeypatch)
    records[-1] = deepcopy(records[-2])
    summary = runner.summarize(records, config)
    assert not summary["complete"]
    assert not summary["supplied_curved_geometry_passed"]


def test_evaluator_passes_geometry_only_and_scores_reference_afterward(monkeypatch):
    runner, config = _runner()
    spec = runner.fixture_specs(config)[0]
    candidate_payload = _record()
    calls = []

    def candidate_spy(record):
        assert record is candidate_payload
        assert not any(key in record for key in ("truth", "spec", "surface", "radius", "gap_ratio"))
        calls.append("candidate")
        return dict(status="UNRESOLVED", area=None, conductance_over_P=None, reason="reporting spy")

    def reference_spy(surface, order):
        assert calls and calls[0] == "candidate"
        calls.append("truth")
        return 1.

    monkeypatch.setattr(runner, "build_geometry", lambda *_: candidate_payload)
    monkeypatch.setattr(geometry, "measure_interface", candidate_spy)
    monkeypatch.setattr(runner, "reference_area", reference_spy)
    monkeypatch.setattr(runner, "analytic_area", lambda *_: None)
    result = runner.evaluate_fixture(spec, config)
    assert calls == ["candidate", "truth", "truth"]
    assert result["operational_error"] is None
    assert result["unresolved_exchange_rejected"]


def _box(lower, upper, owner=None):
    result = {"lower": lower, "upper": upper}
    if owner is not None:
        result["owner"] = owner
    return result


def _partition(gap=0., cut_lower=.8, cut_upper=1.2):
    """Independent material bounds; there are no supplied shared-face labels."""
    domain = _box([0., 0., 0.], [2., 2. + gap, 1.])
    cells = [
        _box([0., 0., 0.], [cut_lower, 1., 1.], 1),
        _box([cut_lower, 0., 0.], [2., 1., 1.], 2),
        _box([0., 1. + gap, 0.], [cut_upper, 2. + gap, 1.], 3),
        _box([cut_upper, 1. + gap, 0.], [2., 2. + gap, 1.], 4),
    ]
    medium = [_box([0., 1., 0.], [2., 1. + gap, 1.])] if gap else []
    return domain, cells, medium


def test_partition_discovers_partial_faces_without_input_contact_labels():
    result = geometry.RectilinearPartitionTracker().update(*_partition())
    assert result["owners"] == [1, 2, 3, 4]
    expected = np.array([[0., 1., .8, 0.], [1., 0., .4, .8],
                         [.8, .4, 0., 1.], [0., .8, 1., 0.]])
    np.testing.assert_allclose(result["areas"], expected, atol=2e-16, rtol=0)
    np.testing.assert_allclose(result["volumes"], [.8, 1.2, 1.2, .8])
    assert result["formed"] == [(1, 2), (1, 3), (2, 3), (2, 4), (3, 4)]
    assert result["lost"] == []
    for interface in result["interfaces"]:
        record = dict(interface, relationship="shared")
        measurement = geometry.measure_interface(record)
        assert measurement["status"] == "CONTACT"
        assert measurement["area"] == interface["area"]


def test_partition_tracks_loss_and_reformation_without_stale_interface_ids():
    tracker = geometry.RectilinearPartitionTracker()
    initial = tracker.update(*_partition())
    first_ids = {tuple(item["owners"]): item["shared_interface_id"]
                 for item in initial["interfaces"]}
    moved = tracker.update(*_partition(cut_lower=.7, cut_upper=1.3))
    assert moved["formed"] == moved["lost"] == []
    assert {tuple(item["owners"]): item["shared_interface_id"]
            for item in moved["interfaces"]} == first_ids
    separated = tracker.update(*_partition(gap=.1))
    assert separated["lost"] == [(1, 3), (2, 3), (2, 4)]
    assert separated["formed"] == []
    reformed = tracker.update(*_partition())
    assert reformed["formed"] == [(1, 3), (2, 3), (2, 4)]
    assert reformed["lost"] == []
    for item in reformed["interfaces"]:
        pair = tuple(item["owners"])
        assert (item["shared_interface_id"] == first_ids[pair]) == (pair in [(1, 2), (3, 4)])


@pytest.mark.parametrize("gap", [.1, np.nextafter(1., 2.) - 1.])
def test_any_represented_positive_medium_gap_prevents_direct_contact(gap):
    result = geometry.RectilinearPartitionTracker().update(*_partition(gap))
    assert result["formed"] == [(1, 2), (3, 4)]
    assert np.count_nonzero(result["areas"]) == 4
    assert result["medium_volume"] > 0
    assert not any(first < 3 <= second for first, second in result["formed"])


def test_volume_roundoff_does_not_hide_an_omitted_one_ulp_medium_layer():
    domain, cells, _ = _partition(np.nextafter(1., 2.) - 1.)
    # The volume deficit is below 1e-12, but an exact positive open region is
    # still uncovered.  Midpoint construction would round onto a box boundary.
    with pytest.raises(ValueError, match="uncovered"):
        geometry.RectilinearPartitionTracker().update(domain, cells, [])


def test_zero_measure_face_intersections_do_not_create_edges():
    result = geometry.RectilinearPartitionTracker().update(
        *_partition(cut_lower=1., cut_upper=1.))
    assert result["formed"] == [(1, 2), (1, 3), (2, 4), (3, 4)]
    assert result["areas"][0, 3] == result["areas"][1, 2] == 0


def test_one_ulp_positive_shared_face_is_not_deleted_by_area_tolerance():
    next_coordinate = np.nextafter(1., 2.)
    result = geometry.RectilinearPartitionTracker().update(
        *_partition(cut_lower=1., cut_upper=next_coordinate))
    assert result["areas"][1, 2] == next_coordinate - 1.
    assert (2, 3) in result["formed"]


@pytest.mark.parametrize("defect", ["unfilled_gap", "overlap", "one_ulp_overlap", "outside",
                                     "zero_volume", "nonfinite", "complex", "owner_zero",
                                     "owner_fraction", "owner_duplicate", "hidden_label"])
def test_malformed_partitions_raise_without_advancing_tracker_history(defect):
    tracker = geometry.RectilinearPartitionTracker()
    initial = tracker.update(*_partition())
    domain, cells, medium = _partition(gap=.1 if defect == "unfilled_gap" else 0.)
    if defect == "unfilled_gap":
        medium = []
    elif defect == "overlap":
        cells[0]["upper"][0] = 1.
    elif defect == "one_ulp_overlap":
        cells[0]["upper"][0] = np.nextafter(.8, 1.)
    elif defect == "outside":
        cells[0]["lower"][0] = -.1
    elif defect == "zero_volume":
        cells[0]["upper"][0] = 0.
    elif defect == "nonfinite":
        cells[0]["upper"][0] = np.inf
    elif defect == "complex":
        cells[0]["upper"][0] = .8 + 1j
    elif defect == "owner_zero":
        cells[0]["owner"] = 0
    elif defect == "owner_fraction":
        cells[0]["owner"] = 1.
    elif defect == "owner_duplicate":
        cells[0]["owner"] = 2
    else:
        cells[0]["shared_interface_id"] = "fabricated"
    with pytest.raises(ValueError):
        tracker.update(domain, cells, medium)
    unchanged = tracker.update(*_partition())
    assert unchanged["formed"] == unchanged["lost"] == []
    assert [item["shared_interface_id"] for item in unchanged["interfaces"]] == [
        item["shared_interface_id"] for item in initial["interfaces"]]


def test_input_permutation_does_not_change_owner_aligned_geometry():
    domain, cells, medium = _partition()
    first = geometry.RectilinearPartitionTracker().update(domain, cells, medium)
    second = geometry.RectilinearPartitionTracker().update(domain, cells[::-1], medium)
    assert first["owners"] == second["owners"]
    np.testing.assert_array_equal(first["areas"], second["areas"])
    np.testing.assert_array_equal(first["volumes"], second["volumes"])
    assert first["formed"] == second["formed"]


def test_closed_cell_meshes_have_outward_normals_and_independent_signed_volumes():
    result = geometry.RectilinearPartitionTracker().update(*_partition())
    for owner, volume in zip(result["owners"], result["volumes"]):
        mesh = result["meshes"][owner]
        vertices, triangles = mesh["vertices"], mesh["triangles"]
        assert vertices.shape == (8, 3) and triangles.shape == (12, 3)
        center = vertices.mean(axis=0)
        faces = vertices[triangles]
        normals = np.cross(faces[:, 1] - faces[:, 0], faces[:, 2] - faces[:, 0])
        assert np.all(np.einsum("ij,ij->i", normals, faces.mean(axis=1) - center) > 0)
        edges = {}
        for face in triangles:
            for first, second in zip(face, np.roll(face, -1)):
                edges.setdefault(tuple(sorted((first, second))), []).append((first, second))
        assert len(edges) == 18
        assert all(len(edge) == 2 and edge[0] == edge[1][::-1] for edge in edges.values())
        centered = faces - center
        signed_volume = np.einsum("ij,ij->i", centered[:, 0],
                                 np.cross(centered[:, 1], centered[:, 2])).sum() / 6
        assert signed_volume == pytest.approx(volume, rel=1e-14)


def test_zero_permeability_is_not_a_geometric_contact_deletion():
    tracker = geometry.RectilinearPartitionTracker()
    assert "permeability" not in inspect.signature(tracker.update).parameters
    result = tracker.update(*_partition())
    for interface in result["interfaces"]:
        assert interface["area"] > 0
        measured = geometry.measure_interface(dict(interface, relationship="shared"))
        assert geometry.direct_conductance(measured, 0.) == 0.
    assert len(result["interfaces"]) == 5
