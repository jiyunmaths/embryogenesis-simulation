"""Manufactured tests only: no experimental values, roots or dynamics."""
import json
from pathlib import Path
import sys

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"benchmarks"/"stage_response"))
from quadrant_feasibility import (CLASSES, classify_quadrants, cut_feasibility,
                                  enumerate_quadrants, reanchored_sigmoid_map)


def test_quadrant_definition_and_equal_is_low():
    assert classify_quadrants([[2, 0], [0, 2], [2, 2], [0, 0], [1, 1]], [1, 1]) == [
        "EPI", "PRE", "DP", "DN", "DN"]


def test_exact_interval_and_signed_margin():
    result = cut_feasibility([[0, 3], [2, 1], [3, 3], [0, 0]], CLASSES)
    assert result["feasible"] is False  # Labels deliberately conflict on N.
    n = result["channels"][0]
    assert n["lower_inclusive"] == 2 and n["upper_exclusive"] == 0
    assert n["signed_margin"] == -2
    assert n["conflict_witness"] == dict(low_row=1, high_row=0, low_value=2., high_value=0.)


def test_feasible_four_class_reconstruction():
    points = [[2, 0], [0, 2], [2, 2], [0, 0]]
    result = cut_feasibility(points, CLASSES)
    assert result["feasible"]
    assert all(c["lower_inclusive"] == 0 and c["upper_exclusive"] == 2
               and c["signed_margin"] == 2 for c in result["channels"])
    assert classify_quadrants(points, [0, 0]) == list(CLASSES)


def test_identical_values_conflicting_labels_have_zero_margin():
    result = cut_feasibility([[1, 2], [1, 2]], ["EPI", "DN"])
    assert not result["feasible"]
    assert result["channels"][0]["signed_margin"] == 0
    assert result["channels"][0]["conflict_witness"]["low_row"] == 1


def test_missing_classes_and_unbounded_sides():
    result = cut_feasibility([[1, 2], [2, 3]], ["EPI", "EPI"])
    assert result["feasible"]
    assert result["channels"][0]["lower_inclusive"] is None
    assert result["channels"][0]["upper_exclusive"] == 1
    assert result["channels"][1]["lower_inclusive"] == 3
    assert result["channels"][1]["upper_exclusive"] is None
    assert all(c["signed_margin"] is None for c in result["channels"])
    json.dumps(result, allow_nan=False)


def test_one_point_has_all_four_attainable_supports():
    result = enumerate_quadrants([[1, 1]])
    assert result["cut_placement_count"] == 4
    assert {tuple(c["support"]) for c in result["combinations"]} == {(c,) for c in CLASSES}
    assert not result["dp_dn_coexistence"]


def test_cut_intervals_include_below_min_and_at_max():
    result = enumerate_quadrants([[1, 2], [3, 4]])
    assert result["channel_cut_intervals"][0] == [
        dict(position=0, lower_inclusive=None, upper_exclusive=1.),
        dict(position=1, lower_inclusive=1., upper_exclusive=3.),
        dict(position=2, lower_inclusive=3., upper_exclusive=None)]
    assert result["cut_placement_count"] == 9


def test_exact_ties_cannot_be_split():
    result = enumerate_quadrants([[1, 1], [1, 1], [2, 0]])
    assert result["channel_unique_counts"] == [2, 2]
    for combination in result["combinations"]:
        for npos, gpos in combination["cut_positions"]:
            cuts = ([0, 1, 2][npos], [-1, 0, 1][gpos])
            labels = classify_quadrants([[1, 1], [1, 1], [2, 0]], cuts)
            assert labels[0] == labels[1]
            counts = combination["counts"]
            assert counts == {label: labels.count(label) for label in CLASSES}
            assert sum(counts.values()) == 3
            assert 2 in counts.values() or 3 in counts.values()


def test_strict_inverse_order_never_has_dp_and_dn():
    for n in (2, 3, 7):
        result = enumerate_quadrants([[i, n-i] for i in range(n)])
        assert not result["dp_dn_coexistence"]
        assert all(not (c["counts"]["DP"] and c["counts"]["DN"])
                   for c in result["combinations"])
    result = enumerate_quadrants([[0, 2], [1, 1], [2, 0]])
    supports = {frozenset(c["support"]) for c in result["combinations"]}
    assert frozenset(["EPI", "PRE", "DP"]) in supports
    assert frozenset(["EPI", "PRE", "DN"]) in supports


def test_concordant_counterexample_allows_dp_and_dn():
    result = enumerate_quadrants([[0, 0], [2, 2]])
    assert result["dp_dn_coexistence"]
    assert any(c["counts"] == dict(EPI=0, PRE=0, DP=1, DN=1) for c in result["combinations"])


def test_strict_monotone_maps_preserve_every_count_combination():
    points = np.array([[-2, 1], [-2, -1], [1, -1], [3, 4]], float)
    transformed = np.column_stack((points[:, 0]**3 + 7, np.exp(points[:, 1])))
    original = enumerate_quadrants(points)
    mapped = enumerate_quadrants(transformed)
    assert original["combinations"] == mapped["combinations"]
    labels = ["PRE", "DN", "EPI", "DP"]
    assert cut_feasibility(points, labels)["feasible"] == cut_feasibility(transformed, labels)["feasible"]


def test_reanchored_maps_preserve_observed_quadrants_but_change_fixed_latent_label():
    observed = [[1, -1], [-1, 1], [1, 1], [-1, -1]]
    assert classify_quadrants(observed, [0, 0]) == list(CLASSES)
    for cut in (4.5, 5.5):
        mapped = reanchored_sigmoid_map(observed, [0, 0], [cut, cut], [1, 2])
        assert np.all((mapped > 0) & (mapped < 10))
        assert classify_quadrants(mapped, [cut, cut]) == list(CLASSES)
    assert classify_quadrants([[5, 5]], [4.5, 4.5]) == ["DP"]
    assert classify_quadrants([[5, 5]], [5.5, 5.5]) == ["DN"]


@pytest.mark.parametrize("points", [[], [1, 2], [[1]], [[1, 2, 3]], [[np.nan, 1]], [[1, np.inf]]])
def test_invalid_points_are_rejected(points):
    for operation in (lambda: enumerate_quadrants(points), lambda: classify_quadrants(points, [0, 0]),
                      lambda: cut_feasibility(points, ["DP"])):
        with pytest.raises(ValueError):
            operation()


def test_unknown_and_wrong_length_labels_are_rejected():
    for labels in ([], ["unknown"], [None], ["EPI", "PRE"]):
        with pytest.raises(ValueError):
            cut_feasibility([[1, 2]], labels)


def test_invalid_cuts_and_mapping_parameters_are_rejected():
    for cuts in ([1], [1, np.nan], [1, 2, 3]):
        with pytest.raises(ValueError):
            classify_quadrants([[1, 2]], cuts)
    for latent, widths, alpha in (([0, 5], [1, 1], 10), ([5, 10], [1, 1], 10),
                                  ([5, 5], [0, 1], 10), ([5, 5], [1, 1], np.inf)):
        with pytest.raises(ValueError):
            reanchored_sigmoid_map([[1, 2]], [0, 0], latent, widths, alpha)
