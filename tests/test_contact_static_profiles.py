import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest


MODULE = (Path(__file__).resolve().parents[1]/
          "archive/study-runs/2026-11-07-contact-calibration/static_profiles.py")
spec = importlib.util.spec_from_file_location("contact_static_profiles", MODULE)
static = importlib.util.module_from_spec(spec)
spec.loader.exec_module(static)


def config():
    return dict(interface_width=.0425, surface_tension=2., radius=.2,
        static_gap_range=[-.2, .4], static_samples=41,
        branches=[dict(key="repulsion_only", adhesion=0., repulsion=3.),
            dict(key="legacy", adhesion=4., repulsion=3.),
            dict(key="area_scaled", adhesion=8., repulsion=6.),
            dict(key="stronger", adhesion=32., repulsion=3.)])


@pytest.mark.parametrize("width,adhesion,repulsion", [(.085,4.,3.),(.0425,32.,3.),
                                                     (.06375,8.,6.),(.0425,0.,3.)])
def test_zero_gap_exact_planar_identities(width, adhesion, repulsion):
    numerical = static.pair_state(0., width, adhesion, repulsion)
    expected = static.zero_gap_identities(width, adhesion, repulsion)
    assert numerical["energy_per_area"] == pytest.approx(expected["energy_per_area"], abs=1e-12)
    assert numerical["derivative_per_area"] == pytest.approx(-repulsion/12, abs=1e-12)
    assert numerical["separating_force_per_area"] == pytest.approx(repulsion/12, abs=1e-12)


@pytest.mark.parametrize("gap", [-.05, .0, .035, .12])
def test_analytic_derivative_matches_independent_gap_finite_difference(gap):
    step = 1e-6
    left = static.pair_state(gap-step, .0425, 32., 3.)
    right = static.pair_state(gap+step, .0425, 32., 3.)
    center = static.pair_state(gap, .0425, 32., 3.)
    difference = (right["energy_per_area"]-left["energy_per_area"])/(2*step)
    assert center["derivative_per_area"] == pytest.approx(difference, rel=2e-7, abs=1e-9)


def test_registered_scaled_branch_preserves_minimum_gap_and_doubles_depth():
    panel = static.evaluate_panel(config())
    original = panel["branches"]["legacy"]
    scaled = panel["branches"]["area_scaled"]
    assert original["minimum"]["stationary"] and scaled["minimum"]["stationary"]
    assert scaled["minimum"]["gap"] == pytest.approx(original["minimum"]["gap"], abs=1e-9)
    assert scaled["minimum"]["well_depth_below_zero"] == pytest.approx(
        2*original["minimum"]["well_depth_below_zero"], rel=1e-10)
    np.testing.assert_allclose(scaled["curve"]["energy_per_area"],
                               2*np.array(original["curve"]["energy_per_area"]), rtol=1e-12)


def test_repulsion_only_has_no_false_stationary_binding_state():
    branch = static.evaluate_panel(config())["branches"]["repulsion_only"]
    assert branch["minimum"]["boundary_minimum"]
    assert not branch["minimum"]["stationary"]
    assert not branch["minimum"]["has_attractive_well"]
    assert branch["minimum"]["well_depth_below_zero"] == 0.
    assert branch["extrema"] == []
    assert np.all(np.array(branch["curve"]["separating_force_per_area"]) > 0.)


def test_positive_gap_minimum_is_distinct_from_zero_contour_contact():
    branch = static.evaluate_panel(config())["branches"]["stronger"]
    assert branch["minimum"]["stationary"]
    assert branch["minimum"]["gap"] > 0
    assert branch["minimum"]["energy_per_area"] < 0
    assert branch["zero_gap"]["analytic"]["energy_per_area"] > 0
    assert branch["minimum"]["depth_relative_to_two_free_surfaces"] == pytest.approx(.07616794, rel=1e-6)


def test_surface_energy_and_profile_units_are_reported():
    panel = static.evaluate_panel(config())
    assert panel["continuum_free_surface_sigma"] == pytest.approx(.085*np.sqrt(2)/6)
    assert panel["logistic_length"] == pytest.approx(.0425/np.sqrt(2))
    assert panel["units"]["derivative_per_area"] == "model_energy/model_length^3"
    json.dumps(panel, allow_nan=False)


def test_large_positive_gap_tends_to_zero_reference():
    close = static.pair_state(.2, .0425, 4., 3.)
    far = static.pair_state(.4, .0425, 4., 3.)
    assert abs(far["energy_per_area"]) < 1e-9
    assert abs(far["energy_per_area"]) < abs(close["energy_per_area"])


@pytest.mark.parametrize("change", [dict(interface_width=0.),dict(surface_tension=-1.),
    dict(static_gap_range=[0.,.4]),dict(static_samples=10),dict(static_samples=True)])
def test_invalid_registered_controls_rejected(change):
    with pytest.raises(ValueError):
        static.evaluate_panel(config() | change)


def test_duplicate_branches_and_nonfinite_profiles_rejected():
    value = config()
    value["branches"].append(value["branches"][0].copy())
    with pytest.raises(ValueError):
        static.evaluate_panel(value)
    with pytest.raises(ValueError):
        static.pair_state(np.nan, .0425, 4., 3.)
