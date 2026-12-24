import copy

import numpy as np
import pytest

from embryo.compaction_benchmark import advance, make_case as legacy_case, observe
from embryo.development_reference import ReferenceDevelopment
from embryo.mechanical_calibration_setup import (
    GAP_ABSOLUTE_TOLERANCE, VOLUME_RELATIVE_TOLERANCE, axial_contour_geometry, make_case)
from embryo.model import occupancy


def specification(**changes):
    return dict(kind="doublet", radius=.2, grid=32, extent=1.12, dt=.001875) | changes


@pytest.mark.parametrize("radius", [.2, .4])
@pytest.mark.parametrize("preparation", ["separated", "tangent", "overlap"])
def test_doublets_solve_actual_gap_and_each_discrete_volume(radius, preparation):
    sim = make_case(specification(radius=radius, preparation=preparation))
    p = sim.phi.astype(float) + sim.phase_carry
    volumes = occupancy(p).sum(axis=(1, 2, 3)) * sim.dx ** 3
    assert np.max(abs(volumes / (4 * np.pi * radius ** 3 / 3) - 1)) < VOLUME_RELATIVE_TOLERANCE
    geometry = axial_contour_geometry(p, sim.dx, sim.config.extent)
    assert geometry["resolved"]
    if preparation == "separated":
        assert geometry["gap"] > 0
        assert sim.compaction_setup["initial_center_separation"] == 2 * radius
    else:
        target = 0. if preparation == "tangent" else -.25 * radius
        assert abs(geometry["gap"] - target) < GAP_ABSOLUTE_TOLERANCE
        assert np.array_equal(p[0], p[1, ::-1])
    assert sim.compaction_setup["initial_measured_isocontour_gap"] == geometry["gap"]
    assert sim.compaction_setup["interpolation_method"] == geometry["interpolation"]
    assert sim.compaction_setup["initial_contour_radius"] < radius


def test_tangency_uses_interpolation_rather_than_analytic_contour_radius():
    sim = make_case(specification(preparation="tangent"))
    setup = sim.compaction_setup
    assert abs(setup["initial_isocontour_gap"]) < GAP_ABSOLUTE_TOLERANCE
    assert abs(setup["initial_analytic_isocontour_gap"]) > 1e-4


@pytest.mark.parametrize("radius", [.2, .4])
def test_separated_fields_reproduce_legacy_effective_arrays_exactly(radius):
    spec = specification(radius=radius)
    sim, old = make_case(spec), legacy_case(spec)
    assert np.array_equal(sim.phi, old.phi)
    assert np.array_equal(sim.phase_carry, old.phase_carry)
    assert np.array_equal(sim.target, old.target)


@pytest.mark.parametrize("radius", [.2, .4])
def test_single_cell_has_target_volume_and_complete_cell_sized_state(radius):
    sim = make_case(specification(kind="single", radius=radius))
    p = sim.phi.astype(float) + sim.phase_carry
    assert occupancy(p).sum() * sim.dx ** 3 == pytest.approx(sim.target[0], rel=1e-9)
    assert sim.ids.tolist() == [0]
    assert sim.parents.tolist() == [-1]
    assert sim.polarity.shape == (1, 3)
    assert sim.chemical_correction.shape == (2, 1)
    assert sim.last_contact.shape == (1, 1)
    assert sim.last_exposure.shape == (1,)
    assert np.isinf(sim.due).all() and not sim.divisions
    assert sim.compaction_setup["initial_isocontour_gap"] is None
    assert sim.compaction_setup["axial_contour_geometry"]["resolved"]


def test_reference_update_is_unchanged_and_observe_remains_compatible():
    sim = make_case(specification(preparation="overlap"))
    assert type(sim).mechanical_step is ReferenceDevelopment.mechanical_step
    oracle = copy.deepcopy(sim)
    oracle.mechanical_step()
    advance(sim)
    assert np.array_equal(sim.phi, oracle.phi)
    assert np.array_equal(sim.phase_carry, oracle.phase_carry)
    assert sim.time == sim.config.dt and sim.step_number == 1
    assert len(observe(sim)["volumes"]) == 2
    assert not sim.config.feedback and not sim.config.signaling
    assert not sim.config.differentiation and not sim.config.polarity_enabled
    assert (sim.config.surface_tension, sim.config.adhesion, sim.config.repulsion,
            sim.config.volume_stiffness) == (1., 4., 3., 12.)


def test_construction_consumes_no_random_numbers():
    sim = make_case(specification(preparation="tangent"))
    streams = np.random.SeedSequence(sim.config.seed).spawn(3)
    for actual, seed in zip((sim.rng, sim.fate_rng, sim.signal_rng), streams):
        assert actual.bit_generator.state == np.random.default_rng(seed).bit_generator.state


def test_requested_overlap_is_explicit_and_not_retuned():
    sim = make_case(specification(preparation="overlap", overlap_fraction=.4))
    assert sim.compaction_setup["initial_isocontour_gap"] == pytest.approx(-.08, abs=1e-10)
    assert sim.compaction_setup["overlap_fraction"] == .4


def test_odd_grid_axis_interpolation_and_input_cell_order():
    sim = make_case(specification(preparation="overlap", grid=33))
    p = sim.phi.astype(float) + sim.phase_carry
    first = axial_contour_geometry(p, sim.dx, sim.config.extent)
    reversed_cells = axial_contour_geometry(p[::-1], sim.dx, sim.config.extent)
    assert first["gap"] == pytest.approx(-.05, abs=1e-10)
    assert reversed_cells["gap"] == first["gap"]
    assert reversed_cells["cell_order"] == [1, 0]


def test_unresolved_and_multiple_axial_cores_are_explicit():
    p = np.zeros((2, 16, 16, 16))
    assert not axial_contour_geometry(p, .1, .8)["resolved"]
    p[:, 2:5] = 1.
    p[:, 8:12] = 1.
    outcome = axial_contour_geometry(p, .1, .8)
    assert not outcome["resolved"] and "Multiple" in outcome["reason"]
    assert outcome["gap"] is None


@pytest.mark.parametrize("changes", [
    dict(kind="cube8"), dict(kind="single", preparation="tangent"),
    dict(preparation="unknown"), dict(radius=0), dict(radius=np.nan),
    dict(radius=True), dict(radius=2.), dict(grid=32.5), dict(grid=True),
    dict(interface_width=.09), dict(surface_tension=2.), dict(feedback=True),
    dict(preparation="overlap", overlap_fraction=0),
    dict(preparation="overlap", overlap_fraction=1), dict(overlap_fraction=.2),
])
def test_invalid_or_nonbaseline_specifications_are_rejected(changes):
    with pytest.raises(ValueError):
        make_case(specification(**changes))


def test_unresolved_tiny_cell_is_rejected_before_evolution():
    with pytest.raises(ValueError, match="contour radius|core"):
        make_case(specification(kind="single", radius=.02))


@pytest.mark.parametrize("p,dx,extent", [
    (np.ones((3, 8, 8, 8)), .1, .4),
    (np.ones((2, 8, 8, 7)), .1, .4),
    (np.full((2, 8, 8, 8), np.nan), .1, .4),
    (np.ones((2, 8, 8, 8)), .1, .5),
])
def test_geometry_rejects_invalid_shapes_and_grid_metadata(p, dx, extent):
    with pytest.raises(ValueError):
        axial_contour_geometry(p, dx, extent)
