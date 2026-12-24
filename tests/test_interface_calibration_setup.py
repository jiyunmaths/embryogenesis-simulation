import copy

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import expit

from embryo.development_reference import ReferenceDevelopment
from embryo.interface_calibration_setup import (
    PLANAR_PROFILE_INTEGRAL, REFERENCE_WIDTH, advance, make_case)
from embryo.mechanical_calibration_metrics import observe
from embryo.model import occupancy
from embryo.polarity import flux_divergence


def specification(**changes):
    return dict(kind="single", preparation="isolated", radius=.2, interface_width=.085,
                grid=32, extent=1.12, dt=.001875) | changes


@pytest.mark.parametrize("width", [.085, .06375, .0425])
@pytest.mark.parametrize("radius", [.2, .4])
def test_actual_volume_and_constant_planar_tension_across_widths(width, radius):
    sim = make_case(specification(interface_width=width, radius=radius))
    field = sim.phi.astype(float) + sim.phase_carry
    wanted = 4 * np.pi * radius ** 3 / 3
    assert occupancy(field).sum() * sim.dx ** 3 == pytest.approx(wanted, rel=1e-9)
    assert sim.target.tolist() == [wanted]
    gamma = REFERENCE_WIDTH / width
    assert sim.config.surface_tension == pytest.approx(gamma)
    assert sim.interface_mobility == pytest.approx(gamma)
    assert sim.config.dt == pytest.approx(gamma * sim.physical_dt)
    setup = sim.compaction_setup
    assert setup["planar_sigma"] == pytest.approx(REFERENCE_WIDTH * PLANAR_PROFILE_INTEGRAL, rel=2e-15)
    assert setup["planar_sigma_relative_error"] < 2e-15
    assert setup["initial_energy"]["total"] > 0
    assert setup["initial_energy"]["volume"] < 1e-20
    assert setup["axial_contour_geometry"]["resolved"]


@pytest.mark.parametrize("width", [.085, .06375, .0425])
def test_sigma_formula_matches_integrated_planar_profile_energy(width):
    gamma = REFERENCE_WIDTH / width
    def density(x):
        p = expit(-np.sqrt(2) * x / width)
        derivative = -np.sqrt(2) / width * p * (1 - p)
        return gamma * (.5 * width ** 2 * derivative ** 2 + p ** 2 * (1 - p) ** 2)
    integrated = quad(density, -20 * width, 20 * width, epsabs=1e-12, epsrel=1e-12)[0]
    assert integrated == pytest.approx(REFERENCE_WIDTH * PLANAR_PROFILE_INTEGRAL, rel=2e-12)


def test_native_method_is_inherited_and_advance_preserves_physical_clock():
    sim = make_case(specification(interface_width=.0425, end=1.5))
    assert type(sim).mechanical_step is ReferenceDevelopment.mechanical_step
    oracle = copy.deepcopy(sim)
    oracle.mechanical_step()
    advance(sim)
    assert np.array_equal(sim.phi, oracle.phi)
    assert np.array_equal(sim.phase_carry, oracle.phase_carry)
    assert sim.step_number == 1
    assert sim.time == sim.physical_dt
    assert sim.time != sim.config.dt
    assert sim.interface_scaled_time == pytest.approx(4 * sim.time)
    assert sim.compaction_setup["scaled_time"]["declared_end_value"] == 6.
    assert observe(sim)["time"] == sim.physical_dt


def test_one_step_scales_the_whole_native_force_including_pressure():
    sim = make_case(specification(interface_width=.06375))
    # Deliberate test perturbation makes the pressure contribution nonzero.
    sim.target *= 1.02
    phi = sim.phi[0]
    derivative = 2 * phi * (1 - phi) * (1 - 2 * phi)
    gamma = np.full_like(phi, sim.config.surface_tension, dtype=float)
    force = (sim.config.interface_width ** 2 * flux_divergence(phi, gamma, sim.dx)
             - gamma * derivative)
    pressure = sim.config.volume_stiffness * (sim.target[0] - sim.volumes()[0]) / sim.target[0]
    assert pressure > .1
    force += pressure * 6 * phi * (1 - phi)
    expected = (phi.astype(float) +
                (sim.phase_carry[0] + sim.interface_mobility * sim.physical_dt * force))
    advance(sim)
    actual = sim.phi[0].astype(float) + sim.phase_carry[0]
    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-16)


def test_narrower_epsilon_controls_actual_profile_transition_width():
    measured = []
    for width in (.085, .06375, .0425):
        sim = make_case(specification(radius=.4, grid=48, interface_width=width))
        p = sim.phi[0].astype(float) + sim.phase_carry[0]
        line = p[:, 23:25, 23:25].mean(axis=(1, 2))
        coordinate = (np.arange(48) + .5) * sim.dx - sim.config.extent
        positive = coordinate >= 0
        def crossing(value):
            return np.interp(value, line[positive][::-1], coordinate[positive][::-1])
        measured.append(crossing(.25) - crossing(.75))
    assert measured[0] > measured[1] > measured[2] > 0
    assert measured[2] / measured[0] == pytest.approx(.5, abs=.08)


def test_passive_single_cell_arrays_and_rng_states_are_consistent():
    sim = make_case(specification())
    streams = np.random.SeedSequence(sim.config.seed).spawn(3)
    for actual, seed in zip((sim.rng, sim.fate_rng, sim.signal_rng), streams):
        assert actual.bit_generator.state == np.random.default_rng(seed).bit_generator.state
    assert sim.ids.tolist() == [0] and sim.parents.tolist() == [-1]
    assert sim.last_contact.shape == (1, 1)
    assert sim.chemical_correction.shape == (2, 1)
    assert sim.polarity.shape == (1, 3)
    assert np.isinf(sim.due).all() and not sim.divisions
    assert not sim.config.feedback and not sim.config.polarity_enabled
    assert not sim.config.signaling and not sim.config.differentiation


@pytest.mark.parametrize("changes", [dict(kind="doublet"), dict(preparation="tangent"),
    dict(interface_width=0), dict(interface_width=float("nan")), dict(dt=False),
    dict(reference_width=.08), dict(reference_surface_tension=2.),
    dict(interface_width=.0425, surface_tension=1.),
    dict(interface_width=.0425, mobility=1.),
    dict(interface_width=.0425, interface_mobility=1.),
    dict(feedback=True), dict(polarity_tension=.35), dict(volume_stiffness=10.),
    dict(grid=32.5), dict(radius=0), dict(radius=2.), dict(seed=True)])
def test_invalid_or_inconsistent_control_specifications_are_rejected(changes):
    with pytest.raises(ValueError):
        make_case(specification(**changes))


def test_inconsistent_update_coefficient_cannot_silently_change_physical_time():
    sim = make_case(specification(interface_width=.0425))
    sim.config.dt = sim.physical_dt
    with pytest.raises(ValueError, match="consistently prepared"):
        advance(sim)
