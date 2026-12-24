import copy

import numpy as np
import pytest

from embryo.contact_calibration_setup import advance, make_case
from embryo.development_reference import ReferenceDevelopment
from embryo.mechanical_calibration_metrics import observe
from embryo.model import occupancy
from embryo.polarity import flux_divergence


def specification(**changes):
    return dict(kind="doublet", preparation="overlap", radius=.2, grid=64,
                extent=.56, dt=.001875, adhesion=4., repulsion=3.) | changes


@pytest.mark.parametrize("grid", [64, 80])
@pytest.mark.parametrize("preparation", ["tangent", "overlap"])
def test_actual_contact_and_discrete_volume_are_solved_on_each_grid(grid, preparation):
    sim = make_case(specification(grid=grid, preparation=preparation))
    p = sim.phi.astype(float) + sim.phase_carry
    volumes = occupancy(p).sum(axis=(1, 2, 3)) * sim.dx ** 3
    assert np.max(abs(volumes / (4 * np.pi * .2 ** 3 / 3) - 1)) < 1e-9
    expected = 0. if preparation == "tangent" else -.05
    assert sim.compaction_setup["initial_isocontour_gap"] == pytest.approx(expected, abs=1e-10)
    assert np.array_equal(p[0], p[1, ::-1])
    assert sim.config.interface_width == .0425
    assert sim.config.surface_tension == 2.
    assert sim.interface_mobility == 2.
    assert sim.config.dt == 2 * sim.physical_dt
    assert sim.compaction_setup["planar_sigma_relative_error"] == 0
    if preparation == "overlap":
        row = observe(sim)
        assert row["doublet_geometry"]["resolved"]
        assert row["doublet_geometry"]["rim_radius"] > 2 * sim.dx


@pytest.mark.parametrize("adhesion,repulsion", [(0., 0.), (4., 0.), (0., 3.), (8., 1.5)])
def test_native_first_step_scales_pressure_and_each_declared_pair_force(adhesion, repulsion):
    sim = make_case(specification(adhesion=adhesion, repulsion=repulsion))
    assert type(sim).mechanical_step is ReferenceDevelopment.mechanical_step
    sim.target *= 1.02  # Test-only perturbation supplies a nonzero pressure force.
    phi = sim.phi
    derivative = 2 * phi * (1 - phi) * (1 - 2 * phi)
    shell = (phi * (1 - phi)) ** 2
    coupling = np.array([[0., adhesion], [adhesion, 0.]])
    attraction = (coupling @ shell.reshape(2, -1)).reshape(phi.shape)
    excluded = np.sum(phi ** 2, axis=0)[None] - phi ** 2
    pressure = sim.config.volume_stiffness * (sim.target - sim.volumes()) / sim.target
    expected = []
    for i in range(2):
        gamma = np.full_like(phi[i], 2., dtype=float)
        force = sim.config.interface_width ** 2 * flux_divergence(phi[i], gamma, sim.dx) - gamma * derivative[i]
        force += pressure[i] * 6 * phi[i] * (1 - phi[i])
        force -= repulsion * phi[i] * excluded[i]
        force += derivative[i] * attraction[i]
        expected.append(phi[i].astype(float) + (sim.phase_carry[i] + 2 * sim.physical_dt * force))
    oracle = copy.deepcopy(sim)
    oracle.mechanical_step()
    advance(sim)
    assert np.array_equal(sim.phi, oracle.phi)
    assert np.array_equal(sim.phase_carry, oracle.phase_carry)
    np.testing.assert_allclose(sim.phi.astype(float) + sim.phase_carry, expected, rtol=0, atol=2e-16)
    assert sim.time == sim.physical_dt and sim.step_number == 1
    assert sim.interface_scaled_time == 4 * sim.time


def test_pair_coefficients_change_force_without_changing_initial_geometry():
    uncoupled = make_case(specification(adhesion=0., repulsion=0.))
    adhesive = make_case(specification(adhesion=8., repulsion=0.))
    repulsive = make_case(specification(adhesion=0., repulsion=3.))
    assert np.array_equal(uncoupled.phi, adhesive.phi)
    assert np.array_equal(uncoupled.phase_carry, repulsive.phase_carry)
    for sim in (uncoupled, adhesive, repulsive):
        advance(sim)
    assert not np.array_equal(uncoupled.phi, adhesive.phi)
    assert not np.array_equal(uncoupled.phi, repulsive.phi)


def test_isolated_control_has_complete_state_and_consumes_no_random_draws():
    sim = make_case(specification(kind="single", preparation="isolated"))
    assert sim.phi.shape == (1, 64, 64, 64)
    assert sim.phase_carry.dtype == np.float64 and sim.phi.dtype == np.float32
    assert sim.last_contact.shape == (1, 1) and sim.last_exposure.shape == (1,)
    assert sim.chemical_correction.shape == (2, 1) and sim.polarity.shape == (1, 3)
    assert sim.ids.tolist() == [0] and sim.parents.tolist() == [-1]
    assert np.isinf(sim.due).all() and not sim.divisions
    assert not sim.config.feedback and not sim.config.polarity_enabled
    assert not sim.config.signaling and not sim.config.differentiation
    streams = np.random.SeedSequence(sim.config.seed).spawn(3)
    for actual, seed in zip((sim.rng, sim.fate_rng, sim.signal_rng), streams):
        assert actual.bit_generator.state == np.random.default_rng(seed).bit_generator.state
    assert observe(sim)["nearest_center_distance"] == [None]


@pytest.mark.parametrize("changes", [dict(kind="cube8"), dict(preparation="separated"),
    dict(adhesion=-1), dict(repulsion=-1), dict(adhesion=np.nan), dict(repulsion=np.inf),
    dict(adhesion=True), dict(interface_width=.085), dict(surface_tension=1.),
    dict(mobility=1.), dict(reference_width=.08), dict(dt=False), dict(grid=64.5),
    dict(overlap_fraction=.1), dict(preparation="tangent", overlap_fraction=.25),
    dict(kind="single", preparation="isolated", adhesion=0.),
    dict(kind="single", preparation="isolated", repulsion=0.), dict(feedback=True)])
def test_invalid_or_inconsistent_specs_are_rejected(changes):
    with pytest.raises(ValueError):
        make_case(specification(**changes))


def test_physical_clock_cannot_be_silently_replaced_by_update_coefficient():
    sim = make_case(specification())
    sim.config.dt = sim.physical_dt
    with pytest.raises(ValueError, match="consistently prepared"):
        advance(sim)
