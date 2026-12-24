"""Meaningful comparisons against the actual reference, not a copied stencil."""
import copy
import sys
from pathlib import Path

import numpy as np
import pytest
from numba import config as numba_config, get_num_threads, set_num_threads

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from embryo.contact_calibration_setup import make_case
from passive_numba import PassiveNumbaStepper, mechanical_step


@pytest.fixture(autouse=True)
def one_thread():
    previous = get_num_threads()
    set_num_threads(1)
    yield
    set_num_threads(previous)


def case(count=2, adhesion=4., repulsion=3.):
    return make_case(dict(kind='single' if count == 1 else 'doublet',
        preparation='isolated' if count == 1 else 'overlap',
        grid=32, extent=.56, radius=.2, dt=.0002,
        adhesion=adhesion, repulsion=repulsion))


@pytest.mark.parametrize('adhesion,repulsion', [(0.,3.),(4.,3.),(8.,6.),(32.,3.),(0.,0.)])
@pytest.mark.parametrize('random_field', [False, True])
def test_reference_ten_steps(adhesion, repulsion, random_field):
    reference = case(adhesion=adhesion, repulsion=repulsion)
    if random_field:
        # Non-symmetric, non-equilibrium fields exercise all stencil faces,
        # sum-minus-self cancellation, pressure, clipping and mixed products.
        rng = np.random.default_rng(131)
        reference.phi = rng.uniform(.03, .97, reference.phi.shape).astype(np.float32)
        reference.phase_carry = rng.uniform(-1e-8,1e-8,reference.phi.shape)
        reference.target = reference.volumes() * np.array([1.02,.98])
    candidate = copy.deepcopy(reference)
    stepper = PassiveNumbaStepper(candidate)
    before_rng = copy.deepcopy(candidate.rng.bit_generator.state)
    for _ in range(10):
        reference.mechanical_step()
        stepper.step()
        np.testing.assert_array_equal(candidate.phi, reference.phi)
        np.testing.assert_array_equal(candidate.phase_carry, reference.phase_carry)
        np.testing.assert_array_equal(candidate.phi.astype(float)+candidate.phase_carry,
                                      reference.phi.astype(float)+reference.phase_carry)
        assert candidate.clipped_fraction == reference.clipped_fraction
    assert candidate.rng.bit_generator.state == before_rng
    assert candidate.time == reference.time == 0.


def test_isolated_reference_and_buffer_safety():
    reference = case(count=1)
    candidate = copy.deepcopy(reference)
    stepper = PassiveNumbaStepper(candidate)
    old = candidate.phi.copy()
    input_phi = candidate.phi
    stepper.step()
    np.testing.assert_array_equal(input_phi, old)
    reference.mechanical_step()
    np.testing.assert_array_equal(candidate.phi, reference.phi)
    np.testing.assert_array_equal(candidate.phase_carry, reference.phase_carry)


def test_function_api_reuses_buffers_without_advancing_clock():
    reference = case()
    candidate = copy.deepcopy(reference)
    mechanical_step(candidate)
    owner = candidate._passive_numba_stepper
    reference.mechanical_step()
    for _ in range(2):
        reference.mechanical_step()
        mechanical_step(candidate)
    assert candidate._passive_numba_stepper is owner
    np.testing.assert_array_equal(candidate.phi, reference.phi)
    np.testing.assert_array_equal(candidate.phase_carry, reference.phase_carry)
    assert candidate.time == reference.time == 0.


@pytest.mark.parametrize('threads', [2,4])
def test_parallel_arithmetic_matches_reference(threads):
    if threads > numba_config.NUMBA_NUM_THREADS:
        pytest.skip('Set NUMBA_NUM_THREADS=4 to enable the multicore checks')
    reference = case(adhesion=32., repulsion=3.)
    candidate = copy.deepcopy(reference)
    set_num_threads(threads)
    for _ in range(10):
        reference.mechanical_step()
        mechanical_step(candidate)
        np.testing.assert_array_equal(candidate.phi, reference.phi)
        np.testing.assert_array_equal(candidate.phase_carry, reference.phase_carry)
        assert candidate.clipped_fraction == reference.clipped_fraction


@pytest.mark.parametrize('change', ['feedback','polarity','division','configuration'])
def test_rejects_scope_changes(change):
    sim = case()
    stepper = PassiveNumbaStepper(sim)
    if change == 'feedback': sim.config.feedback = True
    elif change == 'polarity': sim.polarity[0,0] = .1
    elif change == 'division': sim.divisions[0] = {}
    else: sim.config.adhesion += 1.
    with pytest.raises(ValueError): stepper.step()


@pytest.mark.parametrize('count', [1,2])
def test_rejects_cell_count_replacement(count):
    sim = case(count=count)
    stepper = PassiveNumbaStepper(sim)
    if count == 2:
        sim.phi = sim.phi[:1].copy()
        sim.phase_carry = sim.phase_carry[:1].copy()
    else:
        sim.phi = np.repeat(sim.phi,2,axis=0)
        sim.phase_carry = np.repeat(sim.phase_carry,2,axis=0)
    with pytest.raises(ValueError, match='Cell count'):
        stepper.step()


@pytest.mark.parametrize('source', ['phase','carry'])
def test_rejects_active_input_aliasing_cached_output(source):
    sim = case()
    stepper = PassiveNumbaStepper(sim)
    if source == 'phase': sim.phi = stepper.updated
    else: sim.phase_carry = stepper.carry
    with pytest.raises(ValueError, match='alias'):
        stepper.step()


def test_rejects_overlapping_phase_and_carry_inputs():
    sim = case()
    shared = np.zeros(sim.phi.size,dtype=np.float64)
    sim.phase_carry = shared.reshape(sim.phi.shape)
    sim.phi = shared.view(np.float32)[:sim.phi.size].reshape(sim.phi.shape)
    with pytest.raises(ValueError, match='overlap'):
        PassiveNumbaStepper(sim)

