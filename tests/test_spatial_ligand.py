"""Published-circuit numerical fixtures, not a coupled developmental assay."""
import gc
import json
from pathlib import Path
import tracemalloc

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from embryo.spatial_ligand import SpatialLigandCircuit
from embryo.tristable import EndogenousPairCircuit, TristableCircuit


def coefficients():
    config = json.loads((Path(__file__).parents[1]/'docs/endogenous_pair_config.json').read_text())
    return config['parameters'], config['ligand_parameters']


def fixture(n_cells=2, capacities=(1., 2., .5), **kwargs):
    p, ligand = coefficients()
    return SpatialLigandCircuit(p, ligand, capacities, n_cells, **kwargs)


def state(model):
    cells = np.array([[.4+.1*i, .8-.1*i, 2.2+.1*i, .25+.03*i]
                      for i in range(model.n_cells)])
    return np.r_[cells.ravel(), np.linspace(.04, .08, model.n_pools)*model.capacities]


def graph(model):
    g = np.full((model.n_pools, model.n_pools), .3)
    np.fill_diagonal(g, 0.)
    return g


def test_repeated_rhs_and_jacobian_do_not_retain_per_evaluation_arrays():
    model = fixture()
    y, g = np.r_[state(model), .2, .1], graph(model)
    model.augmented_rhs(0., y, g)
    model.augmented_jacobian(0., y, g)
    gc.collect()
    tracemalloc.start()
    try:
        before = tracemalloc.get_traced_memory()[0]
        for _ in range(500):
            model.augmented_rhs(0., y, g)
            model.augmented_jacobian(0., y, g)
        gc.collect()
        retained = tracemalloc.get_traced_memory()[0]-before
    finally:
        tracemalloc.stop()
    assert retained < 256_000


def complex_jacobian(fun, y):
    result = np.empty((len(fun(y)), len(y)))
    for j in range(len(y)):
        perturb = np.zeros(len(y), dtype=complex)
        perturb[j] = 1e-30j
        result[:, j] = np.imag(fun(y+perturb))/1e-30
    return result


def test_full_jacobian_matches_complex_step_with_unequal_capacities():
    model = fixture()
    y, g = state(model), graph(model)
    expected = complex_jacobian(lambda q: model.rhs(.4, q, g), y)
    assert np.allclose(model.jacobian(.4, y, g), expected, rtol=2e-12, atol=2e-12)
    assert model.n_variables == 11
    assert model.n_medium == 1
    assert 'effective' in model.capacity_interpretation


def test_augmented_budget_jacobian_matches_complex_step():
    model = fixture()
    y, g = np.r_[state(model), .2, .1], graph(model)
    expected = complex_jacobian(lambda q: model.augmented_rhs(0., q, g), y)
    assert np.allclose(model.augmented_jacobian(0., y, g), expected, rtol=2e-12, atol=2e-12)
    assert np.array_equal(model.augmented_jacobian(0., y, g)[:, -2:], np.zeros((13, 2)))


def test_production_loss_and_conservative_exchange_have_exact_budget_identity():
    model = fixture()
    y, g = state(model), graph(model)
    rate = model.rhs(0., y, g)
    production, loss = model.ligand_production(y), model.ligand_degradation(y)
    assert production[-1] == 0.
    assert sum(rate[8:]) == pytest.approx(sum(production)-sum(loss), abs=1e-15)
    assert model.loss_rates[-1] == model.ligand_parameters['kdf']
    assert np.allclose(model.rhs(0., y, lambda t:g), rate, atol=0.)


def test_zero_conductance_means_exactly_no_transport_and_local_signals_are_read():
    model = fixture()
    y = state(model)
    zero = np.zeros((3, 3))
    rate = model.rhs(0., y, zero)
    assert np.array_equal(rate[8:], model.ligand_production(y)-model.ligand_degradation(y))
    p, _ = coefficients()
    for i in range(2):
        signal = y[8+i]/model.capacities[i]
        reference = TristableCircuit(p, signal)
        assert np.array_equal(rate[4*i:4*i+4], reference.rhs(y[4*i:4*i+4]))
    altered = y.copy()
    altered[8] *= 2
    changed = model.rhs(0., altered, zero)
    assert changed[3] != rate[3]
    assert np.array_equal(changed[4:8], rate[4:8])
    assert changed[-1] == rate[-1]


def test_symmetric_no_medium_special_case_matches_published_finite_mean_pool():
    p, ligand = coefficients()
    model = SpatialLigandCircuit(p, ligand, [2., 2.], 2)
    pair = EndogenousPairCircuit(p, ligand, gamma=0.)
    cell, F = np.array([.4, .8, 2.2, .25]), .07
    y = np.r_[cell, cell, 2*F, 2*F]
    ref = pair.rhs(np.r_[cell, cell, F])
    derivative = model.rhs(0., y, np.array([[0., .3], [.3, 0.]]))
    assert np.array_equal(derivative[:8], ref[:8])
    assert np.allclose(derivative[8:]/2, ref[8], atol=2e-17)


def test_medium_is_finite_dynamic_and_transmits_without_a_direct_cell_contact():
    model = fixture(capacities=(1., 1., 1.), initial_ligand_amounts=[1., 0., 0.])
    # cell0 -- medium2 -- cell1, no cell0--cell1 contact.
    g = np.array([[0., 0., .5], [0., 0., .5], [.5, .5, 0.]])
    y = np.r_[np.tile([0., 0., 2.8, .25], 2), 1., 0., 0.]
    first = model.rhs(0., y, g)
    assert first[9] == 0.
    assert first[10] > 0.
    second = model.jacobian(0., y, g)@first
    assert second[9] > 0.
    augmented = np.r_[y, 0., 0.]
    solution = solve_ivp(lambda t,q:model.augmented_rhs(t,q,g), [0., .1], augmented,
                         jac=lambda t,q:model.augmented_jacobian(t,q,g), method='Radau', rtol=1e-10, atol=1e-12)
    assert solution.success
    final = solution.y[:, -1]
    assert final[9] > 0.
    assert final[10] > 0.
    assert np.min(final[:model.n_variables]) >= 0
    assert model.budget_residual(final[:-2], final[-2:], y) < 1e-11


def test_physical_box_is_invariant_at_every_coordinate_face():
    model = fixture(initial_ligand_amounts=[.1, .2, .05], medium_loss=0.)
    g = graph(model)
    rng = np.random.default_rng(13)
    for _ in range(3):
        inside = rng.uniform(.1, .9, model.n_variables)*model.upper_bounds
        for j in range(model.n_variables):
            lower, upper = inside.copy(), inside.copy()
            lower[j], upper[j] = 0., model.upper_bounds[j]
            assert model.rhs(0., lower, g)[j] >= -1e-12
            assert model.rhs(0., upper, g)[j] <= 1e-12


def test_uniform_positive_signal_with_losing_source_free_medium_is_not_equilibrium():
    model = fixture()
    cell = [.4, .8, 2.2, .25]
    y = np.r_[cell, cell, .07*model.capacities]
    diagnostic = model.uniform_diagnostic(y, graph(model))
    assert diagnostic['cell_uniform']
    assert diagnostic['signal_uniform']
    assert diagnostic['source_free_medium_positive_loss_obstruction']
    assert not diagnostic['stationary']
    assert not diagnostic['uniform_equilibrium_eligible']
    assert not diagnostic['graph_mode_factorization_assumed']


def test_nonuniform_context_is_not_silently_declared_uniform():
    model = fixture()
    diagnostic = model.uniform_diagnostic(state(model), graph(model))
    assert not diagnostic['cell_uniform']
    assert not diagnostic['signal_uniform']
    assert not diagnostic['uniform_equilibrium_eligible']


def test_optional_autoactivation_ablation_and_medium_loss_are_explicit():
    model = fixture(autoactivation=False, medium_loss=[.02])
    assert model.autoactivation is False
    assert model.loss_rates[-1] == .02
    y = state(model)
    reference = fixture(autoactivation=True, medium_loss=[.02])
    difference = model.rhs(0., y, graph(model))-reference.rhs(0., y, graph(model))
    assert difference[0] < 0 and difference[1] < 0
    assert np.array_equal(difference[8:], np.zeros(3))


@pytest.mark.parametrize('capacities,n_cells', [([1.,0.],1),([1.,np.nan],1),([1.],2),([1.,1.],0),([1.,1.],True)])
def test_invalid_capacities_and_cell_counts(capacities,n_cells):
    with pytest.raises(ValueError):
        fixture(capacities=capacities,n_cells=n_cells)


@pytest.mark.parametrize('loss', [-1., [0.,1.], np.nan])
def test_invalid_medium_loss(loss):
    with pytest.raises(ValueError):
        fixture(medium_loss=loss)


@pytest.mark.parametrize('g', [np.ones((2,2)), [[0.,1.,0.],[.2,0.,0.],[0.,0.,0.]], [[0.,-1.,0.],[-1.,0.,0.],[0.,0.,0.]], np.eye(3)])
def test_invalid_conductances_rejected(g):
    model = fixture()
    with pytest.raises(ValueError):
        model.rhs(0., state(model), g)


def test_bad_state_and_budget_shapes_rejected():
    model = fixture()
    with pytest.raises(ValueError):
        model.rhs(0., np.zeros(10), graph(model))
    with pytest.raises(ValueError):
        model.budget_residual(state(model), [0.], state(model))
    with pytest.raises(ValueError):
        model.uniform_diagnostic(state(model).astype(complex), graph(model))
