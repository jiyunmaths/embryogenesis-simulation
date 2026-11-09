"""Local equation and derivative checks; no scientific integrations."""
import itertools

import numpy as np
import pytest

from embryo.tristable import EndogenousPairCircuit, TristableCircuit


P = dict(vsg1=1.202, vsg2=1., vsn1=.856, vsn2=1., vsfr1=2.8, vsfr2=2.8,
         va=20., vin=3.3, kdg=1., kdn=1., kdfr=1., Kag1=.28, Kag2=.55,
         Kan=.55, Kin2=2., Kig=2., Kin1=.28, Kafr=.5, Kifr=.5, Ka=.7, Ki=.7,
         Kd=2., r=3, s=4, q=4, u=3, v=4, w=4)


def test_author_zero_gene_initial_condition_matches_unfactored_equations():
    expected = [1.202 * .25**3 / (.28**3 + .25**3),
                .856 * .28**3 / (.28**3 + .25**3), 0.,
                20 * 2.8 * .06 / 2.06 * .75 / 1.45 - 3.3 * .25 / .95]
    np.testing.assert_allclose(TristableCircuit(P, .06).rhs([0., 0., 2.8, .25]),
                               expected, rtol=1e-14, atol=1e-14)


@pytest.mark.parametrize('autoactivation', [True, False])
def test_analytic_jacobian_matches_complex_step_and_finite_difference(autoactivation):
    model = TristableCircuit(P, .06, autoactivation)
    states = [np.zeros(4), model.upper_bounds,
              np.array([.3, 1.2, 2.8, .25])]
    states.extend(np.random.default_rng(20261109).uniform(.01, .99, (12, 4)) * model.upper_bounds)
    for y in states:
        complex_jac = np.column_stack([
            model.rhs(y.astype(complex) + 1e-25j * axis).imag / 1e-25
            for axis in np.eye(4)])
        np.testing.assert_allclose(model.jacobian(y), complex_jac, rtol=1e-12, atol=2e-14)
    y = states[2]
    finite_jac = np.column_stack([
        (model.rhs(y + 1e-6 * axis) - model.rhs(y - 1e-6 * axis)) / 2e-6
        for axis in np.eye(4)])
    np.testing.assert_allclose(model.jacobian(y), finite_jac, rtol=2e-7, atol=1e-9)


@pytest.mark.parametrize('autoactivation', [True, False])
def test_physical_box_faces_point_inward(autoactivation):
    model = TristableCircuit(P, .06, autoactivation)
    np.testing.assert_array_equal(model.physical_bounds[:, 0], np.zeros(4))
    np.testing.assert_allclose(model.upper_bounds, [2.202, 1.856, 5.6, 1.])
    for face in range(4):
        for rest in itertools.product([0., .25, .5, .75, 1.], repeat=3):
            y = np.insert(rest, face, 0.) * model.upper_bounds
            assert model.rhs(y)[face] >= -1e-14
            y[face] = model.upper_bounds[face]
            assert model.rhs(y)[face] <= 1e-14


def test_ablation_removes_only_both_self_activation_terms_and_keeps_parameters():
    on, off = TristableCircuit(P, .06), TristableCircuit(P, .06, False)
    G, N, R, E = y = np.array([.8, .5, 2., .3])
    expected = [P['vsg2'] * G**4 / (P['Kag2']**4 + G**4) / (1 + (N / P['Kig'])**4),
                P['vsn2'] * N**4 / (P['Kan']**4 + N**4) / (1 + (G / P['Kin2'])**4), 0., 0.]
    np.testing.assert_allclose(on.rhs(y) - off.rhs(y), expected, atol=1e-15)
    assert on.parameters == off.parameters == P
    np.testing.assert_array_equal(on.upper_bounds, off.upper_bounds)


def test_author_parameter_aliases_are_explicit_and_conflicts_rejected():
    aliases = {**P, 'vi': P['vin'], 'kdf': P['kdfr']}
    del aliases['vin'], aliases['kdfr']
    assert TristableCircuit(aliases, .06).parameters == P
    with pytest.raises(ValueError, match='Conflicting'):
        TristableCircuit({**P, 'vi': 4.}, .06)


@pytest.mark.parametrize('bad', [0., -1., np.nan, np.inf, 1j, [1.], '1', None])
def test_invalid_parameters_and_signals_are_rejected(bad):
    with pytest.raises(ValueError): TristableCircuit({**P, 'Ka': bad}, .06)
    with pytest.raises(ValueError): TristableCircuit(P, bad)


def test_schema_state_and_solver_iterates():
    with pytest.raises(ValueError): TristableCircuit({**P, 'extra': 1.}, .06)
    with pytest.raises(ValueError): TristableCircuit({**P, 'r': 2.5}, .06)
    with pytest.raises(ValueError): TristableCircuit(P, .06, 'off')
    model = TristableCircuit(P, .06)
    for y in [[1., 2.], [1., 2., 3., np.nan]]:
        with pytest.raises(ValueError): model.rhs(y)
        with pytest.raises(ValueError): model.jacobian(y)
    assert np.isfinite(model.rhs([-1e-14, 0., 2.8, 1. + 1e-14])).all()


L = dict(vsf=.6, Kaf=5., z=4, kdf=.0825, basal=0.)


def literal_two_cell_rhs(y, gamma):
    """Independent ten-state transcription: [G,N,R,E,F] for each cell."""
    out = np.zeros_like(y)
    mean = (y[4] + y[9]) / 2
    for k, signal in ((0, (1 - gamma) * mean), (5, (1 + gamma) * mean)):
        G, N, R, E, F = y[k:k + 5]
        out[k:k + 5] = [
            (1.202 * E**3 / (.28**3 + E**3) + G**4 / (.55**4 + G**4)) * 2**4 / (2**4 + N**4) - G,
            (.856 * .28**3 / (.28**3 + E**3) + N**4 / (.55**4 + N**4)) * 2**4 / (2**4 + G**4) - N,
            2.8 * G / (.5 + G) + 2.8 * .5 / (.5 + N) - R,
            20 * R * signal / (2 + signal) * (1 - E) / (.7 + 1 - E) - 3.3 * E / (.7 + E),
            .6 * N**4 / (5**4 + N**4) - .0825 * F]
    return out


def test_mean_pool_is_exact_projection_of_literal_two_compartment_equations():
    model = EndogenousPairCircuit(P, L, .3)
    for y in np.random.default_rng(25).uniform(.01, .99, (8, 9)) * model.upper_bounds:
        # Distinct compartments are retained in the literal equations; only their mean is needed.
        ten = np.r_[y[:4], .7 * y[8], y[4:8], 1.3 * y[8]]
        d = literal_two_cell_rhs(ten, .3)
        np.testing.assert_allclose(model.rhs(y), np.r_[d[:4], d[5:9], (d[4] + d[9]) / 2], atol=1e-15)
    assert model.jacobian(y)[5, 3] == 0 and model.jacobian(y)[5, 7] != 0


@pytest.mark.parametrize('autoactivation', [True, False])
def test_pair_analytic_jacobians_bounds_and_continuous_ligand_budget(autoactivation):
    model = EndogenousPairCircuit(P, L, -.2, autoactivation)
    assert model.upper_bounds[-1] == pytest.approx(.6 * 1.856**4 / (5**4 + 1.856**4) / .0825)
    rng = np.random.default_rng(73)
    states = [np.zeros(9), model.upper_bounds, *rng.uniform(.01, .99, (8, 9)) * model.upper_bounds]
    for y in states:
        z = np.r_[y, .03, .02]
        numerical = np.column_stack([model.augmented_rhs(z.astype(complex) + 1e-25j * a).imag / 1e-25 for a in np.eye(11)])
        np.testing.assert_allclose(model.augmented_jacobian(z), numerical, rtol=2e-12, atol=2e-14)
        d = model.augmented_rhs(z)
        assert d[8] - d[9] + d[10] == pytest.approx(0., abs=1e-17)
    for face in range(9):
        for scale in rng.uniform(0., 1., (15, 9)):
            y = scale * model.upper_bounds
            y[face] = 0.
            assert model.rhs(y)[face] >= -1e-14
            y[face] = model.upper_bounds[face]
            assert model.rhs(y)[face] <= 1e-14
    np.testing.assert_allclose(model.budget_error(np.array([.066, .076]), [0., .03], [0., .02]), 0., atol=1e-15)
    assert model.budget_residual(np.r_[np.zeros(8), .076], [.03, .02], np.r_[np.zeros(8), .066]) < 1e-15
    np.testing.assert_array_equal(model.budget_initial, np.zeros(2))


def test_exchange_symmetry_and_uniform_mode_block_spectra_without_root_search():
    model = EndogenousPairCircuit(P, L, .35)
    y = np.array([.2, 1.1, 2.2, .2, 1.3, .5, 2.8, .6, .066])
    perm = np.r_[np.arange(4, 8), np.arange(4), 8]
    other = EndogenousPairCircuit(P, L, -.35)
    np.testing.assert_allclose(other.rhs(y[perm]), model.rhs(y)[perm])
    np.testing.assert_allclose(other.jacobian(y[perm]), model.jacobian(y)[np.ix_(perm, perm)])
    assert not model.uniform_spectrum(np.r_[y[:4], y[:4], y[8]])['eligible']
    uniform = EndogenousPairCircuit(P, L, 0.)
    result = uniform.uniform_spectrum(np.r_[y[:4], y[:4], y[8]])
    assert result['eligible'] and result['block_error'] < 1e-12
    assert len(result['symmetric_eigenvalues']) == 5 and len(result['antisymmetric_eigenvalues']) == 4
    assert not uniform.uniform_spectrum(y)['eligible']


def test_optional_signal_preserves_default_and_pair_rejects_invalid_parameters():
    y = [.3, .5, 2., .4]
    model = TristableCircuit(P, .06)
    np.testing.assert_array_equal(model.rhs(y), model.rhs(y, .06))
    np.testing.assert_array_equal(model.jacobian(y), model.jacobian(y, .06))
    np.testing.assert_allclose(model.signal_derivative(y), model.rhs(y, .06 + 1e-25j).imag / 1e-25)
    for p, gamma in [({**L, 'z': 2.5}, 0.), ({**L, 'basal': -1.}, 0.), (L, 1.), (L, np.nan)]:
        with pytest.raises(ValueError): EndogenousPairCircuit(P, p, gamma)
