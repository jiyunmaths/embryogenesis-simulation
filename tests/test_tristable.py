"""Local equation and derivative checks; no scientific integrations."""
import itertools

import numpy as np
import pytest

from embryo.tristable import TristableCircuit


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
