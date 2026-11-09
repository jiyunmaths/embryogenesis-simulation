"""Meaningful numerical and intervention checks for the frozen CPU screen."""
import numpy as np
import pytest
from scipy.optimize._numdiff import approx_derivative

from embryo.phenotype_screen import VARIANTS, classifications, compare, equations, solve
from embryo.regulatory_response import network


def snapshot(n=2):
    v = np.linspace(.8, 1.2, n)
    c = np.vstack((np.linspace(3.8, 4.6, n), np.linspace(.25, .20, n), np.linspace(3., 5., n)))
    return dict(time=15.3, ids=list(range(n)), addresses=[str(i) for i in range(n)],
                volumes=v.tolist(), conductance=(.1*(np.ones((n, n))-np.eye(n))).tolist(),
                secretion=(v*np.linspace(.16, .075, n)).tolist(), uptake=(.05*v).tolist(),
                amounts=(c*np.stack((v, v, .1*v))).tolist(),
                config=dict(eta=.1, theta=.5, alpha=10., K=.9, tau_g=.1, tau_f=.1, length_squared=.4))


def settings():
    return dict(duration=.3, interval=.025, max_step=.025,
                tolerances=dict(original=[1e-9, 1e-11], tighter=[1e-11, 1e-13]),
                limits=dict(budget=1e-8, negative_scaled=1e-10, stationarity=1e-8))


@pytest.mark.parametrize('mode', ['full', 'quasisteady'])
@pytest.mark.parametrize('case,phase', [
    (dict(name='native'), dict(signal_scale=1., signal_offset=0.)),
    (dict(name='half', q_factor=.5, g_factor=.5), dict(signal_scale=.9, signal_offset=2.)),
    (dict(name='zero', n_factor=0., g_factor=0., q_factor=0.), dict(signal_scale=0., signal_offset=50.)),
])
def test_analytic_jacobian_against_independent_finite_difference(mode, case, phase):
    s = snapshot(); rhs, jac, geo = equations(s, case, mode, phase)
    initial = np.r_[np.array(s['amounts']).ravel(), 0., 0., 0.] if mode == 'full' else np.array(s['amounts'])[:2].ravel()
    finite = approx_derivative(lambda y: rhs(0., y), initial, method='3-point')
    np.testing.assert_allclose(jac(0., initial), finite, rtol=3e-6, atol=3e-7)


def test_native_full_equations_equal_retained_project_amount_equations():
    s = snapshot(); model = network(s)
    rhs, jac, _ = equations(s, dict(name='native'), 'full', {})
    a = np.array(s['amounts']).ravel(); y = np.r_[a, 0., 0., 0.]
    np.testing.assert_allclose(rhs(0., y)[:len(a)], model.rhs(a), rtol=1e-14, atol=1e-13)
    np.testing.assert_allclose(jac(0., y)[:len(a), :len(a)], model.jacobian(a), rtol=1e-14, atol=1e-12)
    # Internal exchange sums to zero; source and losses match the independent model.
    terms = model.signal_terms(a[:model.n]/model.volumes, a[2*model.n:])
    np.testing.assert_allclose(rhs(0., y)[-3:], [terms['secretion'].sum(), terms['bulk_loss'].sum(), terms['uptake_loss'].sum()])


def test_sensed_signal_offset_changes_no_ligand_rhs_or_budget():
    s = snapshot(); a = np.r_[np.array(s['amounts']).ravel(), 0., 0., 0.]
    plain = equations(s, dict(name='native'), 'full', {})[0](0., a)
    high = equations(s, dict(name='high'), 'full', dict(signal_offset=50.))[0](0., a)
    block = equations(s, dict(name='block'), 'full', dict(signal_scale=0.))[0](0., a)
    assert not np.array_equal(plain[:4], high[:4])
    np.testing.assert_array_equal(plain[4:], high[4:])
    np.testing.assert_array_equal(plain[4:], block[4:])


def test_full_null_production_has_exact_analytic_ligand_decay_without_qs_reset():
    s = snapshot(1); c = settings(); c['duration'] = .2
    # No endogenous production: the existing extracellular stock must decay,
    # while the QS reduction instead declares its instantaneous elimination.
    case = dict(name='acute_source_off', q_factor=0.)
    full = solve(s, case, 'Radau_tighter', 'full', c)
    reduced = solve(s, case, 'Radau_tighter', 'quasisteady', c)
    v = s['volumes'][0]; E = .1*v
    loss = (.5*E+s['uptake'][0])/E/.1
    expected = np.array(s['amounts'])[2, 0]/E*np.exp(-loss*full['times'])
    np.testing.assert_allclose(full['concentrations'][:, 2, 0], expected, rtol=2e-9, atol=1e-11)
    np.testing.assert_array_equal(full['amounts'][0], np.array(s['amounts']))
    assert reduced['metadata']['source_ligand_projection_max_abs'] == 3.
    assert np.all(reduced['concentrations'][:, 2] == 0.)
    assert reduced['budgets'].shape[1] == 0
    assert full['metadata']['budget_error'] < 1e-12


def test_exact_withdrawal_boundary_preserves_state_and_budgets_all_four_solvers():
    s = snapshot(); c = settings()
    case = dict(name='pulse', segments=[dict(duration=.05),
                dict(duration=.1, signal_offset=50.), dict(duration=.15)])
    results = [solve(s, case, v, 'full', c) for v in VARIANTS]
    for r in results:
        assert r['metadata']['budget_error'] < 1e-11
        assert r['metadata']['clipping_count'] == 0
        for boundary in r['metadata']['boundaries']:
            ix = np.flatnonzero(r['internal_times'] == boundary['time'])
            assert len(ix) == 2
            np.testing.assert_array_equal(r['internal_amount_states'][ix[0]], r['internal_amount_states'][ix[1]])
            # Sensing changes instantly at phase transitions, the chemical stock does not.
            assert np.max(abs(r['internal_signals'][ix[0]]-r['internal_signals'][ix[1]])) == pytest.approx(50.)
        assert compare(results[0]['concentrations'], r['concentrations'])['normalized_absolute'] < 1e-7


def test_qs_uses_physical_unnormalized_kernel_and_stock_projection_is_explicit():
    s = snapshot(); c = settings(); case = dict(name='half', q_factor=.5)
    rhs, jac, geo = equations(s, case, 'quasisteady', {})
    assert not np.allclose(geo['W'].sum(1), 1.)
    r = solve(s, case, 'BDF_tighter', 'quasisteady', c)
    F = r['concentrations'][:, 2]; N = r['concentrations'][:, 0]
    np.testing.assert_allclose(F@geo['H'].T, N*geo['q'], rtol=1e-13, atol=1e-13)
    np.testing.assert_array_equal(r['amounts'][0, :2], np.array(s['amounts'])[:2])
    assert r['metadata']['source_ligand_projection_max_abs'] > .1
    assert r['metadata']['biological_stage_or_germline_claim'] is False


def test_identical_source_and_literal_acute_control_no_hidden_noise_or_floors():
    s = snapshot(); c = settings(); original = np.array(s['amounts']).copy()
    a = solve(s, dict(name='native'), 'Radau_tighter', 'full', c)
    b = solve(s, dict(name='literal', q_factor=1., n_factor=1., g_factor=1.), 'Radau_tighter', 'full', c)
    np.testing.assert_array_equal(a['internal_amount_states'], b['internal_amount_states'])
    np.testing.assert_array_equal(s['amounts'], original)
    s['amounts'][1] = [0., 0.]
    zero = solve(s, dict(name='g_off', g_factor=0.), 'BDF_tighter', 'full', c)
    assert np.all(zero['concentrations'][:, 1] == 0.)


def test_comparison_near_true_zero_has_no_log_floor_or_state_modification():
    a = np.array([0., -1e-14, 1e-12, 1., 2.]); b = np.array([0., 0., 2e-12, 1.+1e-9, 2.])
    aa, bb = a.copy(), b.copy(); result = compare(a, b)
    assert result['log_excluded_count'] == 3
    assert result['positive_part_log_count'] == 2
    assert result['normalized_absolute'] < 2e-9
    np.testing.assert_array_equal(a, aa); np.testing.assert_array_equal(b, bb)


def test_classification_uses_joint_N_G_thresholds_instead_of_N_only_or_log_ratio():
    s = snapshot(); y = np.array([[[9., 9., .1, .1], [.01, 1., 1., .01], [4., 4., 4., 4.]]])
    labels, margins = classifications(y, s['config'])
    np.testing.assert_array_equal(labels['0.2/0.8'], [[1, 0, -1, 0]])
    assert np.all(margins['0.2/0.8'] > 0.)


@pytest.mark.parametrize('case', [dict(name='bad', q_factor=-1.), dict(name='bad', segments=[dict(duration=0.)]),
                                dict(name='bad', segments=[dict(duration=.2, signal_scale=-1.)])])
def test_invalid_intervention_does_not_silently_normalize_or_retry(case):
    with pytest.raises(ValueError):
        solve(snapshot(), case, 'Radau_tighter', 'full', settings())
