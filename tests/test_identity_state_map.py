import json
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose
from scipy.optimize import linear_sum_assignment

from embryo.identity_state_map import StateMap, band, partitions, single_search, stability

CFG = json.loads((Path(__file__).parents[1]/'docs/identity_state_map_protocol.json').read_text())


def fd(fun, x, h=1e-6):
    return np.column_stack([(fun(x+h*e)-fun(x-h*e))/(2*h) for e in np.eye(len(x))])


def test_exact_stationary_recovery_including_zero_signal():
    m = StateMap(CFG)
    for S in [0., .06, .28]:
        for gn in [[0., 0.], [.7, 1.3], m.B[:2]]:
            x = m.recover(gn, S)
            assert_allclose(m.cell.rhs(x, S)[2:], 0., atol=3e-15)
            assert (x >= 0).all() and (x <= m.B).all()


def test_reduced_derivatives_and_shared_source_balance():
    m = StateMap(CFG)
    gn, S = np.array([.7, 1.3]), .06
    f, J, dS = m.reduced(gn, S)
    assert_allclose(J, fd(lambda v: m.reduced(v, S)[0], gn), atol=1e-8)
    assert_allclose(dS, (m.reduced(gn, S+1e-6)[0]-m.reduced(gn, S-1e-6)[0])/2e-6, rtol=1e-7)
    z = np.array([.2, .7, .6, .3, .4])
    f, J = m.group_reduced(z, [5, 11])
    assert_allclose(J, fd(lambda v: m.group_reduced(v, [5, 11])[0], z), atol=1e-8)
    x, F = m.group_state(z, [5, 11])
    full, _ = m.collective(x, F, [5, 11])
    assert_allclose(full[-1], (5*m.source(x[0, 1])+11*m.source(x[1, 1]))/16-m.l['kdf']*F)


def test_grouped_spectrum_accounts_for_all_individual_modes():
    m = StateMap(CFG)
    counts = [2, 3]
    x = np.array([[.2, 1.6, .7, .1], [1.7, .3, 3.8, .4]])
    F = .06
    J = np.zeros((21, 21))
    cells = np.repeat(x, counts, axis=0)
    for i, cell in enumerate(cells):
        J[4*i:4*i+4, 4*i:4*i+4] = m.cell.jacobian(cell, F)
        J[4*i:4*i+4, -1] = m.cell.signal_derivative(cell, F)
        J[-1, 4*i+1] = m.source_derivative(cell[1])/5
    J[-1, -1] = -m.l['kdf']
    full, grouped = np.linalg.eigvals(J), m.group_eigenvalues(x, F, counts)
    a, b = linear_sum_assignment(abs(full[:, None]-grouped[None, :]))
    assert_allclose(full[a], grouped[b], atol=1e-10)
    assert len(grouped) == 21


def test_full_network_derivative_and_conservative_transport():
    m = StateMap(CFG)
    A = np.array([[0., .2, 0.], [.2, 0., .1], [0., .1, 0.]])
    K = np.diag(A.sum(1))-A
    y = np.r_[np.tile([.7, 1.3, 2., .2], 3), [.05, .06, .08]]
    f, J = m.network(y, K)
    assert_allclose(J, fd(lambda u: m.network(u, K)[0], y), atol=1e-8)
    assert abs((K@y[-3:]).sum()) < 1e-15


def test_partitions_and_band_are_not_stability():
    counts = list(partitions(16))
    assert len(counts) == len(set(counts))
    assert all(sum(c) == 16 and len(c) <= 3 and list(c) == sorted(c, reverse=True) for c in counts)
    m = StateMap(CFG)
    x = [.765*m.B[0], .152*m.B[1], 2., .2]
    assert band(x, m.B) == 3
    assert stability([-1., -2.], 1e-6)['stability'] == 'stable'
    assert stability([.1, -2.], 1e-6)['stability'] == 'unstable'


def test_reference_five_roots_and_grid_agreement():
    result = single_search(CFG, .06)
    assert len(result['roots']) == 5
    assert sum(r['stability'] == 'stable' for r in result['roots']) == 3
    assert all(len(s['roots']) == 5 for s in result['stages'].values())
    assert max(r['residual'] for r in result['roots']) <= CFG['limits']['root_residual']


def test_unstable_repeated_cell_modes_are_not_lost():
    m = StateMap(CFG)
    r = next(r for r in single_search(CFG, .06)['roots'] if r['stability'] == 'unstable')
    x = np.array(r['state'])[None, :]
    eig = m.group_eigenvalues(x, .06, [16])
    largest_cell = np.linalg.eigvals(m.cell.jacobian(x[0], .06)).real.max()
    assert largest_cell > 0.
    assert sum(abs(eig.real-largest_cell) < 1e-8) >= 15
    assert stability(eig, 1e-6)['stability'] == 'unstable'


def test_independent_reader_matches_rates_and_detects_bad_eigenvalues():
    from benchmarks.stage_response.identity_state_map_audit import rate, eig_error, bounds
    m = StateMap(CFG)
    assert_allclose(bounds(CFG['parameters']), m.B)
    x = np.array([.8, 1.4, 2., .2])
    assert_allclose(rate(CFG['parameters'], x, .06), m.cell.rhs(x, .06))
    assert eig_error(np.array([-1., -2.]), np.array([-2., -1.])) == 0.
    assert eig_error(np.array([-1., -2.]), np.array([-2., 1.])) >= 1.


def test_fold_solver_reports_a_bifurcation_not_band_exit():
    from embryo.identity_state_map import find_folds
    cfg = json.loads(json.dumps(CFG))
    cfg['single_cell']['fold_seed_count'] = 8
    singles = [single_search(cfg, S) for S in [.053322, .103155]]
    result = find_folds(cfg, singles)
    assert len(result['roots']) >= 2
    assert all(r['ordinary_fold'] for r in result['roots'])
    assert any(r['band'] == 3 for r in result['roots'])
    assert max(r['zero_eigenvalue'] for r in result['roots']) <= cfg['limits']['fold_eigenvalue']
