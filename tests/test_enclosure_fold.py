import json
from pathlib import Path

import numpy as np

from embryo import enclosure_fold as ef
from embryo.noise_formation import bounds

CFG = json.loads((Path(__file__).parents[1]/'docs/enclosure_fold_protocol.json').read_text())


def test_graphs_are_regular_and_symmetric():
    for d in (2, 3, 4, 6):
        A = ef.adjacency(16, d)
        assert (A == A.T).all() and (A.sum(1) == d).all() and np.trace(A) == 0
        order = ef.neighbour_order(16, d)
        assert len(order) == d == len(set(order)) and all(A[0, c] == 1 for c in order)
    assert ef.neighbour_order(16, 6) == [1, 15, 2, 14, 3, 13]
    assert ef.neighbour_order(16, 3) == [1, 15, 8]


def test_exchange_conserves_ligand_and_uniform_state_matches_single_cell():
    rng = np.random.default_rng(1)
    A = ef.adjacency(16, 4)
    y = rng.uniform(.05, 1., 80)
    with_g, without = ef.population_rate(CFG, A, .3, y), ef.population_rate(CFG, A, 0., y)
    assert abs((with_g - without)[64:].sum()) < 1e-14
    assert np.array_equal(with_g[:64], without[:64])
    x = np.array([.3, .9, 1.2, .2])
    y = np.concatenate([np.tile(x, 16), np.full(16, .08)])
    rate = ef.population_rate(CFG, A, .3, y)
    assert np.allclose(rate[:64].reshape(16, 4), ef.cell_rate(CFG['parameters'], x, .08), atol=1e-15)


def test_relax_reports_settling_and_failure():
    fun = lambda v: -v
    y, ok, chunks = ef.relax(fun, np.ones(3), dict(solver=dict(CFG['solver'], chunk=50.)), 'BDF')
    assert ok and chunks == 1 and np.abs(y).max() < 1e-8
    y, ok, chunks = ef.relax(lambda v: -1e-6*v, np.ones(3), dict(solver=dict(CFG['solver'], chunk=1., max_chunks=2)), 'BDF')
    assert not ok and chunks == 2


def test_fold_bisection_on_a_known_threshold(monkeypatch):
    # dx/dt = S - 0.3 + x**2 - x**3 keeps its lower stable point only for S < 0.3
    monkeypatch.setattr(ef, 'cell_rate', lambda p, x, S: S - .3 + x**2 - x**3)
    cfg = dict(CFG, fold_bracket=1e-4, solver=dict(CFG['solver'], chunk=200., max_chunks=50))
    out = ef.fold(cfg, 'BDF', -np.ones(4)*.5, .1, .51, lambda x: x[0] < .5)
    assert out['bracketed'] and out['low'] < .3 < out['high'] + 2e-4 and out['high'] - out['low'] <= 1e-4
    assert out['largest_eigenvalue'] < 0
    assert not ef.fold(cfg, 'BDF', -np.ones(4)*.5, .4, .5, lambda x: x[0] < .5)['bracketed']


def test_describe_events_on_manufactured_sweep():
    B = bounds(CFG['parameters'])
    mult = np.array([2., 1.5, 1., .5])
    n = 16
    state = np.zeros((4, n, 4)); state[..., 1] = .5*B[1]; state[..., 0] = .5*B[0]   # coactive
    state[:, [0, 1, 15], 1] = B[1]; state[:, [0, 1, 15], 0] = 0.                    # N cluster
    state[3, 0, 1], state[3, 0, 0] = .5*B[1], .5*B[0]                                # host lost at .5
    state[2:, 1, 1], state[2:, 1, 0] = .5*B[1], .5*B[0]                              # neighbour lost at 1.
    ligand = np.full((4, n), .05); ligand[:3, 0] = [.05, .0995, .0999]
    from embryo.noise_formation import activity_bands
    data = dict(multiplier=mult, state=state, ligand=ligand, cluster=np.array([0, 1, 15]),
                settled=np.ones(4, bool), transport_sum=np.zeros(4),
                codes=activity_bands(state[..., 0], state[..., 1], B))
    out = ef.describe(dict(CFG, narrow_margin=.01), data, .1)
    assert out['host_lost_at'] == .5 and out['host_last_N_at'] == 1. and out['any_cluster_cell_lost_at'] == 1.
    assert out['sustained_at_start'] and out['host_band_after_loss'] == 2
    assert out['narrow_margin_points'] == 2 and out['narrow_margin_range'] == [1., 1.5]
    assert out['at_reference']['cluster_N'] == 2 and abs(out['at_reference']['margin'] - .001) < 1e-12


def test_protocol_grid_and_conditions():
    m = CFG['conductance_multipliers']
    assert m[0] == 2. and m[-1] == .25 and 1. in m and len(m) == 71
    assert sum(len(v) for v in CFG['conditions'].values()) == 19
    assert all(max(v) == int(d) for d, v in CFG['conditions'].items())
