import json
from pathlib import Path
import numpy as np
from embryo import noise_ring_removal as rr

REPO = Path(__file__).resolve().parents[1]
CFG = json.loads((REPO/'docs/noise_ring_removal_protocol.json').read_text())


def small(**c):
    return dict(CFG, removal_time=1.0, duration=2.0, readout_times=[1.5, 2.0], readout_window=0.25, populations=3, **c)


def test_ring_neighbours_skip_dead_cells():
    alive = np.array([[1, 0, 0, 1, 1, 0], [1, 1, 1, 1, 1, 1], [0, 0, 1, 0, 0, 0]], bool)
    left, right = rr.ring_neighbours(alive)
    assert left[0].tolist() == [4, 1, 2, 0, 3, 5] and right[0].tolist() == [3, 1, 2, 4, 0, 5]
    assert left[1].tolist() == [5, 0, 1, 2, 3, 4] and right[1].tolist() == [1, 2, 3, 4, 5, 0]
    assert left[2].tolist() == list(range(6)) and right[2].tolist() == list(range(6))


def test_intact_ring_matches_parent_arithmetic_bitwise_and_closed_ring_conserves_exchange():
    rng = np.random.default_rng(0)
    x = rng.uniform(.2, 1.5, (2, 6, 4)); x[..., 3] = .3
    F = rng.uniform(.03, .09, (2, 6))
    xi = rng.standard_normal((2, 6, 3))
    a = rr.step(CFG, x, F, None, 1/300, .0025, xi)
    b = rr.step(CFG, x, F, rr.ring_neighbours(np.ones((2, 6), bool)), 1/300, .0025, xi)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    alive = np.array([[1, 0, 1, 1, 0, 1], [1, 1, 1, 0, 1, 1]], bool)
    left, right = rr.ring_neighbours(alive)
    exchange = np.take_along_axis(F, left, -1)+np.take_along_axis(F, right, -1)-2*F
    assert np.abs((exchange*alive).sum(-1)).max() < 1e-15 and np.abs(exchange[~alive]).max() == 0


def test_dead_cells_do_not_influence_the_living():
    rng = np.random.default_rng(1)
    x = rng.uniform(.2, 1.5, (1, 6, 4)); x[..., 3] = .3
    F = rng.uniform(.03, .09, (1, 6))
    alive = np.array([[1, 1, 0, 0, 1, 1]], bool)
    ring = rr.ring_neighbours(alive)
    y, H = x.copy(), F.copy()
    y[0, 2:4] = [[1.9, .01, 3., .6]]; H[0, 2:4] = .5
    zero = np.zeros((1, 6, 3))
    a, b = rr.step(CFG, x, F, ring, 0., .01, zero), rr.step(CFG, y, H, ring, 0., .01, zero)
    assert np.array_equal(a[0][alive], b[0][alive]) and np.array_equal(a[1][alive], b[1][alive])


def test_ring_distance():
    removed = np.array([[1, 0, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0], [0, 1, 0, 0, 1, 0, 0, 0]], bool)
    d = rr.ring_distance(removed)
    assert d[0].tolist() == [0, 1, 2, 3, 4, 3, 2, 1] and (d[1] == 8).all() and d[2].tolist() == [1, 0, 1, 1, 0, 1, 2, 2]


def test_simulation_is_deterministic_and_branches_share_preparation():
    d, e = rr.simulate(small()), rr.simulate(small())
    assert np.array_equal(d['state'], e['state']) and np.isfinite(d['state']).all()
    assert d['alive'][:, 0].all() and np.array_equal(d['alive'][:, 1], d['alive'][:, 3])


def test_readouts_on_a_manufactured_case():
    cfg = dict(CFG, cells=8, omega_levels=[300], readout_times=[200.0], minimum_survivors=4)
    B = rr.bounds(cfg['parameters'])
    Nhi, co = np.array([.01, .95])*B, np.array([.5, .7])*B
    P = 2
    codes = np.full((1, P, 8), 2); codes[0, :, 0] = 0; codes[0, :, 4] = 0     # N-dominant at 0 and 4, never adjacent
    isN, isC = rr.choose_removed(codes)
    alive = np.ones((1, 4, P, 8), bool); alive[:, 1] = ~isN; alive[:, 2] = ~isC; alive[:, 3] = ~isN
    w = np.empty((1, 1, 4, P, 8, 2)); w[...] = co
    w[0, 0, 0, :, [0, 4]] = Nhi; w[0, 0, 2, :, [0, 4]] = Nhi
    w[0, 0, 1, 0, 1] = Nhi; w[0, 0, 1, 0, 3] = Nhi                           # two adjacent survivors convert in population 0
    w[0, 0, 1, 1, 2] = Nhi                                                   # one non-adjacent survivor in population 1
    w[0, 0, 0, 0, 1] = Nhi                                                   # one also converts untouched
    r = rr.readouts(cfg, dict(alive=alive, window_GN=w, prep_codes=codes))[0]
    t = r['times']['200.0']
    assert r['eligible_populations'] == 2 and r['removed_N_total'] == 4 and r['pre_removal_adjacent_N_pairs']['observed'] == 0
    assert t['new_N_total'] == 3 and t['untouched_same_cells_new_N_total'] == 1
    assert abs(t['recovery_ratio_mean']-(2/1.5+1/1.5)/2) < 1e-12
    assert t['by_removed_neighbours']['1'] == dict(cells=8, new_N=2, untouched_new_N=1, noise_off_new_N=0)
    assert t['by_removed_neighbours']['0'] == dict(cells=4, new_N=1, untouched_new_N=0, noise_off_new_N=0)
    assert t['by_ring_distance']['2']['cells'] == 4 and t['by_ring_distance']['3_or_more']['cells'] == 0
    assert abs(t['locality_adjacent_minus_nonadjacent']['mean']-((2/4-0)+(0-1/2))/2) < 1e-12
    assert t['coactive_removal_original_N_lost'] == 0
