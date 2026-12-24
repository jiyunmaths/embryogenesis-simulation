import json
from pathlib import Path
import numpy as np
from embryo import noise_removal as nr

REPO = Path(__file__).resolve().parents[1]
CFG = json.loads((REPO/'docs/noise_removal_protocol.json').read_text())


def small(**c):
    return dict(CFG, removal_time=1.0, duration=2.0, readout_times=[1.5, 2.0], readout_window=0.25, populations=3, **c)


def test_choose_removed_matches_counts_and_takes_lowest_indices():
    codes = np.array([[0, 2, 2, 0, 2, 2], [2, 2, 2, 2, 2, 2], [0, 0, 0, 2, 3, 3]])
    isN, isC = nr.choose_removed(codes)
    assert isN.sum(-1).tolist() == [2, 0, 3]
    assert isC.tolist() == [[False, True, True, False, False, False], [False]*6, [False, False, False, True, False, False]]


def test_step_ignores_dead_cells_in_the_pool_source():
    rng = np.random.default_rng(0)
    x = rng.uniform(.2, 1.5, (1, 1, 6, 4)); x[..., 3] = .3
    F = np.full((1, 1, 1), .06)
    alive = np.array([1., 1., 1., 0., 0., 1.])[None, None]
    y = x.copy(); y[0, 0, 3, 1] = 1.8; y[0, 0, 4, 1] = .01
    zero = np.zeros((1, 6, 3))
    a = nr.step(CFG, x, F, alive, 0., .01, zero)[1]
    b = nr.step(CFG, y, F, alive, 0., .01, zero)[1]
    assert np.array_equal(a, b)
    full = nr.step(CFG, x, F, None, 0., .01, zero)[1]
    ones = nr.step(CFG, x, F, np.ones_like(alive), 0., .01, zero)[1]
    assert np.allclose(full, ones, rtol=0, atol=1e-18)


def test_branches_share_preparation_and_noise_off_is_deterministic():
    d = nr.simulate(small())
    assert d['state'].shape[2] == len(nr.BRANCHES) and np.isfinite(d['state']).all()
    assert d['alive'][:, 0].all()
    assert np.array_equal(d['alive'][:, 1], d['alive'][:, 3])
    e = nr.simulate(small())
    assert np.array_equal(d['state'], e['state'])


def test_readouts_on_a_manufactured_case():
    cfg = dict(CFG, cells=8, omega_levels=[1000], readout_times=[200.0], minimum_survivors=4)
    B = nr.bounds(cfg['parameters'])
    Nhi, co = np.array([.01, .95])*B, np.array([.5, .7])*B
    P = 2
    codes = np.full((1, P, 8), 2); codes[0, :, :2] = 0            # two N-dominant of eight
    isN, isC = nr.choose_removed(codes)
    alive = np.ones((1, 4, P, 8), bool); alive[:, 1] = ~isN; alive[:, 2] = ~isC; alive[:, 3] = ~isN
    w = np.empty((1, 1, 4, P, 8, 2)); w[...] = co
    w[0, 0, 0, :, :2] = Nhi; w[0, 0, 2, :, :2] = Nhi             # original N cells stay N where present
    w[0, 0, 1, 0, 2] = Nhi; w[0, 0, 1, 0, 3] = Nhi               # population 0 recruits two; population 1 none
    w[0, 0, 0, 0, 2] = Nhi                                       # one of them also converts untouched
    r = nr.readouts(cfg, dict(alive=alive, window_GN=w, prep_codes=codes))[0]
    t = r['times']['200.0']
    assert r['eligible_populations'] == 2 and r['removed_N_total'] == 4
    assert t['new_N_total'] == 2 and t['untouched_same_cells_new_N_total'] == 1 and t['noise_off_new_N_total'] == 0
    assert abs(t['recovery_ratio_mean']-(2/1.5+0)/2) < 1e-12
    assert t['coactive_removal_N_count_change'] == 0 and abs(t['coactive_removal_N_fraction']-2/6) < 1e-12
