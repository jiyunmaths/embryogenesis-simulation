import json
from pathlib import Path
import numpy as np
from embryo import noise_ring_addition as ra
from embryo.noise_ring_removal import step

REPO = Path(__file__).resolve().parents[1]
CFG = json.loads((REPO/'docs/noise_ring_addition_protocol.json').read_text())


def test_choose_sites():
    s = ra.choose_sites(np.array([0, 0, 2, 0, 2, 2, 1, 2]))
    assert s == dict(host=3, apart=4, coactive=2)
    assert ra.choose_sites(np.array([0, 2, 0, 2]))['apart'] == -1
    assert ra.choose_sites(np.array([0, 0, 2, 2]))['host'] == -1
    assert ra.choose_sites(np.array([2, 2, 2, 0])) == dict(host=3, apart=0, coactive=0)


def test_inserted_ring_is_a_single_cycle_and_isolates_unused_slot():
    left, right = ra.inserted_ring(6, 2)
    assert right.tolist() == [1, 2, 6, 4, 5, 0, 3] and left.tolist() == [5, 0, 1, 6, 3, 4, 2]
    left, right = ra.inserted_ring(6, 5)
    assert right[5] == 6 and right[6] == 0 and left[0] == 6
    left, right = ra.inserted_ring(6, -1)
    assert left[6] == right[6] == 6 and right[:6].tolist() == [1, 2, 3, 4, 5, 0]


def test_isolated_slot_leaves_ring_bitwise_equal_to_parent_arithmetic():
    rng = np.random.default_rng(0)
    x = rng.uniform(.2, 1.5, (1, 7, 4)); x[..., 3] = .3
    F = rng.uniform(.03, .09, (1, 7)); xi = rng.standard_normal((1, 7, 3))
    left, right = ra.inserted_ring(6, -1)
    a = step(CFG, x, F, (left[None], right[None]), 1/300, .0025, xi)
    b = step(CFG, x[:, :6], F[:, :6], None, 1/300, .0025, xi[:, :6])
    assert np.array_equal(a[0][:, :6], b[0]) and np.array_equal(a[1][:, :6], b[1])


def test_small_run_is_deterministic_and_untouched_branch_ignores_inserted_noise():
    cfg = dict(CFG, insertion_time=1.0, duration=2.0, readout_times=[1.5, 2.0], readout_window=0.25, populations=3)
    d, e = ra.simulate(cfg), ra.simulate(dict(cfg, added_seed=5))
    assert np.isfinite(d['state']).all() and np.array_equal(d['state'][:, :, 0, :, :16], e['state'][:, :, 0, :, :16])
    assert np.array_equal(d['state'], ra.simulate(cfg)['state'])


def test_readouts_on_a_manufactured_case():
    cfg = dict(CFG, cells=8, omega_levels=[300], readout_times=[300.0])
    B = ra.bounds(cfg['parameters'])
    Nhi, co, Ghi = np.array([.01, .95])*B, np.array([.5, .7])*B, np.array([.95, .01])*B
    codes = np.full((1, 2, 8), 2); codes[0, :, 2] = 0                       # host 2, apart edge 3-4... lowest is 3
    sites = np.array([[[2, 3, 0], [2, 3, 0]]])
    w = np.empty((1, 1, 5, 2, 9, 2)); w[...] = co
    w[0, 0, :, :, 2] = Nhi; w[0, 0, 1:3, :, 8] = Nhi                        # host N everywhere; inserted N in N branches
    w[0, 0, 1, 0, 2] = co                                                   # population 0: host reverts beside
    w[0, 0, 1, 1, 8] = Ghi                                                  # population 1: inserted cell turns G beside
    w[0, 0, 2, 0, 3] = Ghi                                                  # a flank of the apart site turns G
    r = ra.readouts(cfg, dict(window_GN=w, sites=sites, prep_codes=codes))[0]['times']['300.0']
    assert r['host_not_N'] == dict(untouched=0, N_beside_N=1, N_apart=0, coactive_beside_N=0, coactive_apart=0)
    assert r['pairs_losing_a_member'] == dict(N_beside_N=2, N_apart=0)
    assert r['beside_minus_apart_members_lost']['mean'] == 1.0
    assert r['beside_pair_outcome'] == dict(both_N=0, host_only_lost=1, inserted_only_lost=1, both_lost=0)
    assert r['beside_inserted_fate'] == {'0': 1, '1': 1, '2': 0, '3': 0}
    assert r['flanks']['N_apart']['new_G'] == 1 and r['flanks']['N_apart']['cells'] == 4
    assert r['host_population_N_change']['N_beside_N']['mean'] == -0.5
