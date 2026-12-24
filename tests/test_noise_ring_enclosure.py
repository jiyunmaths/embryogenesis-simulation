import json
from pathlib import Path
import numpy as np
from embryo import noise_ring_enclosure as en
from embryo.noise_ring_removal import step

REPO = Path(__file__).resolve().parents[1]
CFG = json.loads((REPO/'docs/noise_ring_enclosure_protocol.json').read_text())


def test_rings_for_each_branch():
    s = dict(host=2, apart=4, coactive=0)
    left, right = en.ring_with_insertions(6, en.placements('enclosed', s, 6))
    assert (left[2], right[2]) == (7, 6) and (left[6], right[6]) == (2, 3) and (left[7], right[7]) == (1, 2)
    left, right = en.ring_with_insertions(6, en.placements('one_side', s, 6))
    assert (left[2], right[2]) == (1, 6) and (left[7], right[7]) == (4, 5)
    left, right = en.ring_with_insertions(6, en.placements('one_side', dict(host=2, apart=3, coactive=0), 6))
    assert right[2] == 6 and right[6] == 3 and right[3] == 7 and right[7] == 4
    left, right = en.ring_with_insertions(6, en.placements('enclosed', dict(host=0, apart=3, coactive=1), 6))
    assert (left[0], right[0]) == (7, 6) and left[7] == 5 and right[6] == 1
    left, right = en.ring_with_insertions(6, None)
    assert left[6:].tolist() == [6, 7] and right[:6].tolist() == [1, 2, 3, 4, 5, 0]
    for after in ([2, 1], [2, 4], [0, 5]):                         # every ring is one cycle through all eight cells
        left, right = en.ring_with_insertions(6, after)
        c, seen = 0, []
        for _ in range(8):
            seen.append(c); assert left[right[c]] == c; c = right[c]
        assert c == 0 and sorted(seen) == list(range(8))


def test_isolated_slots_leave_ring_bitwise_equal_to_parent_arithmetic():
    rng = np.random.default_rng(0)
    x = rng.uniform(.2, 1.5, (1, 8, 4)); x[..., 3] = .3
    F = rng.uniform(.03, .09, (1, 8)); xi = rng.standard_normal((1, 8, 3))
    left, right = en.ring_with_insertions(6, None)
    a = step(CFG, x, F, (left[None], right[None]), 1/300, .0025, xi)
    b = step(CFG, x[:, :6], F[:, :6], None, 1/300, .0025, xi[:, :6])
    assert np.array_equal(a[0][:, :6], b[0]) and np.array_equal(a[1][:, :6], b[1])


def test_small_run_is_deterministic_and_accepts_fixed_sites():
    cfg = dict(CFG, insertion_time=1.0, duration=2.0, readout_times=[1.5, 2.0], readout_window=0.25, populations=3)
    d = en.simulate(cfg)
    assert np.isfinite(d['state']).all() and np.array_equal(d['state'], en.simulate(cfg)['state'])
    sites = np.tile(np.array([3, 7, 9], dtype=np.int16), (2, 3, 1))
    e = en.simulate(cfg, coarse=True, sites=sites)
    assert np.array_equal(e['sites'], sites) and e['alive'][:, 1:, :, 16:].all() and not e['alive'][:, 0, :, 16:].any()
    assert np.allclose(e['state'][0, :, 1, :, 16:], e['state'][0, :, 1, :, 16:]) and np.isfinite(e['state']).all()


def test_readouts_on_a_manufactured_case():
    cfg = dict(CFG, cells=8, omega_levels=[300], readout_times=[300.0])
    B = en.bounds(cfg['parameters'])
    Nhi, co, Ghi = np.array([.01, .95])*B, np.array([.5, .7])*B, np.array([.95, .01])*B
    codes = np.full((1, 3, 8), 2); codes[0, :, 2] = 0
    sites = np.tile(np.array([2, 3, 0], dtype=np.int16), (1, 3, 1))
    w = np.empty((1, 1, 4, 3, 10, 2)); w[...] = co
    w[0, 0, :, :, 2] = Nhi; w[0, 0, 1:3, :, 8:] = Nhi
    w[0, 0, 1, 0, 2] = co                                          # population 0: enclosed host reverts
    w[0, 0, 1, 1, 9] = co                                          # population 1: an end cell reverts
    w[0, 0, 1, 2, 1] = Ghi                                         # population 2: an outer flank turns G
    r = en.readouts(cfg, dict(window_GN=w, sites=sites, prep_codes=codes))[0]['times']['300.0']
    assert r['host_not_N'] == dict(untouched=0, enclosed=1, one_side=0, coactive_both_sides=0)
    assert abs(r['enclosed_minus_one_side_host_lost']['mean']-1/3) < 1e-12
    assert r['enclosed_trio_N_members'] == {'0': 0, '1': 0, '2': 2, '3': 1}
    assert r['enclosed_which_lost'] == dict(middle_only=1, an_end_only=1, middle_and_end=0, none=1)
    assert r['enclosed_host_fate'] == {'0': 2, '1': 0, '2': 1, '3': 0}
    assert r['outer_flanks']['enclosed']['new_G'] == 1 and r['outer_flanks']['enclosed']['cells'] == 6
    assert r['coactive_inserted_fate'] == {'0': 0, '1': 0, '2': 6, '3': 0}
