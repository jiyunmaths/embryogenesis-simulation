import numpy as np
import pytest

from benchmarks.stage_response import high_both_progenitor as H
from embryo.noise_formation import cell_terms


def test_terms_reduce_to_published_without_drive():
    p = H.params()
    rng = np.random.default_rng(0)
    x = np.column_stack([rng.uniform(0, 2, 5), rng.uniform(0, 1.8, 5), rng.uniform(0, 5, 5), rng.uniform(0, 1, 5)])
    ours = H.terms(p, x, 0.06, np.zeros(5), np.ones(5))
    ref = cell_terms(p, *x.T, 0.06)
    for a, b in zip(ours, ref):
        assert np.array_equal(a, b)


def test_drive_enters_outside_repression():
    p = H.params()
    x = np.array([[1.9, 1.8, 3., 0.5]])
    a0 = H.terms(p, x, 0.06, np.zeros(1), np.ones(1))
    a1 = H.terms(p, x, 0.06, np.full(1, 0.4), np.ones(1))
    assert a1[0] - a0[0] == pytest.approx(0.4*H.VA)
    assert a1[2] - a0[2] == pytest.approx(0.4*H.VA)


def test_hb_class_takes_priority_and_bands_unchanged():
    p = H.params()
    refs = (1.8436, 1.9252)
    G = np.array([2.0, 0.0, 1.92, 1.2, 0.3])
    N = np.array([1.6, 1.84, 0.0, 1.2, 0.2])
    assert H.classify(p, refs, G, N).tolist() == [4, 0, 1, 2, 3]


def test_start_state_is_stable_high_both():
    p, l = H.params(), H.lig()
    hp = H.homogeneous_point(p, l, 1.)
    refs = H.lineage_refs(p)
    assert hp['residual'] <= H.LIMITS['start_residual']
    assert hp['homogeneous_max_real'] < 0 and hp['antisymmetric_max_real'] < 0
    assert H.classify(p, refs, hp['state'][:1], hp['state'][1:2])[0] == 4


def test_arm_vectors():
    assert np.all(H.tau_vector('sync', 50., 3) == 50.)
    a = H.tau_vector('async', 50., 3)
    assert np.array_equal(a, H.tau_vector('async', 50., 3)) and np.ptp(a) > 0
    assert np.allclose(H.tau_vector('async', 200., 3)/a, 4.)          # same draws across tau
    assert np.all(H.gain_vector('sync', 3) == 1.) and np.ptp(H.gain_vector('gain', 3)) > 0
    assert H.noise_units('abrupt', np.full(16, 50.)) == H.ABRUPT_NOISE
    assert np.all(H.drive('abrupt', np.full(4, 50.), 0.) == 0.)
    assert H.drive('abrupt', np.full((2, 16), 50.), 0.).shape == (2, 16)
    assert len(H.run_batch('abrupt', 0., 'sham', [0, 1], horizon=1)) == 2


def test_short_batches_are_deterministic_and_streams_per_history():
    r1 = H.run_batch('async', 50., 'sham', [0, 1], horizon=2)
    r2 = H.run_batch('async', 50., 'sham', [0], horizon=2)
    r3 = H.run_batch('async', 50., 'sham', [1, 0], horizon=2)
    for li in range(2):
        assert r1[0]['levels'][li]['end_G'] == r2[0]['levels'][li]['end_G']   # batch composition irrelevant
        assert r1[0]['levels'][li]['end_N'] == r3[1]['levels'][li]['end_N']
    f, c = r1[0]['levels']
    assert np.max(np.abs(np.array(f['end_G'])-np.array(c['end_G']))) < 0.1
    assert max(lv['budget'] for r in r1 for lv in r['levels']) < 1e-12


def test_noise_off_batch_matches_drift():
    p, l = H.params(), H.lig()
    hp = H.homogeneous_point(p, l, 1.)
    taus, gains = H.tau_vector('async', 50., 0)[None], H.gain_vector('gain', 0)[None]
    lev = H.Batch(p, l, hp['state'], hp['F'], gains, taus, H.FINE, False)
    x0, F0 = lev.x[0].copy(), lev.F[0]
    lev.step(0.3, 'async', None, np.zeros(1, bool))
    dx, dF, _ = H.drift(p, l, x0, F0, H.drive('async', taus[0], 0.3), gains[0])
    assert np.allclose(lev.x[0], x0+H.FINE*dx, rtol=0, atol=1e-15)
    assert lev.F[0] == pytest.approx(F0+H.FINE*dF, abs=1e-17)


def test_removed_cells_leave_the_pool_and_freeze():
    p, l = H.params(), H.lig()
    hp = H.homogeneous_point(p, l, 1.)
    lev = H.Batch(p, l, hp['state'], hp['F'], np.ones((1, 16)), np.full((1, 16), 50.), H.FINE, False)
    lev.x[0, :2, 1] = 0.                       # two cells without NANOG
    lev.alive[0, :2] = False
    frozen = lev.x[0, :2].copy()
    q = H.ligand_production(l, lev.x[0, 2:, 1]).mean()
    F0 = lev.F[0]
    lev.step(0., 'sync', None, np.zeros(1, bool))
    assert np.array_equal(lev.x[0, :2], frozen)
    assert lev.F[0] == pytest.approx(F0+H.FINE*(q-l['kdf']*F0), abs=1e-17)


def test_wide_arm_delays_hold_full_drive():
    d = H.delay_vector('wide', 3)
    assert np.array_equal(d, H.delay_vector('wide', 3)) and d.min() >= 0 and d.max() <= H.WIDE_SPAN
    assert np.all(H.delay_vector('async', 3) == 0.)
    taus = np.full(16, 50.)
    A = H.drive('wide', taus, 100., d)
    assert np.all(A[d >= 100.] == 1.) and np.all(A[d < 100.] < 1.)
    assert H.noise_units('wide', taus, d) == int(np.ceil(np.max(d+50.*np.log(1000.))))
    assert np.array_equal(H.drive('sync', taus, 10.), np.exp(-10./taus))


def test_auc():
    assert H.auc([2, 3], [0, 1]) == 1.
    assert H.auc([1], [1]) == 0.5
    assert H.auc([0, 2], [1]) == 0.5
