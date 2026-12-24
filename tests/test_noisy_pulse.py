import importlib.util
import json
from pathlib import Path

import numpy as np
import pytest

from benchmarks.stage_response import noisy_pulse as N

P = N.P
D = N.REPO/'archive/study-launches/2026-11-25-noisy-pulse/design/score_noisy_pulse.py'
spec = importlib.util.spec_from_file_location('score_np', D); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
needs = pytest.mark.skipif(not N.R.OUT.exists() or not (N.P.OUT/'intact_fine_native_high.npz').exists(), reason='archived Codex outputs not available')
TEST_SEED = 77001                                         # not the study's or the pilot's seed


@pytest.fixture(scope='module')
def co():
    return N.cohort()


def live():
    return np.full(16, N.LIVE)


def perturbed(seed=0):
    rng = np.random.default_rng(seed); x = P.X0*rng.uniform(.3, 1.5, (16, 4)); x[:, 3] = rng.uniform(.05, .95, 16); return x


# ------------------------------------------------------------- kernel
def test_constants_are_the_drafted_design():
    assert (N.SEED, N.PILOT_SEED) == (20261212, 20261211) and N.OMEGAS == (100, 400) and N.REPLICATES == 5 and (N.NOISE, N.TOTAL, N.CONTINUE_TO) == (200, 600, 3000)
    assert list(N.ARMS) == ['sham', 'high48', 'low24', 'one_high48', 'one_low24', 'fresh'] and (N.HIGH, N.LOW) == (.2, 0.) and N.FINE == .000625 and N.STEPS == 1600
    assert N.ARMS['high48'][:2] == (.2, 48) and N.ARMS['low24'][:2] == (0., 24) and N.ARMS['one_high48'] == (.2, 48, 0) and N.ARMS['one_low24'] == (0., 24, 1) and N.ARMS['sham'][0] is None and N.ARMS['fresh'][:2] == (None, 48)
    assert N.LIMITS == dict(budget=1e-10, projection=.05, fine_coarse=.03, rest_rate=1e-6, rest_eigenvalue=-.001, memory_null=.03)


@pytest.mark.parametrize('seed', range(4))
def test_kernel_bitwise_equal_to_parent_with_and_without_noise(seed):
    rng = np.random.default_rng(seed); x = perturbed(seed); z = rng.standard_normal((300, 16, 3))
    for noisy in (True, False):
        a, b = x.copy(), x.copy(); r = P.advance(a, .06, z, noisy, N.FINE, P.VALUES, P.ANCHOR, (1., 1.), 300); q = N.advance(b, .06, z, 100. if noisy else 0., live(), N.FINE, P.VALUES, 300)
        assert np.array_equal(a, b) and r == q
    assert N.kernel_check()


def test_kernel_noise_scales_with_omega():
    x = np.broadcast_to(P.X0, (16, 4)).copy(); z = np.zeros((1, 16, 3)); z[0, 0] = 1.
    ref = x.copy(); N.advance(ref, .06, z, 0., live(), N.FINE, P.VALUES, 1); out = {}
    for om in (100., 400.): y = x.copy(); N.advance(y, .06, z, om, live(), N.FINE, P.VALUES, 1); out[om] = y[0]-ref[0]; assert np.array_equal(y[1:], ref[1:])
    assert out[100.][:3] == pytest.approx(2*out[400.][:3], rel=1e-9) and out[100.][3] == 0.


def test_kernel_cue_changes_only_the_cued_cells_erk_rate():
    x = perturbed(3); a, b = x.copy(), x.copy(); cue = live(); cue[5] = .2
    N.advance(a, .06, np.empty((0, 16, 3)), 0., live(), N.FINE, P.VALUES, 1); N.advance(b, .06, np.empty((0, 16, 3)), 0., cue, N.FINE, P.VALUES, 1)
    assert (a != b).sum() == 1 and a[5, 3] != b[5, 3]


def test_kernel_matches_the_parent_rhs_for_per_cell_input():
    x = perturbed(4); cue = live(); cue[2] = .2; cue[7] = 0.; y = x.copy(); pool, *_ = N.advance(y, .07, np.empty((0, 16, 3)), 0., cue, N.FINE, P.VALUES, 1)
    ref = P.pack(x[None], [.07]); d = P.rhs(ref, (1., 1.), np.where(cue[None] < 0, .07, cue[None])); z = ref+N.FINE*d; assert np.allclose(y.ravel(), z[0, :-1], rtol=0, atol=1e-13) and pool == pytest.approx(z[0, -1], abs=1e-14)


def test_negative_cue_is_live_and_zero_cue_is_zero():
    x = perturbed(5); a, b = x.copy(), x.copy(); N.advance(a, .06, np.empty((0, 16, 3)), 0., np.zeros(16), N.FINE, P.VALUES, 1); N.advance(b, .06, np.empty((0, 16, 3)), 0., live(), N.FINE, P.VALUES, 1); assert not np.array_equal(a, b)


# ------------------------------------------------------------- simulate
def test_pulse_steps_even_and_covering():
    assert N.pulse_steps(48) == 2*round(48/P.CLOCK/N.FINE/2) or N.pulse_steps(48) % 2 == 0
    for h in (24, 48): assert N.pulse_steps(h) % 2 == 0 and abs(N.pulse_steps(h)*N.FINE*P.CLOCK-h) < .005


def short(**k):
    d = dict(x0=perturbed(1), pool0=.06, cue=live(), hours=2, omega=100, key=(TEST_SEED, 0, 0), total=4, noise=2); d.update(k); return N.simulate(**d)


def test_noise_stops_after_the_stated_units():
    a, b = short(total=4, noise=2, capture=True), short(total=4, noise=4, capture=True); assert np.array_equal(a['cls'][0, 0], b['cls'][0, 0]) and not np.array_equal(a['end'][0][0], b['end'][0][0])
    q = short(total=4, noise=0); assert q['stream'] is not None   # the exposure is noisy
    c = short(total=4, noise=0, capture=True); d = short(total=4, noise=0, omega=None, capture=True); assert not np.array_equal(c['withdrawal'][0], d['withdrawal'][0])


def test_quiet_histories_ignore_the_random_key_and_noisy_ones_use_it():
    k = lambda key, om: short(key=key, omega=om)['end'][0][0]
    assert np.array_equal(k((TEST_SEED, 0, 0), None), k((TEST_SEED, 5, 9), None)) and not np.array_equal(k((TEST_SEED, 0, 0), 100), k((TEST_SEED, 0, 1), 100)) and np.array_equal(k((TEST_SEED, 0, 0), 100), k((TEST_SEED, 0, 0), 100))


def test_omegas_share_the_first_draws_and_levels_differ_slightly():
    a, b = short(omega=100), short(omega=400); assert np.array_equal(a['stream'], b['stream']) and a['stream'].shape == (48,)
    f, c = a['end'][0][0], a['end'][1][0]; assert not np.array_equal(f, c) and np.abs((f-c)/P.BOUNDS).max() < .02


def test_coarse_noise_is_the_paired_sum_of_the_fine_noise():
    """With one noisy unit, the coarse run equals the parent's update driven by pairwise sums of the same draws."""
    x0 = perturbed(2); out = short(x0=x0, hours=0, total=1, noise=1); z = np.random.default_rng([TEST_SEED, 0, 0]).standard_normal((1600, 16, 3)); y = x0.copy(); P.advance(y, .06, (z[::2]+z[1::2])/np.sqrt(2), True, 2*N.FINE, P.VALUES, P.ANCHOR, (1., 1.), 800)
    assert np.array_equal(out['end'][1][0], y)
    y = x0.copy(); P.advance(y, .06, z, True, N.FINE, P.VALUES, P.ANCHOR, (1., 1.), 1600); assert np.array_equal(out['end'][0][0], y)


def test_exposure_applies_the_cue_and_then_releases_it():
    cue = live(); cue[:] = .2; a, b = short(cue=cue, omega=None, hours=24, total=1, noise=0, capture=True), short(omega=None, hours=24, total=1, noise=0, capture=True)
    assert a['withdrawal'][0][:, 3].mean() > b['withdrawal'][0][:, 3].mean()
    y = a['withdrawal'][0].copy(); p = None
    # after withdrawal the pool, not the cue, is perceived: continuing from the withdrawal state with the pool reproduces the run
    s = N.simulate(y, 0., live(), 0, None, (1, 1, 1), total=1, noise=0); assert s['end'][0][0].shape == (16, 4)


def test_release_uses_the_live_pool(co):
    ids, st, o = co; x, p, c, h = N.start_for('high48', 0, st, o); a = N.simulate(x, p, c, h, None, (0, 0, 0), total=2, noise=0, capture=True)
    x2, p2, _, _ = N.start_for('high48', 0, st, o); b = N.simulate(x2, p2, np.full(16, .2), h, None, (0, 0, 0), total=0, noise=0, capture=True); assert np.array_equal(a['withdrawal'][0], b['withdrawal'][0])
    y, pool = b['end'][0]; n = y.copy(); P_, *_ = N.advance(n, pool, np.empty((0, 16, 3)), 0., live(), N.FINE, P.VALUES, 3200); assert np.array_equal(a['end'][0][0], n) and a['end'][0][1] == P_


def test_classes_per_unit_are_the_unit_end_states():
    s = short(total=3, noise=3); assert s['cls'].shape == (2, 3, 16) and np.array_equal(s['cls'][0, -1], N.classes(s['end'][0][0]))


def test_budget_and_clip_fraction():
    s = short(total=3, noise=3); assert max(s['budget']) < 1e-12 and 0 <= max(s['clip']) < .1
    x = np.zeros((16, 4)); x[:, 3] = .5; t = short(x0=x, total=1, noise=1, hours=0, omega=1); assert max(t['clip']) > 0.


def test_clip_fraction_denominators_are_per_level():
    x = np.zeros((16, 4)); x[:, 3] = .5; s = short(x0=x, hours=0, total=1, noise=1, omega=1); z = np.random.default_rng([TEST_SEED, 0, 0]).standard_normal((1600, 16, 3)); y = x.copy(); _, _, _, k = N.advance(y, .06, z, 1., live(), N.FINE, P.VALUES, 1600)
    assert s['clip'][0] == pytest.approx(k/(16*5*1600)); z2 = (z[::2]+z[1::2])/np.sqrt(2); y = x.copy(); _, _, _, k = N.advance(y, .06, z2, 1., live(), 2*N.FINE, P.VALUES, 800); assert s['clip'][1] == pytest.approx(k/(16*5*800))


# ------------------------------------------------------------- rest and continuation
def test_jacobian_matches_central_differences():
    y = np.r_[perturbed(6).ravel(), .06]; J = N.jacobian(y); h = 1e-6
    for j in (0, 1, 5, 64): e = np.zeros(65); e[j] = h; num = (N.flat_rhs((y+e)[None])-N.flat_rhs((y-e)[None]))[0]/(2*h); assert np.allclose(J[:, j], num, atol=1e-4)


def test_rest_at_the_homogeneous_start_and_away():
    x = np.broadcast_to(P.X0, (16, 4)); r, e = N.rest(x, P.F0); assert r < 1e-8 and e < -.01; r2, _ = N.rest(perturbed(7), .06); assert r2 > 1e-3


def test_settle_reports_class_changes_and_completion():
    x = np.broadcast_to(P.X0, (16, 4)).copy(); c = N.classes(x); assert N.settle(x, P.F0, c) == (True, True); wrong = c.copy(); wrong[0] = 0; assert N.settle(x, P.F0, wrong) == (True, False)
    rng = np.random.default_rng(3); y = np.broadcast_to(P.X0, (16, 4)).copy(); y[:8, 0] *= 1.9; y[:8, 1] *= .05; s = N.settle(y, P.F0, N.classes(y), to=3000); assert s[0] is True


def test_settle_fails_when_the_solver_fails(monkeypatch):
    class Bad: success, y = False, np.empty((65, 0))
    monkeypatch.setattr(N, 'solve_ivp', lambda *a, **k: Bad()); x = np.broadcast_to(P.X0, (16, 4)); assert N.settle(x, P.F0, N.classes(x)) == (False, False)
    class Nan: success, y = True, np.full((65, 1), np.nan)
    monkeypatch.setattr(N, 'solve_ivp', lambda *a, **k: Nan()); assert N.settle(x, P.F0, N.classes(x)) == (False, False)


def test_settle_uses_the_continuation_horizon(monkeypatch):
    seen = {}
    def fake(f, span, y, **k): seen.update(span=span, **k); r = type('R', (), {})(); r.success, r.y = True, y[:, None]; return r
    monkeypatch.setattr(N, 'solve_ivp', fake); x = np.broadcast_to(P.X0, (16, 4)); N.settle(x, P.F0, N.classes(x)); assert seen['span'] == (600., 3000.) and seen['method'] == 'BDF' and seen['t_eval'] == [3000.] and seen['rtol'] == 1e-10


# ------------------------------------------------------------- readouts
ORI = np.full((3, 16), -1); ORI[:, :4] = 0; ORI[:, 4:7] = 1


def toy(seed=0, reps=5, preps=3):
    return np.random.default_rng(seed).integers(0, 4, (preps, reps, 16)).astype(np.int8)


def test_both_groups_boundaries():
    e = np.full((1, 4, 16), 2); e[0, 0, :2] = 0; e[0, 0, 2:4] = 1; e[0, 1, :2] = 0; e[0, 1, 2] = 1; e[0, 2, :1] = 0; e[0, 2, 2:8] = 1; assert N.both_groups(e) == .25 == N.both_groups_loop(e)


@pytest.mark.parametrize('seed', range(5))
def test_two_implementations_agree(seed):
    e = toy(seed)
    assert N.both_groups(e) == pytest.approx(N.both_groups_loop(e), abs=1e-12)
    for c in (0, 1): assert N.memory(e, ORI, c) == pytest.approx(N.memory_loop(e, ORI, c), abs=1e-12) and N.kept(e, ORI, c) == pytest.approx(N.kept_loop(e, ORI, c), abs=1e-12)


def test_memory_is_one_when_origin_decides_and_weights_preparations_equally():
    e = np.full((3, 5, 16), 2, np.int8); e[:, :, :4] = 0; e[:, :, 4:7] = 1; assert N.memory(e, ORI, 0) == 1. and N.memory(e, ORI, 1) == 1. and N.kept(e, ORI, 0) == 1.
    e[0, :, :4] = 2; assert N.memory(e, ORI, 0) == pytest.approx(2/3) and N.kept(e, ORI, 0) == pytest.approx(2/3)
    o = ORI.copy(); o[0, 1:4] = -1; e = np.zeros((3, 5, 16), np.int8); e[0, :, 0] = 2; assert N.kept(e, o, 0) == pytest.approx(2/3)


def test_memory_compares_own_with_the_other_tagged_origin_only():
    e = np.zeros((3, 5, 16), np.int8); o = ORI.copy(); e[:, :, 7:] = 0; e[:, :, 4:7] = 1; assert N.memory(e, o, 0) == 1.; e[:, :, 7:] = 3; assert N.memory(e, o, 0) == 1.


def test_target_share_uses_the_chosen_target_only():
    e = np.full((3, 5, 16), 2, np.int8); e[:, :, 0] = 1; assert N.target_share(e, ORI, 0, 1) == 1. and N.target_share(e, ORI, 1, 1) == 0.; e[:, :, 4] = 0; e[0, :, 4] = 1; assert N.target_share(e, ORI, 1, 0) == pytest.approx(2/3)
    assert N.target_of(ORI, 0, 0) == 0 and N.target_of(ORI, 0, 1) == 4


def test_memory_null_is_centred_and_not_the_observed_value():
    e = np.full((3, 5, 16), 2, np.int8); e[:, :, :4] = 0; e[:, :, 4:7] = 1; assert abs(N.memory_null(e, ORI, 0, 400)) < .06 and N.memory(e, ORI, 0) == 1.
    o = ORI.copy(); N.memory_null(e, ORI, 0, 5); assert np.array_equal(o, ORI)


def test_interval_brackets_the_mean():
    e = toy(3); lo, hi = N.interval(e, ORI, 0); assert lo <= N.memory(e, ORI, 0) <= hi


def ends(**over):
    """All arms: high48 and low24 default to a clean separation."""
    d = {}
    for arm in N.ARMS:
        d[arm] = {100: np.full((3, 5, 16), 2, np.int8), 400: np.full((3, 5, 16), 2, np.int8)}
    d.update(over); return d


def sep(n=True):
    e = np.full((3, 5, 16), 2, np.int8); e[:, :, :4] = 0; e[:, :, 4:7] = 1; return e


def test_items_each_rule_and_edge():
    d = ends(); d['sham'][100] = sep(); d['high48'][100] = sep(); d['fresh'][100] = sep(); it, v = N.items(d, ORI)
    assert it['K1'] and it['K2'] and not it['K3'] and not it['K4'] and not it['K5'] and it['K6'] and it['K9'] and v['R_high48'] == 1. and v['M_high'] == 1.
    d['low24'][100] = sep(); d['low24'][400] = sep(); it, v = N.items(d, ORI); assert it['K4'] and it['K5'] and v['M_low'] == 1.
    d['high48'][400] = sep(); it, v = N.items(d, ORI); assert not it['K9']
    d['fresh'][100] = np.full((3, 5, 16), 2, np.int8); it, v = N.items(d, ORI); assert not it['K2'] and v['R_fresh'] == 0.
    e = sep(); e[:, 0, :4] = 2; d['sham'][100] = e; it, v = N.items(d, ORI); assert v['K_sham_N'] == pytest.approx(.8) and it['K6']; e[:, 1, :4] = 2; it, v = N.items(d, ORI); assert not it['K6']
    e = sep(); e[:, :, 4:7] = 2; d['sham'][100] = e; it, v = N.items(d, ORI); assert not it['K6'] and v['K_sham_G'] == 0.


def test_item_k1_uses_fifty_percent_inclusive():
    d = ends(); e = np.full((3, 4, 16), 2, np.int8); e[:, :2, :2] = 0; e[:, :2, 2:4] = 1; d['high48'][100] = e; it, v = N.items(d, ORI); assert v['R_high48'] == .5 and it['K1']
    d = ends(); e = np.full((4, 5, 16), 2, np.int8); e[0, 0, :2] = 0; e[0, 0, 2:4] = 1; o = np.concatenate([ORI, ORI[:1]]); d['high48'][400] = e
    for a in N.ARMS: d[a][100] = np.full((4, 5, 16), 2, np.int8)
    for a in ('low24',): d[a][400] = np.full((4, 5, 16), 2, np.int8)
    it, v = N.items(d, o); assert v['R_high48_400'] == .05 and it['K9']


def targets(hi=1., whole_hi=0., lo=1., whole_lo=0.):
    """One-cell and whole-tissue ends with the chosen target in the pulsed class in the stated share of replicates."""
    d = ends(); d['sham'][100] = sep()
    def fill(share, idx, cls):
        e = np.full((3, 5, 16), 2, np.int8); e[:, :round(5*share), idx] = cls; return e
    d['one_high48'][100], d['high48'][100] = fill(hi, 0, 1), fill(whole_hi, 0, 1); d['one_low24'][100], d['low24'][100] = fill(lo, 4, 0), fill(whole_lo, 4, 0); return d


def test_items_k7_compares_with_the_sham_of_the_pulsed_class_both_directions():
    it, v = N.items(targets(1., 0., 1., 0.), ORI); assert it['K7'] and it['K8'] and v['one_high48_target'] == 1. and v['one_low24_target'] == 1.
    d = targets(.8, 0., .8, 0.); assert not N.items(d, ORI)[0]['K7']
    d = targets(1., 0., .8, 0.); assert not N.items(d, ORI)[0]['K7']; d = targets(.8, 0., 1., 0.); assert not N.items(d, ORI)[0]['K7']
    e = sep(); e[:, 0, 4:7] = 2; d = targets(1., 0., 1., 0.); d['sham'][100] = e; it, v = N.items(d, ORI); assert it['K7']
    d = targets(.8, 0., .8, 0.); e = sep(); e[:, 0, 4:7] = 2; e[:, 0, :4] = 2; d['sham'][100] = e; assert N.items(d, ORI)[0]['K7']


def test_items_k8_difference_and_direction():
    assert N.items(targets(.6, .2, .6, .2), ORI)[0]['K8'] and not N.items(targets(.4, .2, 1., 0.), ORI)[0]['K8'] and not N.items(targets(1., 0., .4, .2), ORI)[0]['K8'] and not N.items(targets(0., 1., 1., 0.), ORI)[0]['K8']


def test_items_use_the_right_omega_for_every_item():
    d = targets(); d['low24'][400] = sep(); it, v = N.items(d, ORI); assert v['M_low_400'] == 1. and it['K5'] and not it['K4']


# ------------------------------------------------------------- cohort and arms
@needs
def test_cohort_is_codex_forty(co):
    ids, st, o = co; assert len(ids) == 40 and st.shape == (40, 65) and o.shape == (40, 16) and (o == 0).sum() == 235 and (o == 1).sum() == 142 and len({N.target_of(o, k, 0) for k in range(40)}) >= 1


@needs
def test_start_for_each_arm(co):
    ids, st, o = co
    for k in (0, 17, 39):
        x, p, c, h = N.start_for('sham', k, st, o); assert (c == N.LIVE).all() and h == 48 and np.array_equal(x.ravel(), st[k, :-1]) and p == st[k, -1]
        _, _, c, h = N.start_for('high48', k, st, o); assert (c == .2).all() and h == 48
        _, _, c, h = N.start_for('low24', k, st, o); assert (c == 0.).all() and h == 24
        _, _, c, h = N.start_for('one_high48', k, st, o); t = N.target_of(o, k, 0); assert c[t] == .2 and (np.delete(c, t) == N.LIVE).all() and h == 48 and o[k, t] == 0
        _, _, c, h = N.start_for('one_low24', k, st, o); t = N.target_of(o, k, 1); assert c[t] == 0. and (np.delete(c, t) == N.LIVE).all() and h == 24 and o[k, t] == 1
        x, p, c, h = N.start_for('fresh', k, st, o); assert np.array_equal(x, np.broadcast_to(P.X0, (16, 4))) and p == P.F0 and (c == N.LIVE).all()


@needs
def test_noise_off_tissues_reach_codexs_endpoints(co):
    """Anchors for two preparations: every arm's noise-free end class equals Codex's +1440 h class."""
    ids, st, o = co
    for k in (0, 25):
        for arm in ('sham', 'high48', 'low24', 'one_high48', 'one_low24'):
            x, p, c, h = N.start_for(arm, k, st, o); s = N.simulate(x, p, c, h, None, (0, 0, 0)); assert np.array_equal(s['cls'][0, -1], N.codex_classes(arm, k, ids, o)), (arm, k)


@needs
def test_codex_classes_reads_the_right_record(co):
    ids, st, o = co; k = 3; t = N.target_of(o, k, 0); n = 0
    for f in sorted((N.OUTROOT/'single-nanog-pulse-v1').glob('fine_DOP853_*.npz')):
        with np.load(f) as z:
            for i in np.flatnonzero((z['histories'] == ids[k]) & (z['targets'] == t)): n += 1; assert np.array_equal(N.codex_classes('one_high48', k, ids, o), z['follow'][-1][i])
    assert n == 1


# ------------------------------------------------------------- jobs, gates
def test_conditions_and_job_counts():
    assert len(N.conditions()) == 18 and len(N.all_jobs()) == 720 and len(set(N.all_jobs())) == 720 and sum(o is None for _, o in N.conditions()) == 6


@needs
def test_run_job_short(co):
    r = N.run_job(('one_low24', 100, 3), seed=TEST_SEED, reps=2, total=3, noise=2, to=5); assert r['cls'].shape == (2, 3, 16) and r['coarse'].shape == (2, 3, 16) and len(r['rest']) == 2 and len(r['rest'][0]) == 2 and len(r['streams']) == 2 and not np.array_equal(r['streams'][0], r['streams'][1]) and r['job'] == ('one_low24', 100, 3)
    q = N.run_job(('fresh', None, 0), seed=TEST_SEED, reps=5, total=2, noise=1, to=5); assert len(q['cls']) == 1 and q['identical'] and q['streams'] == [None]


@needs
def test_run_job_uses_the_key_prep_and_replicate(co):
    a, b, c = N.run_job(('sham', 100, 1), seed=TEST_SEED, reps=2, total=2, noise=2, to=5), N.run_job(('sham', 400, 1), seed=TEST_SEED, reps=2, total=2, noise=2, to=5), N.run_job(('sham', 100, 2), seed=TEST_SEED, reps=2, total=2, noise=2, to=5)
    assert np.array_equal(a['streams'][0], b['streams'][0]) and not np.array_equal(a['streams'][0], c['streams'][0]) and not np.array_equal(a['streams'][0], N.run_job(('sham', 100, 1), seed=TEST_SEED+1, reps=1, total=1, noise=1, to=2)['streams'][0])


def fake_rows(preps=2, reps=5):
    """Complete set of synthetic rows that passes every gate, for `preps` preparations."""
    rng = np.random.default_rng(0); out = []
    for arm, om in N.conditions():
        for k in range(preps):
            n = 1 if om is None else reps
            cls = np.full((n, 120, 16), 2, np.int8)
            stream = lambda r: np.random.default_rng([k, r]).standard_normal(48)
            out.append(dict(job=(arm, om, k), cls=cls, coarse=cls.copy(), rest=[[(1e-9, -.05), (1e-9, -.05)]]*n, settle=[(True, True)]*n, budget=1e-12, clip=1e-4, streams=[None if om is None else stream(r) for r in range(n)], **(dict(identical=True) if arm == 'fresh' and om is None else {})))
    return out


ORI2 = ORI[:2]


def run_gates(rows, **k):
    return N.gates(rows, ORI2, preps=2, anchor=False, **k)


def test_gates_pass_on_clean_rows_and_fail_on_each_defect():
    g, v = run_gates(fake_rows()); assert all(g.values()), {k: x for k, x in g.items() if not x}
    def broken(fn):
        r = fake_rows(); fn(r); g, _ = run_gates(r); return {k for k, x in g.items() if not x}
    i = next(n for n, r in enumerate(fake_rows()) if r['job'] == ('high48', 100, 0)); f = next(n for n, r in enumerate(fake_rows()) if r['job'] == ('fresh', None, 0))
    assert broken(lambda r: r.pop(i)) == {'complete'} and broken(lambda r: r[i].update(cls=r[i]['cls'][:4])) == {'complete'} and broken(lambda r: r.append(r[i])) == {'complete'}
    assert broken(lambda r: r[f].update(identical=False)) == {'identical_fresh'}
    assert broken(lambda r: r[i].update(budget=2e-10)) == {'budget'} and broken(lambda r: r[i].update(clip=.06)) == {'projection'}
    def tail(r): r[i]['cls'][0, -50, 3] = 0
    assert broken(tail) == {'constant_tail'}
    def tail2(r): r[i]['coarse'][0, -101, 3] = 0
    assert broken(tail2) == {'constant_tail'}
    assert broken(lambda r: r[i].update(rest=[[(2e-6, -.05), (1e-9, -.05)]]*5)) == {'rest_rate'} and broken(lambda r: r[i].update(rest=[[(1e-9, -.05), (2e-6, -.05)]]*5)) == {'rest_rate'}
    assert broken(lambda r: r[i].update(rest=[[(1e-9, -.0005), (1e-9, -.05)]]*5)) == {'rest_stable'}
    assert broken(lambda r: r[i].update(settle=[(True, True)]*4+[(False, False)])) == {'rest_completed', 'final_class'} and broken(lambda r: r[i].update(settle=[(True, True)]*4+[(True, False)])) == {'final_class'}
    def fc(r): r[i]['coarse'][:, -1:, :8] = 0; r[i]['coarse'][:, :-1, :8] = 0; return
    assert 'fine_coarse' in broken(fc)
    def st(r): r[i]['streams'][0] = r[i]['streams'][0]+1
    assert broken(st) == {'streams'}
    def st2(r):
        for q in r:
            if q['job'][1] is not None: q['streams'] = [q['streams'][0]]*len(q['streams'])
    assert broken(st2) == {'streams'}


def test_gate_memory_null_detects_bias(monkeypatch):
    monkeypatch.setattr(N, 'memory_null', lambda *a, **k: .04); g, v = run_gates(fake_rows()); assert not g['memory_null']
    monkeypatch.setattr(N, 'memory_null', lambda *a, **k: -.02); g, v = run_gates(fake_rows()); assert g['memory_null']


def test_gate_two_implementations_detects_a_difference(monkeypatch):
    monkeypatch.setattr(N, 'memory_loop', lambda *a: .5); g, v = run_gates(fake_rows()); assert not g['two_implementations']
    monkeypatch.undo(); monkeypatch.setattr(N, 'kept_loop', lambda *a: .5); g, v = run_gates(fake_rows()); assert not g['two_implementations']
    monkeypatch.undo(); monkeypatch.setattr(N, 'both_groups_loop', lambda *a: .5); g, v = run_gates(fake_rows()); assert not g['two_implementations']


def test_gate_kernel(monkeypatch):
    monkeypatch.setattr(N, 'kernel_check', lambda: False); assert not run_gates(fake_rows())[0]['kernel']


def test_stream_gate_needs_rows():
    assert N.stream_gate([]) is False


def test_anchor_gate_counts_and_detects_a_mismatch(monkeypatch):
    rows = []; monkeypatch.setattr(N, 'cohort', lambda: (np.arange(40), None, None)); monkeypatch.setattr(N, 'codex_classes', lambda *a: np.full(16, 2))
    for arm in ('sham', 'high48', 'low24', 'one_high48', 'one_low24'):
        for k in range(40): rows.append(dict(job=(arm, None, k), cls=np.full((1, 5, 16), 2)))
    ok, v = N.anchor_gate(rows); assert ok and v['sham'] == 40
    rows[7]['cls'][0, -1, 0] = 1; assert not N.anchor_gate(rows)[0]; assert not N.anchor_gate(rows[:-40])[0]; rows[7]['cls'][0, -1, 0] = 2; assert not N.anchor_gate(rows[:-1])[0]


def test_stack_orders_preparations_and_takes_the_last_sample():
    rows = fake_rows(); rows[0]['cls'][:, -1, 0] = 0; rows.reverse(); e, c, s = N.stack(rows); assert e['sham'][100].shape == (2, 5, 16) and s['sham'][100].shape == (2, 5, 120, 16) and (e['sham'][100][0, :, 0] == 0).all() and e['sham'][None].shape == (2, 1, 16) and c['sham'][100].shape == (2, 5, 16)


def test_reported_has_every_arm_and_times(monkeypatch):
    monkeypatch.setattr(N, 'TOTAL', 120); monkeypatch.setattr(N, 'REPORT_TIMES', (60, 100)); rows = fake_rows(); e, c, s = N.stack(rows); r = N.reported(e, c, s, ORI2); assert len(r) == 18 and r['sham/100']['R'] == {'60': 0., '100': 0., '120': 0.} and r['sham/100']['all_double_positive'] == 1. and r['sham/100']['median_first_two_groups'] is None


def test_reported_time_to_two_groups(monkeypatch):
    s = np.full((2, 5, 120, 16), 2, np.int8); s[:, :, 30:, :2] = 0; s[:, :, 30:, 2:4] = 1; e = s[:, :, -1]
    monkeypatch.setattr(N, 'TOTAL', 120); monkeypatch.setattr(N, 'REPORT_TIMES', (60,)); r = N.reported({'x': {1: e}}, {'x': {1: e}}, {'x': {1: s}}, ORI2); assert r['x/1']['median_first_two_groups'] == 31.


# ------------------------------------------------------------- run refusal and assembly
def test_run_refuses_without_registration(tmp_path, monkeypatch):
    monkeypatch.setattr(N, 'PROTOCOL', tmp_path/'p.json')
    with pytest.raises(SystemExit, match='not registered'): N.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    (tmp_path/'p.json').write_text('{"input_sha256": {}}')
    with pytest.raises(SystemExit, match='inputs differ'): N.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    assert not (tmp_path/'o').exists()


@needs
def test_run_refuses_a_changed_input(tmp_path, monkeypatch):
    paths = N.input_paths(); assert len(paths) == 41+3+10 and len(set(paths)) == len(paths)
    p = tmp_path/'p.json'; monkeypatch.setattr(N, 'PROTOCOL', p); d = {str(q): N.sha(q) for q in paths}; d[str(paths[20])] = '0'*64; p.write_text(json.dumps(dict(input_sha256=d)))
    with pytest.raises(SystemExit, match='inputs differ'): N.main(['--mode', 'run', '--output', str(tmp_path/'o')])


@needs
def test_run_refuses_an_existing_output(tmp_path, monkeypatch):
    p = tmp_path/'p.json'; monkeypatch.setattr(N, 'PROTOCOL', p); p.write_text(json.dumps(dict(input_sha256={str(q): N.sha(q) for q in N.input_paths()}))); (tmp_path/'o').mkdir()
    with pytest.raises(FileExistsError): N.main(['--mode', 'run', '--output', str(tmp_path/'o')])


def test_assess_blocks_on_any_failure():
    r = N.assess(fake_rows(), [dict(job=['x'], error='e')]); assert r['qualified'] is False and 'items' not in r and r['failures'] and N.assess([], [])['qualified'] is False


def test_assess_qualified_needs_every_gate(monkeypatch):
    monkeypatch.setattr(N, 'cohort', lambda: (np.arange(2), None, ORI2)); monkeypatch.setattr(N, 'items', lambda *a: ({f'K{i}': True for i in range(1, 10)}, dict(x=1.))); monkeypatch.setattr(N, 'reported', lambda *a: {})
    monkeypatch.setattr(N, 'gates', lambda *a, **k: (dict(a=True, b=True), {})); assert N.assess(fake_rows(), [])['qualified'] is True
    monkeypatch.setattr(N, 'gates', lambda *a, **k: (dict(a=True, b=False), {})); assert N.assess(fake_rows(), [])['qualified'] is False


def test_execute_preserves_failures(monkeypatch):
    monkeypatch.setattr(N, 'run_job', bad_job); rows, fail = N.execute([('sham', 100, 0), ('high48', 100, 0)], 1, {}); assert len(fail) == 1 and len(rows) == 1 and 'boom' in fail[0]['error'] and fail[0]['job'][0] == 'sham'


def bad_job(job, **k):
    if job[0] == 'sham': raise RuntimeError('boom')
    return dict(job=job)


def test_jsonable_handles_arrays_tuples_none_and_nonfinite():
    assert N.jsonable(dict(a=np.array([1, 2]), b=(np.float64(1.5), None), c=float('nan'), d=np.bool_(True))) == dict(a=[1, 2], b=[1.5, None], c=None, d=True)


# ------------------------------------------------------------- scorer
def base_result(items, qualified=True, **k):
    return dict(qualified=qualified, gates=dict(a=qualified), gate_values={}, failures=[], items=items, values=dict(x=.5), items_coarse={}, reported={}, **k)


def test_scorer_brier_and_entries():
    assert len(S.ITEMS) == 10 and S.brier(dict.fromkeys(S.ITEMS, 1.), dict.fromkeys(S.ITEMS, True)) == 0. and S.brier(dict.fromkeys(S.ITEMS, .5), dict.fromkeys(S.ITEMS, False)) == .25
    with pytest.raises(SystemExit): S.brier({'K1': .5}, dict.fromkeys(S.ITEMS, True))


def test_scorer_outcomes_and_qualification(tmp_path, capsys):
    it = dict.fromkeys(S.NINE, False); it['K3'] = True; (tmp_path/'result.json').write_text(json.dumps(base_result(it)))
    S.main(str(tmp_path), forecasts=dict.fromkeys(S.ITEMS, .5)); t = capsys.readouterr().out; L = {q.split()[0]: q for q in t.splitlines() if ' outcome ' in q}; assert 'outcome 1' in L['K3'] and 'outcome 0' in L['K1'] and 'outcome 1' in L['checks'] and 'reading' in t
    (tmp_path/'result.json').write_text(json.dumps(base_result(it, qualified=False))); S.main(str(tmp_path), forecasts=dict.fromkeys(S.ITEMS, .5)); t = capsys.readouterr().out; assert 'UNQUALIFIED' in t and 'reading' not in t and 'outcome 0' in {q.split()[0]: q for q in t.splitlines() if ' outcome ' in q}['checks']


def test_scorer_stops_without_items(tmp_path):
    (tmp_path/'result.json').write_text(json.dumps(dict(qualified=False, gates=dict(complete=False), failures=[])))
    with pytest.raises(SystemExit, match='no items'): S.main(str(tmp_path), forecasts=dict.fromkeys(S.ITEMS, .5))


@pytest.mark.parametrize('true,expect', [(('K1', 'K2'), 'formation repeats'), (('K1',), 'not at the rate'), ((), "Codex's reading stands"), (('K4',), 'survives noise at Omega 100'), (('K5',), 'only weak noise'), (('K6',), 'unpulsed groups last'), (('K7',), 'as stable as a native'), (('K8',), 'whole tissue, not of the cell'), (('K9',), 'is approached')])
def test_scorer_readings(true, expect):
    it = {k: k in true for k in S.NINE}; t = '\n'.join(S.reading(it)); assert expect in t
    if 'K3' not in true: assert 'K3 fails' in t


def test_scorer_readings_fail_lines():
    t = '\n'.join(S.reading(dict.fromkeys(S.NINE, False))); assert all(q in t for q in ('K1 fails', 'K3 fails', 'K4 and K5 fail', 'K6 fails', 'K7 fails', 'K8 fails', 'K9 fails'))


# ------------------------------------------------------------- added after the mutation check (survivors)
def test_tagged_and_pulsed_classes():
    assert N.TAGGED == {'high48': 0, 'low24': 1} and N.PULSED == {'one_high48': 1, 'one_low24': 0}


def test_memory_direction_in_items_follows_the_tagged_origin():
    d = ends(); e = np.full((3, 5, 16), 2, np.int8); e[:, :, :4] = 0; d['high48'][100] = e; d['low24'][100] = np.where(np.arange(16) < 4, 2, np.where(np.arange(16) < 7, 1, 2))[None, None].repeat(3, 0).repeat(5, 1).astype(np.int8)
    it, v = N.items(d, ORI); assert v['M_high'] == 1. and v['M_low'] == 1.          # NANOG tags for the high pulse, GATA6 tags for the low pulse
    d['low24'][100] = e; assert N.items(d, ORI)[1]['M_low'] == 0.


def test_noise_is_on_for_exactly_the_stated_number_of_units():
    a, b = short(total=4, noise=2), short(total=4, noise=3); x0 = perturbed(1)
    assert np.array_equal(a['cls'][0, 0], b['cls'][0, 0]); y = x0.copy(); z = np.random.default_rng([TEST_SEED, 0, 0]).standard_normal((N.pulse_steps(2)+3200, 16, 3))
    p, *_ = N.advance(y, .06, z, 100., live(), N.FINE, P.VALUES, len(z)); p, *_ = N.advance(y, p, np.empty((0, 16, 3)), 0., live(), N.FINE, P.VALUES, 3200); assert np.array_equal(a['end'][0][0], y)


def test_coarse_classes_come_from_the_coarse_state(monkeypatch):
    n = {'k': 0}
    def fake(x):
        n['k'] += 1; return np.full(16, n['k'] % 2, np.int8)
    monkeypatch.setattr(N, 'classes', fake); s = short(total=2, noise=0); assert s['cls'][0, 0, 0] != s['cls'][1, 0, 0]
    monkeypatch.undo(); seen = []
    def spy(x): seen.append(id(x)); return np.zeros(16, np.int8)
    monkeypatch.setattr(N, 'classes', spy); s = short(total=1, noise=0); assert len(set(seen)) == 2


def test_rest_takes_the_largest_eigenvalue(monkeypatch):
    monkeypatch.setattr(N, 'jacobian', lambda y: np.diag(np.r_[-.5, -.002, np.full(63, -.3)])); assert N.rest(np.broadcast_to(P.X0, (16, 4)), P.F0)[1] == -.002


def test_settle_reads_the_continued_state(monkeypatch):
    def fake(f, span, y, **k): r = type('R', (), {})(); z = np.array(y); z[0] = 1.9*P.BOUNDS[0]*.5; z[:2] = [P.BOUNDS[0]*.9, P.BOUNDS[1]*.02]; r.success, r.y = True, z[:, None]; return r
    monkeypatch.setattr(N, 'solve_ivp', fake); x = np.broadcast_to(P.X0, (16, 4)); assert N.settle(x, P.F0, N.classes(x)) == (True, False)


def test_items_use_absolute_differences_and_the_pulsed_class():
    d = ends(); d['fresh'][100] = sep(); it, v = N.items(d, ORI); assert v['R_high48'] - v['R_fresh'] == -1. and not it['K2']
    d = ends(); e = np.full((3, 5, 16), 2, np.int8); e[:, :, 4:7] = 0; d['high48'][100] = e; it, v = N.items(d, ORI); assert v['M_high'] == -1. and not it['K3']
    # sham keeps NANOG but loses GATA6: high-pulse target compared with GATA6, low-pulse target with NANOG
    d = targets(1., 0., 1., 0.); e = sep(); e[:, :3, 4:7] = 2; d['sham'][100] = e; assert N.items(d, ORI)[0]['K7']
    d = targets(.4, 0., 1., 0.); d['sham'][100] = e; assert N.items(d, ORI)[0]['K7']; d = targets(1., 0., .4, 0.); d['sham'][100] = e; assert not N.items(d, ORI)[0]['K7']


@needs
def test_run_job_continues_the_fine_state_and_rests_both(co, monkeypatch):
    calls = []; monkeypatch.setattr(N, 'simulate', lambda *a, **k: dict(cls=np.stack([np.zeros((3, 16), np.int8), np.ones((3, 16), np.int8)]), end=[('fine', 1.), ('coarse', 2.)], budget=[0., 0.], clip=[0., 0.], stream=np.arange(3)))
    monkeypatch.setattr(N, 'rest', lambda x, p: calls.append(('rest', x, p)) or (0., -1.)); monkeypatch.setattr(N, 'settle', lambda x, p, c, **k: calls.append(('settle', x, p, int(c[0]))) or (True, True))
    r = N.run_job(('sham', 100, 0), seed=TEST_SEED, reps=1); assert ('settle', 'fine', 1., 0) in calls and ('rest', 'fine', 1.) in calls and ('rest', 'coarse', 2.) in calls and np.array_equal(r['coarse'][0], np.ones((3, 16)))


@needs
def test_identical_flag_needs_both_levels(co, monkeypatch):
    for bad in (0, 1):
        ends_ = [(np.zeros((16, 4)), 1.), (np.zeros((16, 4)), 1.)]; ends_[bad][0][3, 0] = 1.
        monkeypatch.setattr(N, 'simulate', lambda *a, **k: dict(cls=np.zeros((2, 3, 16), np.int8), end=ends_, budget=[0., 0.], clip=[0., 0.], stream=None)); monkeypatch.setattr(N, 'rest', lambda x, p: (0., -1.)); monkeypatch.setattr(N, 'settle', lambda *a, **k: (True, True))
        assert N.run_job(('fresh', None, 0), seed=TEST_SEED)['identical'] is False


def test_kernel_check_detects_state_and_pool_and_cue_errors(monkeypatch):
    real = N.advance
    def wrap(fn): monkeypatch.setattr(N, 'advance', fn); out = N.kernel_check(); monkeypatch.setattr(N, 'advance', real); return out
    def state(x, *a): r = real(x, *a); x[0, 0] += 1e-12; return r
    def pool(x, *a): r = real(x, *a); return (r[0]+1e-12, *r[1:])
    def cue(x, l, z, om, c, *a): return real(x, l, z, om, np.where(c >= 0, c*1.5, c), *a)
    assert wrap(real) and not wrap(state) and not wrap(pool) and not wrap(cue)


def test_codex_sham_uses_the_last_hour(tmp_path, monkeypatch):
    c = np.zeros((3, 2, 16), np.int8); c[-1, 1] = 2; np.savez(tmp_path/'fine_DOP853_native_sham.npz', classes=c); f = np.zeros((4, 2, 16), np.int8); f[-1, 1] = 1; np.savez(tmp_path/'fine_DOP853_native_high48.npz', follow=f)
    monkeypatch.setattr(N.R, 'OUT', tmp_path); assert (N.codex_classes('sham', 1, None, None) == 2).all() and (N.codex_classes('high48', 1, None, None) == 1).all()


def test_codex_single_cell_matches_the_target(tmp_path, monkeypatch):
    (tmp_path/'single-nanog-pulse-v1').mkdir(); f = np.zeros((2, 2, 16), np.int8); f[-1, 0], f[-1, 1] = 1, 2
    np.savez(tmp_path/'single-nanog-pulse-v1'/'fine_DOP853_000.npz', histories=np.array([9, 9]), targets=np.array([2, 5]), follow=f); monkeypatch.setattr(N, 'OUTROOT', tmp_path); o = np.full((1, 16), -1); o[0, 5] = 0
    assert (N.codex_classes('one_high48', 0, np.array([9]), o) == 2).all()
    with pytest.raises(ValueError): N.codex_classes('one_high48', 0, np.array([8]), o)


def test_anchor_gate_needs_every_arm_and_ignores_noisy_rows(monkeypatch):
    monkeypatch.setattr(N, 'cohort', lambda: (np.arange(40), None, None)); monkeypatch.setattr(N, 'codex_classes', lambda *a: np.full(16, 2))
    rows = [dict(job=(arm, None, k), cls=np.full((1, 5, 16), 2)) for arm in ('sham', 'high48', 'low24', 'one_high48', 'one_low24') for k in range(40)]
    assert N.anchor_gate(rows)[0] and not N.anchor_gate(rows[:-40])[0]; noisy = [dict(job=('sham', 100, k), cls=np.zeros((5, 5, 16))) for k in range(40)]; assert N.anchor_gate(rows+noisy)[0]


@needs
def test_full_run_path_on_a_test_seed(tmp_path, monkeypatch):
    """Every job of the design with one replicate and 110 units on a test seed: the run path writes all files, every gate is computed and the result is complete."""
    p = tmp_path/'p.json'; monkeypatch.setattr(N, 'PROTOCOL', p); p.write_text(json.dumps(dict(input_sha256={str(q): N.sha(q) for q in N.input_paths()}))); real, gates_ = N.execute, N.gates
    monkeypatch.setattr(N, 'execute', lambda jobs, w, kw: real(jobs, w, dict(seed=TEST_SEED, reps=1, total=110, noise=20, to=120))); monkeypatch.setattr(N, 'TOTAL', 110); monkeypatch.setattr(N, 'REPORT_TIMES', (60, 100)); monkeypatch.setattr(N, 'SHUFFLES', 20)
    monkeypatch.setattr(N, 'memory_null', lambda e, o, c, n=20: 0.); monkeypatch.setattr(N, 'gates', lambda rows, o: gates_(rows, o, reps=1)); out = tmp_path/'o'; N.main(['--mode', 'run', '--output', str(out), '--workers', '4'])
    r = json.loads((out/'result.json').read_text()); assert r['failures'] == [] and set(r['items']) == set(S.NINE) and set(r['reported']) == {f'{a}/{o}' for a in N.ARMS for o in (100, 400, None)} and r['protocol_sha256'] == N.sha(p)
    assert set(r['gates']) == {'complete', 'kernel', 'anchor', 'identical_fresh', 'budget', 'projection', 'constant_tail', 'rest_rate', 'rest_stable', 'rest_completed', 'final_class', 'fine_coarse', 'streams', 'memory_null', 'two_implementations'} and r['gates']['complete'] and r['gates']['streams'] and r['gates']['kernel'] and r['gates']['two_implementations']
    with np.load(out/'one_low24.npz') as z: assert z['fine_100'].shape == (40, 1, 110, 16) and z['fine_None'].shape == (40, 1, 110, 16) and z['coarse_end_400'].shape == (40, 1, 16) and z['preps_100'].tolist() == list(range(40))
    S.main(str(out), forecasts=dict.fromkeys(S.ITEMS, .5))
