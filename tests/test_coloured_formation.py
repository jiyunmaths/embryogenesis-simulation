import importlib.util
import math

import numpy as np
import pytest

from benchmarks.stage_response import coloured_formation as C
from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H
from benchmarks.stage_response import lasting_fates as LF
from benchmarks.stage_response import noise_gain_map as Q
from benchmarks.stage_response import noise_gain_settled as NS

P = H.REPO/'archive/study-launches/2026-11-26-coloured-formation/design/score_coloured_formation.py'
spec = importlib.util.spec_from_file_location('score_cf', P); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
needs_settled = pytest.mark.skipif(not (C.SETTLED_B/'cases').exists(), reason='noise-gain-settled outputs not on this machine')
W, CO = 'white', 'coloured'


# ------------------------------------------------------------- constants and tasks
def test_seeds_are_distinct_and_fresh():
    assert (C.SEED, C.PILOT_SEED, C.REPLAY_SEED) == (20261217, 20261216, 20261210)
    used = {20261205, 20261206, 20261209, 20261210, 20261211, 20261212, 20261215}
    assert C.SEED not in used and C.PILOT_SEED not in used


def test_grid_and_tasks():
    assert C.WHITE_OMEGAS == (12.5, 25, 50, 100, 200, 400) and C.COLOURED_OMEGAS == (25, 50, 100, 200, 400) and C.CVS == (0., .10)
    t = C.tasks(); assert len(t) == len(set(t)) == 68 and len({C.name_of(x) for x in t}) == 68
    assert sum(x[3] == W for x in t) == 36 and sum(x[3] == CO and x[4] == C.TAU_C for x in t) == 30
    assert [x for x in t if x[3] == CO and x[4] != C.TAU_C] == [('none', 200, .10, CO, 1.0), ('none', 200, .10, CO, 5.0)]
    assert all(x[4] is None for x in t if x[3] == W)
    assert C.name_of(('none', 12.5, 0., W, None)) == 'none-O12.5-CV0.00-white' and C.name_of(('none', 200, .1, CO, 5.)) == 'none-O200-CV0.10-coloured-tau5.000'
    assert C.TAUS == (1.0, C.TAU_C, 5.0) and C.KAPPA_OMEGAS == (100, 200, 400)


def test_inherited_constants():
    assert (C.NOISE_UNITS, C.TOTAL, C.CONTINUE_TO) == (60, 600, 3000) and (C.HISTORIES, C.VECTORS, C.REPLICATES) == (48, 6, 8)
    assert C.TAU_C == LF.TAU_C == pytest.approx(4.72/2.1) and C.ETA_EVERY == 8 and C.ETA_CHECK_UNITS == 600


def test_limits_are_inherited():
    assert all(C.LIMITS[k] == M.LIMITS[k] for k in M.LIMITS) and C.LIMITS['projection_hit_fraction'] == .05
    assert C.LIMITS['null_share'] == Q.LIMITS['null_share'] == .08 and C.LIMITS['rest_rate'] == 1e-6 and C.LIMITS['rest_eigenvalue'] == -.001
    assert C.LIMITS['eta_variance'] == C.LIMITS['eta_autocorrelation'] == .02 and C.LIMITS['normalized_projection_rate'] == .005


def test_lines_and_forecasts_match_scorer():
    assert C.LINES == dict(kappa_range=(1.5, 8.), kappa_lin_factor=1.5, both_100=.75, both_400=.25, kappa_agree=2., both_calibrated=.75)
    assert C.FORECASTS == dict(F1=.80, F2=.70, F3=.45, F4=.35, F5=.70, F6=.50, F7=.55, F8=.75, F9=.50, F10=.55) == S.FORECAST


def test_jobs_and_inputs():
    j = C.jobs_for(); assert len(j) == 1+4+3+68 == len(set(j)) and j[0] == ('replay', None)
    assert [x[1] for x in j if x[0] == 'eta'] == list(C.TAUS) and [x[1] for x in j if x[0] == 'batch'] == C.tasks()
    q = C.input_paths(); assert len(q) == len(set(q)) == 4 and all(p.exists() for p in q if 'noise-gain-settled-v1' not in str(p))
    assert all(t in C.tasks() for t in C.FEASIBILITY)


def test_run_mode_refuses_without_protocol(tmp_path):
    if C.PROTOCOL.exists():
        pytest.skip('registered')
    with pytest.raises(SystemExit, match='not registered'):
        C.main(['--mode', 'run', '--output', str(tmp_path/'x')])


# ------------------------------------------------------------- linear filtering
def test_c_match_and_kappa_lin_formula():
    assert C.c_match(C.TAU_C) == pytest.approx(LF.C_MATCH)
    for tau in C.TAUS:
        assert C.kappa_lin(1., tau) == pytest.approx(1.) and C.kappa_lin(0., tau) == pytest.approx(1+tau) and C.kappa_lin(-.3, tau) == C.kappa_lin(.3, tau)
    k = C.kappa_lin_table(); assert k['none'] == pytest.approx(2.704, abs=2e-3) and k['kin2x0.5'] == pytest.approx(1.562, abs=2e-3) and k['vsn1x2'] == pytest.approx(2.924, abs=2e-3)
    assert C.slowest_rate('none') < 0 < C.slowest_rate('vsn1x2') < C.slowest_rate('kin2x0.5')
    assert [round(C.kappa_lin(C.slowest_rate('none'), t), 2) for t in C.TAUS] == [1.84, 2.70, 4.15]


@pytest.mark.parametrize('lam', [.089, .5, 1.])
def test_kappa_lin_matches_simulated_linear_mode(lam):
    """x' = -lam x + input, white (sqrt(dt) xi) against coloured (c sqrt(dt) eta, the runner's recursion): stationary variance ratio = kappa_lin."""
    rng = np.random.default_rng(3); n, dt, tau = 6000, .01, C.TAU_C; a = LF.ou_factor(dt, tau); b = math.sqrt(1-a*a); c = C.c_match(tau)
    xw, xc, eta = np.zeros(n), np.zeros(n), rng.standard_normal(n); acc_w = acc_c = 0.; m = 0; burn = int(8/lam/dt)+int(8*tau/dt); steps = burn+int(60/dt)
    for s in range(steps):
        z = rng.standard_normal(n)
        xw += -lam*xw*dt+math.sqrt(dt)*z
        xc += -lam*xc*dt+math.sqrt(dt)*(c*math.sqrt(dt)*eta); eta = a*eta+b*z           # Batch adds sqrt(dt*var)*xi with xi = c*sqrt(dt)*eta
        if s >= burn and s % 50 == 0:
            acc_w += (xw*xw).mean(); acc_c += (xc*xc).mean(); m += 1
    assert (acc_c/acc_w) == pytest.approx(C.kappa_lin(lam), rel=.08)


# ------------------------------------------------------------- integrator
def test_white_path_is_noise_gain_map_bitwise():
    g = Q.gain_matrix(.10, C.PILOT_SEED, [0, 9])
    a = Q.integrate('kin2x0.5', 25, g, [0, 9], C.PILOT_SEED, 2, 4, capture=True); b = C.integrate('kin2x0.5', 25, g, [0, 9], C.PILOT_SEED, 2, 4, W, capture=True)
    assert np.array_equal(a[1], b[1]) and np.array_equal(a[2], b[2]) and np.array_equal(a[3], b[3]) and np.array_equal(a[4], b[4]) and b[5] is None
    assert all(np.array_equal(x.x, y.x) and np.array_equal(x.hits, y.hits) and np.array_equal(x.correction, y.correction) for x, y in zip(a[0], b[0]))


def test_white_rows_equal_noise_gain_settled():
    a = NS.run_batch(('vsn1x2', 12.5, .10), seed=C.PILOT_SEED, noise_units=2, total_units=4, histories=[1, 2], to=10)
    b = C.run_batch(('vsn1x2', 12.5, .10, W, None), seed=C.PILOT_SEED, noise_units=2, total_units=4, histories=[1, 2], to=10)
    for k in ('histories', 'units', 'noise_units', 'gains', 'levels', 'settle'):
        assert a[k] == b[k], k
    assert b['eta'] is None and b['task'] == ['vsn1x2', 12.5, .10, W, None]


def test_noise_off_paths_agree_and_coloured_differs():
    g = Q.gain_matrix(.10, C.PILOT_SEED, [0, 1])
    w = C.integrate('none', 25, g, [0, 1], C.PILOT_SEED, 0, 3, W); c = C.integrate('none', 25, g, [0, 1], C.PILOT_SEED, 0, 3, CO)
    assert np.array_equal(w[2], c[2]) and np.array_equal(w[1], c[1])
    w = C.integrate('none', 25, g, [0, 1], C.PILOT_SEED, 2, 3, W); c = C.integrate('none', 25, g, [0, 1], C.PILOT_SEED, 2, 3, CO)
    c5 = C.integrate('none', 25, g, [0, 1], C.PILOT_SEED, 2, 3, CO, tau=5.)
    assert not np.array_equal(w[2], c[2]) and not np.array_equal(c[2], c5[2]) and c[5]['samples'] > 0 and w[5] is None
    with pytest.raises(ValueError):
        C.integrate('none', 25, g, [0, 1], C.PILOT_SEED, 1, 1, 'pink')


def test_noise_stops_at_window():
    """After the window the coloured and white batches follow the same deterministic flow: an extra unit of quiet changes nothing about the noise."""
    g = Q.gain_matrix(0., C.PILOT_SEED, [3])
    a = C.integrate('none', 25, g, [3], C.PILOT_SEED, 1, 2, CO, capture=True); b = C.integrate('none', 25, g, [3], C.PILOT_SEED, 1, 3, CO, capture=True)
    assert np.array_equal(a[4][:, :2], b[4][:, :2]) and a[5] == b[5]


def test_coloured_input_is_runner_recursion():
    """One unit of the coloured batch equals stepping Batch by hand with lasting_fates.coloured_inputs on the same streams."""
    h = [5]; g = Q.gain_matrix(.10, C.PILOT_SEED, h); tau = 1.0
    lev = C.integrate('vsn1x2', 50, g, h, C.PILOT_SEED, 1, 1, CO, tau=tau)[0]
    p, l = M.modify(M.factors('vsn1x2')); st = M.start_point()
    with Q.system_size(50):
        bt = [H.Batch(p, l, st['state'], st['F'], g, np.zeros((1, H.N0)), dt, True) for dt in (H.FINE, 2*H.FINE)]
        z = np.stack([np.random.default_rng([C.PILOT_SEED, 7, 5, c]).standard_normal((H.PER_UNIT, 3)) for c in range(H.N0)], 1)[:, None]
        a = LF.ou_factor(H.FINE, tau); fine, coarse, _, _ = LF.coloured_inputs(LF.eta_start(C.PILOT_SEED, h), z, a, math.sqrt(1-a*a), C.c_match(tau))
        m = np.ones(1, bool)
        for k in range(H.PER_UNIT):
            bt[0].step(k*H.FINE, 'abrupt', fine[k], m)
            if k % 2 == 1:
                bt[1].step((k-1)*H.FINE, 'abrupt', coarse[k//2], m)
    assert np.array_equal(bt[0].x, lev[0].x) and np.array_equal(bt[1].x, lev[1].x)


def test_batch_eta_equals_standalone_window():
    r = C.run_batch(('none', 25, 0., CO, 1.0), seed=C.PILOT_SEED, noise_units=3, total_units=4, histories=range(4), to=10)
    e = C.eta_check(C.PILOT_SEED, 1.0, histories=range(4), window=3, units=5)
    assert r['eta'] == e['window'] and e['full']['samples'] > e['window']['samples'] and e['units'] == 5
    e2 = C.eta_check(C.PILOT_SEED, 5.0, histories=range(4), window=3, units=3); assert e2['window'] != e['window']


def test_eta_check_statistics():
    e = C.eta_check(C.PILOT_SEED, 1.0, histories=range(6), window=10, units=40)['full']
    assert e['variance'] == pytest.approx(1., abs=.03) and e['autocorrelation'] == pytest.approx(e['expected'], abs=.03)
    assert e['expected'] == pytest.approx(math.exp(-round(1.0/(8*H.FINE))*8*H.FINE/1.0))


def test_run_batch_rebases_and_settles(tmp_path):
    (tmp_path/'cases').mkdir()
    r = C.run_batch(('kin2x0.5', 25, .10, CO, C.TAU_C), tmp_path, seed=C.PILOT_SEED, noise_units=2, total_units=4, histories=range(8), to=10)
    assert (tmp_path/r['file']).exists() and r['sha'] == M.sha(tmp_path/r['file']) and len(r['settle']) == 2 and r['settle'][0]['completed']
    with np.load(tmp_path/r['file']) as f:
        assert f['cls'].shape == (2, len(M.sample_times(2, 4)), 8, H.N0) and np.array_equal(f['gains'], np.array(r['gains']))
    assert NS.rebase(600) == 2. and NS.rebase(4) == 1.


# ------------------------------------------------------------- replay
@needs_settled
def test_replay_one_history():
    r = C.replay(histories=(9,)); assert all(r.values()), r


def test_replay_detects_changes(tmp_path, monkeypatch):
    h = [0, 1]; g = Q.gain_matrix(.10, C.REPLAY_SEED, list(range(48)))
    _, cls, GN, T, _, _ = C.integrate('none', 100, g[:2], h, C.REPLAY_SEED, 2, 3, W)
    full = lambda a: np.concatenate([a, np.repeat(a[:, :, -1:], 46, axis=2)], axis=2)
    d = tmp_path/'cases'; d.mkdir(); f = d/f'{Q.name_of(C.REPLAY_TASK)}.npz'
    monkeypatch.setattr(C, 'SETTLED_B', tmp_path); monkeypatch.setattr(C, 'NOISE_UNITS', 2); monkeypatch.setattr(C, 'TOTAL', 3)
    np.savez(f, cls=full(cls), GN=full(GN), times=T, gains=g); assert all(C.replay(h).values())
    c2 = full(cls).copy(); c2[0, -1, 1, 3] = (c2[0, -1, 1, 3]+1) % 4; np.savez(f, cls=c2, GN=full(GN), times=T, gains=g); r = C.replay(h); assert not r['classes'] and r['levels']
    g2 = full(GN).copy(); g2[1, 5, 0, 2, 1] += 1e-6; np.savez(f, cls=full(cls), GN=g2, times=T, gains=g); r = C.replay(h); assert r['classes'] and not r['levels']


# ------------------------------------------------------------- kappa-hat
LAD_UP = {12.5: .2, 25: .3, 50: .4, 100: .55, 200: .7, 400: .8}


def test_kappa_hat_interpolates_in_log_omega():
    r = C.kappa_hat(200, .35, LAD_UP); assert r['status'] == 'ok' and r['bracket'] == [25, 50] and r['value'] == pytest.approx(200/(25*2**.5))
    assert C.kappa_hat(100, .55, LAD_UP)['value'] == pytest.approx(1.) and C.kappa_hat(400, .2, LAD_UP)['value'] == pytest.approx(32.)
    down = {o: 1-v for o, v in LAD_UP.items()}; assert C.kappa_hat(200, .65, down)['value'] == pytest.approx(200/(25*2**.5))


def test_kappa_hat_censored_and_undefined():
    assert C.kappa_hat(400, .9, LAD_UP) == dict(status='censored', value=None, bound=('<=', 1.))
    assert C.kappa_hat(25, .1, LAD_UP) == dict(status='censored', value=None, bound=('>=', 2.))
    down = {12.5: 1., 25: 1., 50: .9, 100: .45, 200: .1, 400: 0.}
    assert C.kappa_hat(100, 1., down)['status'] == 'censored' and C.kappa_hat(100, 1., down)['bound'] == ('>=', 8.)
    assert C.kappa_hat(100, .95, down)['value'] == pytest.approx(100/(25*2**.5))
    assert C.kappa_hat(100, .5, {12.5: .2, 25: .6, 50: .4, 100: .7, 200: .8, 400: .9})['status'] == 'undefined'
    assert C.kappa_hat(100, .5, {o: .5 for o in LAD_UP})['status'] == 'undefined' and C.kappa_hat(100, None, LAD_UP)['status'] == 'undefined'
    assert C.kappa_hat(100, .5, {**LAD_UP, 50: None})['status'] == 'undefined'


def test_kappa_hat_two_implementations_agree():
    rng = np.random.default_rng(11)
    for _ in range(600):
        y = np.sort(np.round(rng.uniform(0, 1, 6), 1 if rng.random() < .3 else 6))
        y = y if rng.random() < .5 else y[::-1]; lad = dict(zip(C.WHITE_OMEGAS, y.tolist())); yc = float(np.round(rng.uniform(-.1, 1.1), 1 if rng.random() < .3 else 6)); oc = float(rng.choice(C.COLOURED_OMEGAS))
        a, b = C.kappa_hat(oc, yc, lad)['value'], C.kappa_hat_loop(oc, yc, lad)
        assert (a is None) == (b is None) and (a is None or a == pytest.approx(b, rel=1e-12)), (lad, yc)
        if a is not None:
            assert S.kappa_hat(oc, yc, lad) == pytest.approx(a, rel=1e-12)
        else:
            assert S.kappa_hat(oc, yc, lad) is None


def test_geometric_mean():
    assert C.geometric_mean([2., 8., None], 2) == pytest.approx(4.) and C.geometric_mean([2., None, None], 2) is None and C.geometric_mean([3.], 1) == pytest.approx(3.)


# ------------------------------------------------------------- items on synthetic readouts
def synth(kappa=dict(none=2.7, **{'kin2x0.5': 1.6, 'vsn1x2': 2.9}), tau_kappa=(1.8, 2.7, 4.2), kappa_both=2.7, both_c=None):
    """S_W(Omega) = 0.1 + 0.12 log2(Omega/12.5); S_C(Omega) = S_W(Omega/kappa). both_W(Omega) is 1 up to Omega 25, then falls linearly in log Omega to 0 at 400."""
    sw = lambda o: .1+.12*math.log2(o/12.5); bw = lambda o: min(1., max(0., 1-math.log2(o/25)/4)); D = {}
    for t in C.tasks():
        k, o, cv, noise, tau = t
        if noise == W:
            D[t] = dict(S=sw(o) if cv else 0., both=bw(o) if k == 'none' else 1., n_share=.5)
        else:
            kp = dict(zip(C.TAUS, tau_kappa))[tau] if tau != C.TAU_C else kappa[k]
            D[t] = dict(S=sw(o/kp) if cv else 0., both=(bw(o/kappa_both) if k == 'none' and cv == 0 else 1.) if both_c is None else both_c, n_share=.5)
    return D


def test_kappa_tables_recover_kappa():
    D = synth(); K = C.kappa_tables(D)
    for k, v in dict(none=2.7, **{'kin2x0.5': 1.6, 'vsn1x2': 2.9}).items():
        assert K['kappa_S'][k] == pytest.approx(v)
    assert K['kappa_both'] == pytest.approx(2.7) and [K['tau'][t]['value'] for t in C.TAUS] == pytest.approx([1.8, 2.7, 4.2])
    assert K['n_share']['none'][100]['status'] == 'undefined'


def test_items_on_synthetic():
    klin = C.kappa_lin_table(); D = synth(); it = C.items(D, C.kappa_tables(D), klin)
    assert it == dict(F1=True, F2=True, F3=True, F4=True, F5=True, F6=True, F7=True, F8=True, F9=True, F10=True)
    D = synth(kappa=dict(none=1., **{'kin2x0.5': 1., 'vsn1x2': 1.}), tau_kappa=(1., 1., 1.), kappa_both=1.)
    it = C.items(D, C.kappa_tables(D), klin)
    assert not any(it[k] for k in ('F1', 'F2', 'F3', 'F4', 'F10')) and it['F7'] and not it['F5'] and not it['F6'] and it['F9'] and it['F8']


def test_items_edges():
    klin = C.kappa_lin_table()
    D = synth(kappa=dict(none=12., **{'kin2x0.5': 1.6, 'vsn1x2': 2.9})); it = C.items(D, C.kappa_tables(D), klin)
    assert it['F2'] and it['F3'] and it['F4'] and not it['F7']                        # none's 12: censored at Omega 100, 12 at 200/400, outside [1.5, 8]
    D = synth(kappa=dict(none=2.7, **{'kin2x0.5': 3.5, 'vsn1x2': 2.9})); it = C.items(D, C.kappa_tables(D), klin); assert not it['F4'] and it['F3']
    D = synth(kappa=dict(none=4.5, **{'kin2x0.5': 3.0, 'vsn1x2': 4.6})); it = C.items(D, C.kappa_tables(D), klin); assert not it['F3'] and it['F2'] and it['F4']
    D = synth(tau_kappa=(2.7, 2.7, 4.2)); assert not C.items(D, C.kappa_tables(D), klin)['F10']
    D = synth(both_c=.74); it = C.items(D, C.kappa_tables(D), klin); assert not it['F5'] and it['F6'] and not it['F8']
    D = synth(); D[('vsn1x2', 200, .10, CO, C.TAU_C)]['S'] = D[('vsn1x2', 100, .10, CO, C.TAU_C)]['S']; assert not C.items(D, C.kappa_tables(D), klin)['F9']
    D = synth(); D[('none', 400, .10, CO, C.TAU_C)]['S'] = D[('none', 400, .10, W, None)]['S']
    it = C.items(D, C.kappa_tables(D), klin); assert it['F1']                         # one kinetics fails, two still hold
    D[('vsn1x2', 100, .10, CO, C.TAU_C)]['S'] = 1.; assert not C.items(D, C.kappa_tables(D), klin)['F1']


def test_brier():
    o = {k: True for k in C.FORECASTS}; assert C.brier(o) == pytest.approx(np.mean([(1-v)**2 for v in C.FORECASTS.values()]))


# ------------------------------------------------------------- gates
NULL_CLS = np.random.default_rng(12345).integers(0, 2, (48, 16)).tolist()


def fake_row(task, hit=0., eta=None, rate=1e-9, final=True):
    lvl = lambda li: dict(level=li, end_cls=NULL_CLS, noise_end_cls=NULL_CLS, end_G=[[1.]*16]*48, end_N=[[1.]*16]*48, constant_tail=True, budget=0., hit_fraction=hit, projection_rate=0.)
    return dict(task=list(task), histories=list(range(48)), gains=Q.gain_matrix(task[2], C.SEED, range(48)).tolist(), levels=[lvl(0), lvl(1)], eta=eta,
                settle=[dict(level=li, rate=rate, eigenvalue=-.01, completed=True, final_class=final) for li in (0, 1)])


def fake_eta(tau, v=1., shift=0.):
    e = math.exp(-round(tau/(8*H.FINE))*8*H.FINE/tau); w = dict(variance=1.001, autocorrelation=e, expected=e, samples=10)
    return dict(tau=tau, full=dict(variance=v, autocorrelation=e+shift, expected=e, samples=99), window=w, units=600)


REF = dict(case=['none', 0.], em_endpoint=[0., 0.], end_classes_equal=[True, True], class_agreement=[1., 1.], order_ratio=None, solver_difference=0., success=dict(BDF=True, Radau=True))


def all_good():
    etas = [fake_eta(t) for t in C.TAUS]; by = {e['tau']: e['window'] for e in etas}
    rows = [fake_row(t, eta=by[t[4]] if t[3] == CO else None) for t in C.tasks()]
    return rows, [REF]*4, dict(a=True), etas


def test_gates_pass_on_clean_inputs():
    rows, refs, rep, etas = all_good(); g, v = C.gates(rows, refs, M.start_point(), rep, etas); assert all(g.values()), {k: x for k, x in g.items() if not x}
    assert {'eta', 'eta_prefix', 'complete', 'replay_identity', 'rest_rate', 'final_class', 'null_share', 'projection_hits'} <= set(g)


def test_hit_gate_white_only():
    rows, refs, rep, etas = all_good(); rows[40]['levels'][0]['hit_fraction'] = .5; assert rows[40]['task'][3] == CO
    g, v = C.gates(rows, refs, M.start_point(), rep, etas); assert g['projection_hits'] and v['hit_fraction_coloured'] == .5
    rows[0]['levels'][1]['hit_fraction'] = .0501; assert not C.gates(rows, refs, M.start_point(), rep, etas)[0]['projection_hits']
    rows[0]['levels'][1]['hit_fraction'] = .05; assert C.gates(rows, refs, M.start_point(), rep, etas)[0]['projection_hits']


def test_eta_gates():
    rows, refs, rep, etas = all_good(); st = M.start_point()
    bad = [fake_eta(t, v=1.021) if t == 5. else fake_eta(t) for t in C.TAUS]; assert not C.gates(rows, refs, st, rep, bad)[0]['eta']
    bad = [fake_eta(t, shift=-.021) if t == 1. else fake_eta(t) for t in C.TAUS]; assert not C.gates(rows, refs, st, rep, bad)[0]['eta']
    ok = [fake_eta(t, v=.981, shift=.019) for t in C.TAUS]; assert C.gates(rows, refs, st, rep, ok)[0]['eta']
    rows[-1]['eta'] = dict(rows[-1]['eta'], variance=1.002); assert not C.gates(rows, refs, st, rep, etas)[0]['eta_prefix']
    rows[-1]['eta'] = None; assert not C.gates(rows, refs, st, rep, etas)[0]['eta_prefix']


def test_completeness_and_other_gates():
    rows, refs, rep, etas = all_good(); st = M.start_point()
    assert not C.gates(rows[:-1], refs, st, rep, etas)[0]['complete'] and not C.gates(rows, refs[:3], st, rep, etas)[0]['complete']
    assert not C.gates(rows, refs, st, rep, etas[:2])[0]['complete'] and not C.gates(rows, refs, st, None, etas)[0]['complete']
    assert not C.gates(rows, refs, st, dict(a=False), etas)[0]['replay_identity']
    r2 = [dict(r) for r in rows]; r2[5] = fake_row(tuple(rows[5]['task']), rate=2e-6); assert not C.gates(r2, refs, st, rep, etas)[0]['rest_rate']
    r2[5] = fake_row(tuple(rows[5]['task']), final=False); assert not C.gates(r2, refs, st, rep, etas)[0]['final_class']
    r2 = [dict(r) for r in rows]; r2[0] = dict(r2[0], histories=list(range(47))); assert not C.gates(r2, refs, st, rep, etas)[0]['complete']


# ------------------------------------------------------------- end to end on fake outputs
SPLIT = ('none', 100, 0., 'coloured', C.TAU_C)


def fake_output(tmp_path, seed=0, split=False):
    """Random end classes (fine = coarse), short times, rows and etas that pass every gate.
    split: at SPLIT the fine level forms both groups in every history and the coarse level none, so F5 differs between levels."""
    rng = np.random.default_rng(seed); (tmp_path/'cases').mkdir(); T = M.sample_times(2, 4); rows = []
    etas = [fake_eta(t) for t in C.TAUS]; by = {e['tau']: e['window'] for e in etas}
    for t in C.tasks():
        g = Q.gain_matrix(t[2], C.SEED, range(48)); p = .5 if t[2] == 0 else None
        base = rng.integers(0, 2, (48, 16)) if p else (g > 1).astype(int)^(rng.random((48, 16)) < .2)
        cls = np.repeat(np.repeat(base[None, None], len(T), 1), 2, 0).astype(np.int8)
        if split and t == SPLIT:
            cls[0, -1] = np.tile([0, 1], 8)[None]; cls[1, -1] = 0
        np.savez_compressed(tmp_path/'cases'/f'{C.name_of(t)}.npz', cls=cls, GN=np.zeros(cls.shape+(2,), np.float32), times=T, histories=np.arange(48), gains=g)
        r = fake_row(t, eta=by[t[4]] if t[3] == CO else None); r['gains'] = g.tolist()
        for lv in r['levels']:
            lv['end_cls'] = base.tolist(); lv['noise_end_cls'] = base.tolist()
        rows.append(r)
    return rows, etas


def test_assess_end_to_end_and_scorer(tmp_path):
    rows, etas = fake_output(tmp_path); res = C.assess(tmp_path, rows, [REF]*4, [dict(a=True)], etas, [], M.start_point())
    assert res['qualified'], {k: v for k, v in res['gates'].items() if not v}
    D = C.describe_all(C.Cases(tmp_path), 0); assert res['items'] == C.items(D, C.kappa_tables(D), C.kappa_lin_table())
    assert res['brier'] == pytest.approx(C.brier(res['items'])) and len(res['values']) == 68 and set(res['kappa']) >= {'S', 'both', 'tau', 'kappa_S', 'kappa_both'}
    import json
    (tmp_path/'result.json').write_text(json.dumps(M.jsonable(res)))
    sc = S.score(tmp_path); assert sc['agree'] and sc['qualified'] and sc['brier'] == pytest.approx(res['brier'])
    qs = sc['quantities']; assert len(qs) >= 40 and all((v['S'] is None) == (res['values'][n]['S'] is None) and (v['S'] is None or abs(v['S']-res['values'][n]['S']) < 1e-12) and v['both'] == res['values'][n]['both'] for n, v in qs.items())


def test_assess_preserves_failures(tmp_path):
    rows, etas = fake_output(tmp_path); res = C.assess(tmp_path, rows, [REF]*4, [dict(a=True)], etas, [dict(job=['x'], error='boom')], M.start_point())
    assert not res['qualified'] and not res['gates']['no_failed_job'] and res['failures']


def test_scorer_detects_disagreement(tmp_path):
    rows, etas = fake_output(tmp_path, seed=1); res = C.assess(tmp_path, rows, [REF]*4, [dict(a=True)], etas, [], M.start_point())
    import json
    res['items']['F5'] = not res['items']['F5']; (tmp_path/'result.json').write_text(json.dumps(M.jsonable(res)))
    assert not S.score(tmp_path)['agree']


def test_scorer_needs_qualified(tmp_path):
    rows, etas = fake_output(tmp_path, seed=2); res = C.assess(tmp_path, rows, [REF]*4, [dict(a=True)], etas, [dict(job=['x'], error='boom')], M.start_point())
    import json
    (tmp_path/'result.json').write_text(json.dumps(M.jsonable(res))); sc = S.score(tmp_path); assert not sc['qualified'] and sc['items'] is None


# ------------------------------------------------------------- added after the first mutation pass
def test_rebase_applies_to_both_run_averaged_checks(monkeypatch):
    g = Q.gain_matrix(.10, C.PILOT_SEED, [0, 1]); lev = C.integrate('kin2x0.5', 1, g, [0, 1], C.PILOT_SEED, 2, 4, W)[0]      # Omega 1: clipping certain
    monkeypatch.setattr(NS, 'rebase', lambda total: 3.)
    r = C.run_batch(('kin2x0.5', 1, .10, W, None), seed=C.PILOT_SEED, noise_units=2, total_units=4, histories=[0, 1], to=10); sc = M.scale_bounds(M.factors('kin2x0.5'))
    for li, bt in enumerate(lev):
        assert r['levels'][li]['hit_fraction'] == pytest.approx(3*float((bt.hits/np.maximum(bt.cell_steps, 1)).max())) and r['levels'][li]['hit_fraction'] > 0
        assert r['levels'][li]['projection_rate'] == pytest.approx(3*float((bt.correction/(H.N0*4*sc)).max()))


def test_kappa_both_uses_summary_omegas_only():
    D = synth(); D[('none', 50, 0., CO, C.TAU_C)]['both'] = .3; D[('none', 25, 0., CO, C.TAU_C)]['both'] = .9
    assert C.kappa_tables(D)['kappa_both'] == pytest.approx(2.7)


def scorer_items(D):
    g = lambda t: D[t]
    return S.items_from(lambda k, o: g((k, o, .10, W, None))['S'], lambda k, o, tau=C.TAU_C: g((k, o, .10, CO, tau))['S'],
                        lambda o: g(('none', o, 0., W, None))['both'], lambda k, o, cv: g((k, o, cv, CO, C.TAU_C))['both'])[0]


def scenarios():
    out = [synth(), synth(kappa=dict(none=1., **{'kin2x0.5': 1., 'vsn1x2': 1.}), tau_kappa=(1., 1., 1.), kappa_both=1.),
           synth(kappa=dict(none=12., **{'kin2x0.5': 1.6, 'vsn1x2': 2.9})), synth(kappa=dict(none=2.7, **{'kin2x0.5': 3.5, 'vsn1x2': 2.9})),
           synth(kappa=dict(none=4.5, **{'kin2x0.5': 3.0, 'vsn1x2': 4.6})), synth(tau_kappa=(2.7, 2.7, 4.2)), synth(kappa=dict(none=5.0, **{'kin2x0.5': 1.6, 'vsn1x2': 2.9}), tau_kappa=(1.8, 5.0, 4.2)), synth(both_c=.74),
           synth(kappa=dict(none=12., **{'kin2x0.5': 1.6, 'vsn1x2': 12.})), synth(kappa_both=6.), synth(kappa=dict(none=20., **{'kin2x0.5': 1.6, 'vsn1x2': 2.9})),
           synth(kappa=dict(none=2.7, **{'kin2x0.5': 2.0, 'vsn1x2': 2.9}))]
    d = synth(); d[('none', 400, 0., CO, C.TAU_C)]['both'] = .25; out.append(d)
    d = synth(); d[('kin2x0.5', 50, .10, CO, C.TAU_C)]['both'] = .7; out.append(d)
    d = synth(); d[('vsn1x2', 200, .10, CO, C.TAU_C)]['S'] = d[('vsn1x2', 100, .10, CO, C.TAU_C)]['S']; out.append(d)
    d = synth(); d[('none', 400, .10, CO, C.TAU_C)]['S'] = d[('none', 400, .10, W, None)]['S']; d[('vsn1x2', 100, .10, CO, C.TAU_C)]['S'] = 1.; out.append(d)
    return out


def test_scorer_items_match_runner_on_scenarios():
    klin = C.kappa_lin_table(); seen = set()
    for D in scenarios():
        it = C.items(D, C.kappa_tables(D), klin); assert scorer_items(D) == it; seen.add(tuple(sorted(it.items())))
    assert len(seen) >= 10


def test_new_edges():
    klin = C.kappa_lin_table(); sc = scenarios(); f = lambda D: C.items(D, C.kappa_tables(D), klin)
    assert not f(sc[8])['F2'] and f(sc[0])['F2']                                     # two kinetics out of range
    assert not f(sc[9])['F7'] and f(sc[0])['F7']                                     # ratio below one half
    assert not f(sc[6])['F10']                                                       # middle tau out of order
    assert C.kappa_tables(sc[10])['kappa_S']['none'] is None and not f(sc[10])['F4']  # only one defined value
    assert f(sc[12])['F6'] and not f(sc[13])['F8'] and f(sc[13])['F5']               # 0.25 holds; Omega 50 counts for F8


def test_null_share_is_two_sided():
    rows, refs, rep, etas = all_good(); st = M.start_point()
    neg = [[int((r+c) % 2) for c in range(16)] for v in range(6) for r in range(8)]; assert Q.gain_share(neg) < -.08
    i = next(j for j, r in enumerate(rows) if r['task'][2] == 0.); rows[i] = dict(rows[i], levels=[dict(lv, end_cls=neg) for lv in rows[i]['levels']])
    assert not C.gates(rows, refs, st, rep, etas)[0]['null_share']


def test_replicate_gain_blocks_checked():
    rows, refs, rep, etas = all_good(); st = M.start_point()
    i = next(j for j, r in enumerate(rows) if r['task'][2] > 0); g = np.array(rows[i]['gains']); g[1] = g[1]*1.01; rows[i] = dict(rows[i], gains=g.tolist())
    assert not C.gates(rows, refs, st, rep, etas)[0]['replicate_gains']


def test_assess_checks_kappa_implementations(tmp_path, monkeypatch):
    rows, etas = fake_output(tmp_path, seed=3); D = C.describe_all(C.Cases(tmp_path), 0)
    monkeypatch.setattr(C, 'kappa_hat', lambda *a: dict(status='ok', value=2., bracket=[25, 50])); monkeypatch.setattr(C, 'kappa_hat_loop', lambda *a: 2.002)   # both defined, values differ
    res = C.assess(tmp_path, rows, [REF]*4, [dict(a=True)], etas, [], M.start_point()); assert not res['gates']['two_implementations'] and not res['qualified']


def test_assess_reads_fine_level_and_scorer_too(tmp_path):
    rows, etas = fake_output(tmp_path, seed=4, split=True); res = C.assess(tmp_path, rows, [REF]*4, [dict(a=True)], etas, [], M.start_point())
    assert res['values'][C.name_of(SPLIT)]['both'] == 1. and res['values_coarse'][C.name_of(SPLIT)]['both'] == 0.
    assert res['items']['F5'] and not res['items_coarse']['F5']
    import json
    (tmp_path/'result.json').write_text(json.dumps(M.jsonable(res))); sc = S.score(tmp_path)
    assert sc['agree'] and sc['quantities'][C.name_of(SPLIT)]['both'] == 1.


def test_scorer_constants_and_helpers():
    k = C.kappa_lin_table(); assert all(abs(S.KLIN[x]-k[x]) < 1e-3 for x in C.KINETICS)
    assert (S.WHITE, S.COL, S.TAU, S.TAU_ARM, S.SUMMARY) == (C.WHITE_OMEGAS, C.COLOURED_OMEGAS, C.TAU_C, C.TAU_ARM, C.KAPPA_OMEGAS)
    rng = np.random.default_rng(5)
    for _ in range(200):
        e = rng.integers(0, 4, (48, 16)); e[:5, :] = 2; e[5, :2] = [0, 1]; e[6, :3] = [0, 0, 1]
        assert S.both(e) == M.both_fraction(e)
        x = Q.gain_share(e); y = S.icc(e); assert (x is None) == (y is None) and (x is None or abs(x-y) < 1e-12)
    for t in C.tasks():
        assert S.name(*t) == C.name_of(t) if t[3] == CO else S.name(*t[:4]) == C.name_of(t)
