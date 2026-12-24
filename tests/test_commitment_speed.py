import importlib.util
import json

import numpy as np
import pytest

from benchmarks.stage_response import commitment_speed as M
from benchmarks.stage_response import high_both_progenitor as H

P = H.REPO/'archive/study-launches/2026-11-24-commitment-speed/design/score_commitment_speed.py'
spec = importlib.util.spec_from_file_location('score_cs', P); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)


def test_start_is_the_published_coexpressing_state():
    s = M.start_point(); assert s['state'][:2] == pytest.approx([.960, 1.501], abs=1e-3) and s['F'] == pytest.approx(.0585, abs=1e-4) and s['residual'] <= 1e-10
    assert s['antisymmetric_max_real'] < 0 and M.classes(H.params(), np.array([s['state']]))[0] == 2


def test_factors_change_only_their_parameters():
    p0, l0 = M.modify({}); assert p0 == H.params() and l0 == H.lig()
    p, l = M.modify(M.factors('kin2x0.5')); assert p['Kin2'] == .5*p0['Kin2'] and {k for k in p if p[k] != p0[k]} == {'Kin2'} and l == l0
    p, l = M.modify(M.factors('candidate1')); f = M.candidate_factors(); assert len(f) == 18
    for k, v in f.items(): assert (l[k]/l0[k] if k in l0 else p[k]/p0[k]) == pytest.approx(v)
    assert f['Kin2'] == pytest.approx(.536, abs=1e-3) and M.factors('none') == {}
    assert M.modify({'Kin2': .5}, .5)[0]['Kin2'] == pytest.approx(.75*p0['Kin2'])


def test_kinetics_follow_the_form():
    f = M.factors('kin2x0.5'); k = lambda form, t: M.kinetics_at(form, f, t)[0]['Kin2']/H.params()['Kin2']
    assert k('main', 0) == k('main', 299) == .5
    assert [round(k('ramp', t), 3) for t in (0, 2.5, 5, 50)] == [1., .75, .5, .5]
    assert k('revert', 59.99) == .5 and k('revert', 60) == 1. and k('main', 60) == .5
    assert M.kinetics_at('revert', f, 3, revert_at=3)[0]['Kin2'] == H.params()['Kin2']


def test_tasks_are_nineteen_unique_batches():
    t = M.tasks(); assert len(t) == 19 == len(set(t)) and sum(x[2] == 'main' for x in t) == 15 and len({M.name_of(x) for x in t}) == 19


def test_gains_are_shared_between_b_and_c_and_absent_in_a():
    b, c = M.gain_vector('b', 3, 1), M.gain_vector('c', 3, 1); assert np.array_equal(b, c) and np.array_equal(M.gain_vector('a', 3, 1), np.ones(16)) and not np.array_equal(b, M.gain_vector('b', 4, 1))
    assert np.std(np.log(np.concatenate([M.gain_vector('b', h, 1) for h in range(200)]))) == pytest.approx(.0998, abs=.003)


def test_pilot_and_registered_streams_differ():
    assert M.PILOT_SEED != M.SEED and not np.array_equal(M.gain_vector('b', 900, M.PILOT_SEED), M.gain_vector('b', 900, M.SEED))


def test_sample_times():
    t = M.sample_times(60, 300); assert len(t) == 1+480+240 and t[0] == 0 and t[1] == pytest.approx(.125) and t[480] == pytest.approx(60) and t[-1] == 300 and np.all(np.diff(t) > 0)


def small(task, hs=(0, 1), noise=3, total=6, **k):
    return M.run_batch(task, hs, seed=5, noise_units=noise, total_units=total, capture=True, **k)


def test_batch_matches_a_direct_euler_step_loop():
    """Independent Euler-Maruyama over the published equations with the same increments, main form."""
    (row, st) = small(('kin2x0.5', 'b', 'main'), hs=(0,), noise=1, total=1); p, l = M.modify(M.factors('kin2x0.5')); g = M.gain_vector('b', 0, 5)
    s = M.start_point(); x = np.tile(s['state'], (16, 1)); F = s['F']; gens = [np.random.default_rng([5, 7, 0, c]) for c in range(16)]
    z = np.stack([q.standard_normal((H.PER_UNIT, 3)) for q in gens], 1); dt = H.FINE
    for k in range(H.PER_UNIT):
        pG, dG, pN, dN, pR, dR, dE = H.terms(p, x, F, 0., g); y = x.copy()
        for j, (a, b) in enumerate(((pG, dG), (pN, dN), (pR, dR))):
            y[:, j] = x[:, j]+dt*(a-b)+np.sqrt(dt*(a+b)/H.OMEGA)*z[k, :, j]
        y[:, 3] = np.clip(x[:, 3]+dt*dE, 0, 1); q = H.ligand_production(l, x[:, 1]).mean(); F = F+dt*(q-l['kdf']*F); x = np.maximum(y, 0)
    assert np.allclose(st[0, 0, 0], np.r_[x.ravel(), F], rtol=0, atol=1e-12)


def test_noise_stops_at_the_noise_end_and_the_tail_is_deterministic():
    """After the noise ends, each level must follow a noise-free Euler continuation of its own saved state."""
    (_, st) = small(('kin2x0.5', 'b', 'main'), hs=(0,), noise=2, total=4); p, l = M.modify(M.factors('kin2x0.5')); g = M.gain_vector('b', 0, 5)
    for li, dt in ((0, H.FINE), (1, 2*H.FINE)):
        x, F = st[li, 1, 0, :64].reshape(16, 4).copy(), st[li, 1, 0, 64]
        for _ in range(int(round(2/dt))):
            dx, dF, _ = H.drift(p, l, x, F, 0., g); x = np.maximum(x+dt*dx, 0); x[:, 3] = np.minimum(x[:, 3], 1); F = F+dt*dF
        assert np.allclose(st[li, 3, 0], np.r_[x.ravel(), F], rtol=0, atol=1e-11)
    (_, c) = small(('kin2x0.5', 'c', 'main'), hs=(0,), noise=2, total=2); (_, b) = small(('kin2x0.5', 'b', 'main'), hs=(0,), noise=2, total=2)
    assert not np.array_equal(c, b)


def test_coarse_increments_are_the_scaled_pair_sums(monkeypatch):
    """The coarse level must receive (z1 + z2)/sqrt(2) of the fine increments, so both levels share unit variance per step."""
    got = {H.FINE: [], 2*H.FINE: []}
    monkeypatch.setattr(H.Batch, 'step', lambda self, t, arm, xi, mask: got[self.dt].append(xi.copy()))
    M.run_batch(('kin2x0.5', 'b', 'main'), [0], seed=5, noise_units=1, total_units=1); f, c = np.array(got[H.FINE]), np.array(got[2*H.FINE])
    assert np.allclose(c, (f[::2]+f[1::2])/np.sqrt(2.), rtol=0, atol=1e-14) and c.std() == pytest.approx(1., abs=.02)


def test_histories_do_not_depend_on_which_others_run():
    (_, a) = small(('kin2x0.5', 'b', 'main'), hs=(0, 1), total=3); (_, b) = small(('kin2x0.5', 'b', 'main'), hs=(1,), total=3)
    assert np.allclose(a[:, :, 1], b[:, :, 0], rtol=0, atol=1e-12)


def test_revert_equals_main_until_the_noise_ends_then_differs():
    (_, a) = small(('kin2x0.5', 'b', 'main'), hs=(0,), noise=2, total=5); (_, b) = small(('kin2x0.5', 'b', 'revert'), hs=(0,), noise=2, total=5)
    assert np.array_equal(a[:, :2], b[:, :2]) and not np.array_equal(a[:, 3:], b[:, 3:])


def test_ramp_starts_published_and_ends_at_the_target():
    (_, a) = small(('kin2x0.5', 'b', 'main'), hs=(0,), noise=7, total=7); (_, r) = small(('kin2x0.5', 'b', 'ramp'), hs=(0,), noise=7, total=7); (_, n) = small(('none', 'b', 'main'), hs=(0,), noise=7, total=7)
    d = lambda x, y, u: np.abs(x[0, u]-y[0, u]).max()
    assert d(r, n, 0) < d(a, n, 0) and d(r, n, 6) > d(r, n, 0)


def test_ramp_reaches_exactly_the_target_parameters(monkeypatch):
    seen = []
    orig = H.Batch.step
    monkeypatch.setattr(H.Batch, 'step', lambda self, *a: (seen.append((a[0], self.dt, self.p['Kin2']))), raising=False)
    monkeypatch.setattr(M, 'classes', lambda p, x: np.zeros(x.shape[:-1], int))
    M.run_batch(('kin2x0.5', 'b', 'ramp'), [0], seed=5, noise_units=7, total_units=7); k0 = H.params()['Kin2']
    fine = [(t, k) for t, dt, k in seen if dt == H.FINE]; assert fine[0][1] == pytest.approx(k0) and all(k == pytest.approx(.5*k0) for t, k in fine if t >= 5) and dict(fine)[2.5] == pytest.approx(.75*k0)
    coarse = [(t, k) for t, dt, k in seen if dt == 2*H.FINE]; assert dict(coarse)[2.5] == pytest.approx(.75*k0) and all(k == pytest.approx(.5*k0) for t, k in coarse if t >= 5)
    assert orig is not H.Batch.step


CL = np.array([2]*10)


def series_cls(frac_by_time, cells=16, hist=2):
    out = []
    for f in frac_by_time:
        n = int(round(f*cells*hist)); v = np.full(cells*hist, 2); v[:n] = [0 if i % 2 else 1 for i in range(n)]; out.append(v.reshape(hist, cells))
    return np.array(out, np.int8)


def test_durations_match_the_loop_and_handle_never():
    t = np.arange(6)*.5
    for f in ([0, .2, .25, .5, .9, 1.], [0, 0, 0, 0, 0, 0], [0, .3, .4, .5, .6, .7], [.5, .6, .95, 1, 1, 1], [0, 1, 1, 1, 1, 1], [0, .25, .9, .5, .95, 1.]):
        c = series_cls(f); assert M.durations(M.committed_series(c), t) == M.loop_durations(c, t)
    c = series_cls([0, .25, .6, .9, 1., 1.]); d, t90 = M.durations(M.committed_series(c), t); assert d == pytest.approx(1.) and t90 == 1.5
    assert M.durations(M.committed_series(series_cls([0]*6)), t) == (None, None)
    assert M.durations(M.committed_series(series_cls([0, .3, .5, .5, .5, .5])), t) == (None, None)


def test_threshold_times_take_the_first_crossing_and_exact_values_count():
    assert M.first_time(np.array([0, .5, .9, .2, .95]), np.arange(5.), .9) == 2. and M.first_time(np.array([.23, .5]), np.arange(2.), .23) == 0.


def test_other_and_coactive_cells_are_not_committed():
    assert M.committed_series(np.array([[[0, 1, 2, 3]]]))[0] == .5


def test_lineage_and_share_rules():
    end = np.array([[0]*3+[1]*13, [0]*8+[1]*8, [0]*16, [2]*16]); assert M.both_fraction(end) == .5 and M.n_share_ok(end) == .25
    assert M.both_fraction(np.array([[0]*1+[1]*15])) == 0.


def test_gain_auc_direction_and_count():
    g = np.array([[1., 2, 3, 4], [1, 2, 3, 4]]); e = np.array([[0, 0, 1, 1], [0, 0, 0, 0]]); assert M.gain_auc(e, g) == (1., 1) and M.gain_auc(np.array([[1, 1, 0, 0]]), g[:1]) == (0., 1)
    assert M.gain_auc(e[1:], g[1:]) == (None, 0)


def test_order_uses_first_entries_and_needs_both_lineages():
    t = np.arange(5.); c = np.full((5, 2, 4), 2)
    c[1:, 0, :2] = 0; c[3:, 0, 2:] = 1; c[1:, 1, :] = 0
    assert M.order_fraction(c, t) == .5
    c2 = np.full((5, 1, 4), 2); c2[1:, 0, :2] = 1; c2[3:, 0, 2:] = 0; assert M.order_fraction(c2, t) == 0.


def test_kept_fraction_counts_only_committed_cells():
    assert M.kept_fraction([[0, 1, 2, 0]], [[0, 1, 1, 2]]) == pytest.approx(2/3) and M.kept_fraction([[2, 2]], [[0, 1]]) is None


def fake_case(end, times=None, cls=None, gains=None, n=2):
    T = np.array([0., 1., 2.]) if times is None else times; e = np.array(end, np.int8)
    c = np.stack([np.full_like(e, 2), e, e]) if cls is None else cls
    return dict(cls=np.stack([c, c]), times=T, gains=np.ones(e.shape) if gains is None else gains)


def test_items_apply_thresholds_at_both_levels():
    half = np.array([[0]*8+[1]*8]*24); g = np.tile(np.r_[np.full(8, .9), np.full(8, 1.1)], (24, 1)); none = np.full((24, 16), 2); T = np.array([0., 1., 2.])
    main = fake_case(half, T, gains=g); rv = dict(main, times=np.array([0., 60., 300.]))
    cases = {('kin2x0.5', 'b', 'main'): main, ('kin2x0.5', 'a', 'main'): main, ('none', 'b', 'main'): fake_case(none), ('kin2x0.5', 'b', 'revert'): rv}
    it = M.items(lambda t: cases[t]); v = it['level0']
    assert v['S1'] and v['S2'] and v['S3'] and v['S4'] and v['S5'] and v['S6'] and v['S7'] and not v['S8'] and v['S9'] and v['S10'] and it['level1']['S1']
    slow = fake_case(half, np.array([0., 1., 2.]), gains=g); slow['times'] = np.array([0., 9., 10.]); cases[('kin2x0.5', 'b', 'main')] = slow; v = M.items(lambda t: cases[t])['level0']; assert v['S1'] and not v['S3']
    allN = np.zeros((24, 16), int); cases[('kin2x0.5', 'b', 'main')] = fake_case(allN, gains=g); v = M.items(lambda t: cases[t])['level0']; assert not v['S4'] and not v['S6'] and not v['S7']
    weak = np.tile(np.r_[np.linspace(.8, 1.2, 8), np.linspace(.85, 1.25, 8)], (24, 1)); cases[('kin2x0.5', 'b', 'main')] = fake_case(half, gains=weak)
    v = M.items(lambda t: cases[t])['level0']; assert .5 < v['values']['b']['gain_auc'] < .9 and not v['S6'] and v['S4']         # S6 needs the 0.90 line
    cases[('kin2x0.5', 'b', 'main')] = main; cases[('kin2x0.5', 'a', 'main')] = fake_case(allN); v = M.items(lambda t: cases[t])['level0']; assert v['S4'] and not v['S5']    # S5 reads arm a
    cases[('kin2x0.5', 'a', 'main')] = main
    cases[('kin2x0.5', 'b', 'main')] = main; cases[('none', 'b', 'main')] = main; assert not M.items(lambda t: cases[t])['level0']['S10']
    rv2 = dict(rv); c = rv['cls'].copy(); c[:, 2] = 2; rv2['cls'] = c; cases[('kin2x0.5', 'b', 'revert')] = rv2; assert not M.items(lambda t: cases[t])['level0']['S9']


def test_s6_needs_enough_evaluable_histories():
    half = np.array([[0]*8+[1]*8]*11+[[0]*16]*13); g = np.tile(np.r_[np.full(8, .9), np.full(8, 1.1)], (24, 1)); m = fake_case(half, gains=g)
    cases = {('kin2x0.5', 'b', 'main'): m, ('kin2x0.5', 'a', 'main'): m, ('none', 'b', 'main'): fake_case(np.full((24, 16), 2)), ('kin2x0.5', 'b', 'revert'): dict(m, times=np.array([0., 60., 300.]))}
    assert not M.items(lambda t: cases[t])['level0']['S6']


def gate_rows(tail=True, band=0):
    e = [[0]*8+[1]*8]; lv = lambda i, c: dict(level=i, end_cls=c, noise_end_cls=c, end_G=[[1.]*16], end_N=[[1.]*16], constant_tail=tail, budget=1e-14, hit_fraction=0., projection_rate=0.)
    f = [[0]*(8-band)+[1]*(8+band)]; return [dict(task=['kin2x0.5', 'b', 'main'], levels=[lv(0, e), lv(1, f)])]


def test_gates_flag_each_failure():
    s = M.start_point(); g, v = M.gates(gate_rows(), [], s, None); assert all(g.values())
    assert not M.gates(gate_rows(tail=False), [], s, None)[0]['constant_tail'] and not M.gates(gate_rows(band=1), [], s, None)[0]['fine_coarse_end']
    ref = dict(case=['x'], success=dict(BDF=True, Radau=True), solver_difference=1e-7, em_difference=[.01, .02], em_endpoint=[1e-9, 1e-9], end_classes_equal=[True, True], class_agreement=[1., 1.], order_ratio=2.)
    assert all(M.gates(gate_rows(), [ref], s, None)[0].values())
    assert not M.gates(gate_rows(), [dict(ref, solver_difference=2e-6)], s, None)[0]['reference_solver'] and not M.gates(gate_rows(), [dict(ref, em_endpoint=[1e-3, 3e-3])], s, None)[0]['reference_endpoint']
    assert not M.gates(gate_rows(), [dict(ref, success=dict(BDF=True, Radau=False))], s, None)[0]['reference_solver']
    for k, v, gate in (('end_classes_equal', [True, False], 'reference_endpoint'), ('class_agreement', [1., .98], 'reference_class_agreement'), ('order_ratio', 1.1, 'reference_order'), ('order_ratio', 3., 'reference_order')):
        assert not M.gates(gate_rows(), [dict(ref, **{k: v})], s, None)[0][gate]
    assert M.gates(gate_rows(), [dict(ref, order_ratio=None)], s, None)[0]['reference_order']
    assert not M.gates(gate_rows(), [], dict(s, residual=1e-6), None)[0]['start_residual']


def test_prefix_identity_detects_a_changed_prefix():
    a = dict(times=np.array([0., 60., 61.]), GN=np.ones((2, 3, 1, 1, 2)), cls=np.zeros((2, 3, 1, 1))); b = {k: v.copy() for k, v in a.items()}; b['GN'][:, 2] = 9
    get = lambda t: b if t[2] == 'revert' else a
    assert M.prefix_identity(get); b['GN'][0, 1] = 2; assert not M.prefix_identity(get)


def test_run_refuses_without_or_with_changed_registration(tmp_path, monkeypatch):
    monkeypatch.setattr(M, 'PROTOCOL', tmp_path/'p.json')
    with pytest.raises(SystemExit, match='not registered'): M.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    (tmp_path/'p.json').write_text('{"input_sha256": {}}')
    with pytest.raises(SystemExit, match='inputs differ'): M.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    assert not (tmp_path/'o').exists()


def test_full_run_path_on_short_runs(tmp_path, monkeypatch):
    monkeypatch.setattr(M, 'NOISE_UNITS', 2); monkeypatch.setattr(M, 'TAIL_UNITS', 2); monkeypatch.setattr(M, 'HISTORIES', 2)
    monkeypatch.setattr(M, 'tasks', lambda: [('kin2x0.5', 'a', 'main'), ('kin2x0.5', 'b', 'main'), ('none', 'b', 'main'), ('kin2x0.5', 'c', 'main'), ('none', 'c', 'main'), ('kin2x0.5', 'b', 'revert')])
    monkeypatch.setattr(M, 'KINETICS', ('none', 'kin2x0.5')); monkeypatch.setattr(M, 'REFERENCES', ()); monkeypatch.setattr(M, 'EXTRA', (('kin2x0.5', 'b', 'revert'),))
    rb = M.run_batch; monkeypatch.setattr(M, 'run_batch', lambda t, h, d, **k: rb(t, h, d, seed=5, noise_units=2, total_units=4))
    monkeypatch.setattr(M, 'kinetics_at', lambda form, fac, t, revert_at=2, _k=M.kinetics_at: _k(form, fac, t, 2))
    p = tmp_path/'p.json'; p.write_text(json.dumps(dict(input_sha256={str(q): M.sha(q) for q in M.input_paths()}))); monkeypatch.setattr(M, 'PROTOCOL', p)
    r = M.main(['--mode', 'run', '--output', str(tmp_path/'o'), '--workers', '2'])
    assert not r['failures'] and r['gates']['replay_identity'] and r['gates']['two_implementations'] and r['gates']['complete'] and set(r['items'])|{'checks_pass'} == set(S.ITEMS)
    res = json.loads((tmp_path/'o/result.json').read_text()); assert set(res['all_batches']) == {M.name_of(t) for t in M.tasks()}
    S.main(str(tmp_path/'o'), forecasts={k: .5 for k in S.ITEMS})
    with pytest.raises(FileExistsError): M.main(['--mode', 'run', '--output', str(tmp_path/'o')])


def test_failures_are_preserved_and_unqualify(tmp_path, monkeypatch):
    monkeypatch.setattr(M, 'execute', lambda *a: ([], [], [dict(job=['batch'], error='boom')])); p = tmp_path/'p.json'
    p.write_text(json.dumps(dict(input_sha256={str(q): M.sha(q) for q in M.input_paths()}))); monkeypatch.setattr(M, 'PROTOCOL', p)
    r = M.main(['--mode', 'run', '--output', str(tmp_path/'o')]); assert not r['qualified'] and r['failures']
    with pytest.raises(SystemExit): S.main(str(tmp_path/'o'), forecasts={k: .5 for k in S.ITEMS})


def test_scorer_readings():
    it = dict.fromkeys(S.ITEMS, False); assert any('S2 fails' in r for r in S.reading(it)) and any('switch must persist' in r for r in S.reading(it))
    it = dict.fromkeys(S.ITEMS, True); r = S.reading(it); assert any('24 h window and keeps both' in v and '8 h' in v for v in r) and any('readout of pre-set gain' in v for v in r) and any('both hold' in v for v in r)
    with pytest.raises(SystemExit): S.brier({'S1': .5}, it)
    assert S.brier(dict.fromkeys(S.ITEMS, 1.), it) == 0.
