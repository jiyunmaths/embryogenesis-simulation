import importlib.util
import json
import math

import numpy as np
import pytest

from benchmarks.stage_response import calibrated_formation_check as C
from benchmarks.stage_response import own_level_formation_check as O

P = C.REPO/'archive/study-launches/2026-11-24-own-level-formation-check/design/score_own_level.py'
spec = importlib.util.spec_from_file_location('score_ol', P); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
J = np.array([3., 3.])


def planted(n=20, low=.25, sd=.2, seed=0):
    rng = np.random.default_rng(seed); v = np.ones((n, 2)); v[:n//2, 1] = low; v[n//2:, 0] = low
    return 50*v*np.exp(rng.normal(size=v.shape)*sd)


def test_split_finds_planted_sides_and_matches_brute_force():
    x = planted(); assert O.split(x).tolist() == [True]*10+[False]*10
    rng = np.random.default_rng(2)
    for _ in range(40):
        x = np.exp(rng.normal(size=(rng.integers(4, 24), 2))); p, side = O.loop_levels(x, [1e-6]*2)
        r = O.levels(x, np.array([1e-6]*2)); assert side == r['side'].tolist() and p == r['passes']


def test_split_is_unchanged_by_channel_gains():
    x = planted(seed=3); assert np.array_equal(O.split(x), O.split(x*np.array([7., .3])))


def test_levels_are_group_medians_with_opposite_channels():
    r = O.levels(planted(sd=0.), np.array([1., 1.])); assert r['passes'] and r['low'].tolist() == [12.5, 12.5] and r['high'].tolist() == [50., 50.]


@pytest.mark.parametrize('x', [np.full((20, 2), 50.), np.column_stack([np.r_[np.full(10, 50.), np.full(10, 12.)], np.r_[np.full(10, 50.), np.full(10, 12.)]])])
def test_uniform_or_same_direction_populations_supply_no_levels(x):
    x = x*np.exp(np.random.default_rng(1).normal(size=x.shape)*.05); assert not O.levels(x, np.array([1., 1.]))['passes']


def test_rule_needs_group_size_ratio_and_gap():
    x = planted(sd=0.); assert O.levels(x, np.array([1., 1.]))['passes']
    r = O.levels(x, np.array([15., 15.])); assert (r['ratio'] <= O.MAX_RATIO).all() and not r['passes']    # gap 2.3 SE only
    assert not O.levels(planted(low=.7, sd=0.), np.array([1., 1.]))['passes']           # ratio too close to 1
    few = np.r_[planted(sd=0.)[:10], planted(sd=0.)[10:12]]; assert not O.levels(few, np.array([1., 1.]))['passes']   # two cells on one side


def test_constant_channels_do_not_crash():
    assert not O.levels(np.full((9, 2), 5.), np.array([1., 1.]))['passes'] and O.loop_levels(np.full((9, 2), 5.), [1., 1.])[0] is False


def test_part_a_requires_all_three_floors():
    x = planted(sd=.1)+120.; a = O.part_a((x, np.full(20, 2)), np.array([120., 120.]), J*.1); assert a['passes'] and a['agree'] and a['n'] == 20
    tight = planted(sd=0., low=.49)+120.                                                 # passes at one floor, not at all three
    a = O.part_a((tight, np.full(20, 2)), np.array([120., 120.]), J*.1); got = [v['passes'] for v in a['floors'].values()]
    assert any(got) and not all(got) and not a['passes']


def test_part_a_drops_cells_without_readings():
    x = planted(sd=.1)+120.; n = np.full(20, 2); x[3] = np.nan; n[3] = 0; a = O.part_a((x, n), np.array([120., 120.]), J*.1)
    assert a['n'] == 19 and not a['keep'][3]


def movie_for_terminal():
    names = ['001_a', '002_a', '003_a', '004_a', '004_b', '005_a', '005_b', '006_b']
    edges = [(0, 1), (1, 2), (2, 3), (2, 4), (3, 5), (4, 6), (6, 7)]
    return names, edges


def test_terminal_readings_stop_at_a_division_and_at_two_hours():
    frames = np.array([1, 2, 3, 4, 4, 5, 5, 6]); parents = np.array([-1, 0, 1, 2, 2, 3, 4, 6]); children = [[1], [2], [3, 4], [5], [6], [], [7], []]
    x = np.arange(16, dtype=float).reshape(8, 2)
    m = dict(terminal=np.array([7]), frames=frames, parents=parents, children=children, markers=x)
    v, n = O.terminal_readings(m); assert n.tolist() == [3] and np.allclose(v[0], x[[4, 6, 7]].mean(0))      # 6, 5, 4 then the division at 3
    m2 = dict(terminal=np.array([2]), frames=np.array([0, 8, 9]), parents=np.array([-1, 0, 1]), children=[[1], [2], []], markers=np.ones((3, 2)))
    assert O.terminal_readings(m2)[1].tolist() == [2]                                     # frame 0 is outside the last eight


def test_walk_matches_branches_and_continues_past_16_h():
    import tests.test_calibrated_formation_check as T
    m, _, _ = T.tree(); b = C.branches(m, [0]); X, w = O.walk(m, [0], 16)
    assert np.array_equal(X, b['X']) and np.array_equal(w, b['w'])
    assert O.walk(m, [0], 8)[0].shape == (9, 2, 2)


def track(a, b, n=1):
    X = np.zeros((C.HOURS, n, 2)); X[:8] = a; X[8:] = b; return X+120.


FL = np.array([120., 120.])


def cls(a, b, f=1.5, jit=.1):
    s = O.fold_summary(track(a, b), np.ones(1), FL, np.array([jit, jit]), f); return {k: s[k] for k in O.CLASSES}


@pytest.mark.parametrize('b,which', [((100, 100), 'corise'), ((40, 10), 'lossG'), ((10, 40), 'lossN'), ((40, 100), 'riseG'), ((40, 40), None), ((10, 10), None), ((100, 40), None)])
def test_fold_classes_are_exclusive_and_named(b, which):
    s = cls((40, 40), b); assert [k for k, v in s.items() if v] == ([which] if which else [])


def test_fold_boundaries_and_factor():
    assert cls((40, 40), (60, 60))['corise'] == 1 and cls((40, 40), (60, 60), 2.)['corise'] == 0 and cls((40, 40), (80, 80), 2.)['corise'] == 1
    assert cls((60, 60), (60, 40))['lossG'] == 1 and cls((80, 80), (80, 41))['lossG'] == 1 and cls((80, 80), (80, 41), 2.)['lossG'] == 0


def test_gain_cancels_and_offset_does_not():
    X = track((40, 40), (70, 70)); w = np.ones(1); j = np.array([1., 1.])
    for g in (.5, 3.):
        Y = 120+g*(X-120); assert O.fold_summary(Y, w, FL, g*j, 1.5)['corise'] == O.fold_summary(X, w, FL, j, 1.5)['corise']
    assert O.fold_summary(X, w, FL-30, j, 1.5)['corise'] == 0 and O.fold_summary(X, w, FL, j, 1.5)['corise'] == 1


def test_low_entry_is_ineligible_and_leaves_the_denominator():
    X = np.concatenate([track((40, 40), (90, 90)), track((1, 40), (90, 90))], axis=1); s = O.fold_summary(X, np.array([1., .5]), FL, np.array([2., 2.]), 1.5)
    assert s['eligible'] == 1. and s['corise'] == 1. and s['weight'] == 1.5
    assert O.fold_summary(track((1, 1), (9, 9)), np.ones(1), FL, np.array([3., 3.]), 1.5) == dict({k: 0. for k in O.CLASSES}, eligible=0., weight=1.)


def test_unscorable_tracks_are_left_out():
    X = track((40, 40), (90, 90), 2); X[14:17, 1] = np.nan; X[0, 0] = np.nan
    s = O.fold_summary(X, np.ones(2), FL, np.array([.1, .1]), 1.5); assert s['weight'] == 1. and s['corise'] == 1.


def test_end_below_noise_is_clipped_not_negative():
    s = cls((40, 40), (40, -50), jit=1.); assert s['lossG'] == 1


def test_fold_loop_agrees_on_gaps_and_weights():
    rng = np.random.default_rng(7)
    for _ in range(40):
        n = int(rng.integers(1, 14)); X = 120+np.exp(rng.normal(3., .6, (C.HOURS, n, 2))); X[rng.random(X.shape) < .1] = np.nan; w = rng.choice([.25, .5, 1.], n)
        for f in O.FACTORS:
            a, b = O.fold_summary(X, w, FL+rng.choice([-4., 0., 4.]), np.array([2., 1.]), f), None
            fl = FL+2.; a = O.fold_summary(X, w, fl, np.array([2., 1.]), f); b = O.loop_fold_summary(X, w, fl, np.array([2., 1.]), f)
            assert all(abs(a[k]-b[k]) < 1e-12 for k in a)


def small_d(gain=1.):
    X = track((40, 40), (40, 40), 5)
    return dict(floor={u: FL for u in O.LEVELS}, jitter={u: np.array([1., 1.]) for u in O.LEVELS}, icm={u: np.arange(5) for u in O.MOVIES},
                tracks={u: dict(X=X, w=np.ones(5)) for u in O.MOVIES}, others={u: dict(X=X, w=np.ones(5)) for u in O.TEST})


LIM = {O.setting_key(s, f): dict(corise=0., lossG=.3, lossN=.2, riseG=.1) for s, f in O.settings()}


def test_lines_declare_a_minimum_and_items_are_strict():
    assert O.lines(dict(corise=0., lossG=.3, lossN=.2, riseG=.1)) == dict(corise=.25, lossG=.3, lossN=.2, riseG=.25)
    assert O.lines(dict(corise=.5, lossG=.3, lossN=.2, riseG=.4))['riseG'] == .4
    d = small_d(); it, grid = O.part_b(d, LIM); assert not any(it.values()) and len(grid) == 6
    up = {u: dict(X=track((40, 40), (100, 100), 5), w=np.ones(5)) for u in O.TEST}; it, _ = O.part_b(d, LIM, up); assert it['B1_nominal'] and it['B1_robust'] and not it['B4_nominal']


def test_robust_needs_every_setting_and_both_embryos_average():
    d = small_d(); up = {u: dict(X=track((40, 40), (70, 70), 5), w=np.ones(5)) for u in O.TEST}       # 1.75-fold: only f = 1.5
    it, _ = O.part_b(d, LIM, up); assert it['B1_nominal'] and not it['B1_robust']
    half = {'NG-5': up['NG-5'], 'NG-7': d['tracks']['NG-7']}; assert O.part_b(d, LIM, half)[1]['floor+0_f1.5']['mean']['corise'] == .5


def test_too_few_eligible_founders_hold_nothing():
    d = small_d(); up = {u: dict(X=track((40, 40), (100, 100), 2), w=np.ones(2)) for u in O.TEST}
    it, grid = O.part_b(d, LIM, up); assert not any(it.values()) and not grid['floor+0_f1.5']['available']


def test_b5_needs_the_other_founders_below_in_both_embryos():
    d = small_d(); up = {u: dict(X=track((40, 40), (100, 100), 5), w=np.ones(5)) for u in O.TEST}
    assert O.part_b5(d, up, d['others'])[1] and not O.part_b5(d, d['tracks'], d['others'])[1]
    one = dict(d['others']); one['NG-7'] = up['NG-7']; assert not O.part_b5(d, up, one)[1]


def test_part_c_is_unavailable_without_a_passing_embryo_and_scores_entry_only():
    d = small_d(); none = {u: dict(passes=False) for u in O.TEST}; assert O.part_c(d, none) == ({}, None)
    v = dict(passes=True, floors={'+0': dict(low=np.array([20., 20.]), high=np.array([60., 60.]))})
    out, c1 = O.part_c(d, {'NG-5': v, 'NG-7': dict(passes=False)}); assert out == {'NG-5': 1.} and c1 is False          # entry position 0.5 in both
    low = {u: dict(X=track((40, 25), (90, 90), 5), w=np.ones(5)) for u in O.TEST}; assert O.part_c(d, {'NG-5': v, 'NG-7': v}, low)[1] is True
    assert O.coexpressing_weight(low['NG-5']['X'], np.ones(5), FL, np.array([20., 20.]), np.array([60., 60.]))[0] == 0.


def test_scored_functions_ignore_the_end_for_part_c():
    d = small_d(); v = dict(passes=True, floors={'+0': dict(low=np.array([20., 20.]), high=np.array([60., 60.]))})
    a = {'NG-5': v, 'NG-7': v}; X = track((40, 40), (500, 500), 5); assert O.part_c(d, a, {u: dict(X=X, w=np.ones(5)) for u in O.TEST}) == O.part_c(d, a)


def test_reference_is_seeded_and_noise_changes_it():
    circ = np.exp(np.random.default_rng(0).normal(0, .3, (17, 6, 16, 2))); rel = [np.array([.1, .1])]*2
    a = O.reference(circ, rel, (5, 4), 1.5, 30, 3); assert not np.array_equal(a, O.reference(circ, [np.array([.4, .4])]*2, (5, 4), 1.5, 30, 3)); assert a.shape == (30, 4) and np.array_equal(a, O.reference(circ, rel, (5, 4), 1.5, 30, 3))


def test_relative_noise_depends_on_the_floor():
    d = small_d(); assert O.relative_noise(d, 0.)[0] == pytest.approx([1/40, 1/40]) and O.relative_noise(d, 4.)[0] == pytest.approx([1/36, 1/36])


def test_synthetic_checks_reject_a_wrong_line():
    d = small_d(); d['term'] = {u: dict(terminal=np.arange(20)) for u in O.LEVELS}; tm = {u: (np.array([50., 50.]), 2.) for u in O.LEVELS}
    ok, _ = O.synthetic_checks(d, LIM, tm, reps=60); assert ok['planted_recovery'] and ok['uniform_false_pass'] and ok['stationary']
    bad = {g: dict(corise=-1., lossG=-1., lossN=-1., riseG=-1.) for g in LIM}; assert not O.synthetic_checks(d, bad, tm, reps=20)[0]['stationary']


@pytest.mark.parametrize('unit', ['NG-1', 'NG-3', 'NG-6'])
def test_closed_recordings_are_refused_before_any_array_is_opened(unit, monkeypatch):
    monkeypatch.setattr(O.np, 'load', lambda *a, **k: pytest.fail('opened'))
    with pytest.raises(ValueError, match='not an open recording'):
        O.terminal_movie(unit)
    assert not any(unit in str(p) for p in O.input_paths())


def test_epi1_reads_only_the_named_embryo(tmp_path, monkeypatch):
    f = tmp_path/'a.m'; monkeypatch.setattr(C, 'AUTHOR', f)
    f.write_text("Tree = load('NG-4_graph_signal_t1_t160.mat');\nTree.final_EPI1_names = {'160_1','160_2'};\nTree = load('NG-5_graph_signal_t1_t176.mat');\nTree.final_EPI1_names = {};")
    assert O.epi1('NG-4') == ['160_1', '160_2'] and O.epi1('NG-5') == []


def test_surrogate_replaces_values_and_keeps_gaps():
    X = np.full((17, 3, 2), 150.); X[2, 1] = np.nan; d = dict(tracks={'NG-5': dict(X=X, w=np.ones(3))}, others={'NG-5': dict(X=X, w=np.ones(3))})
    t = O.surrogate(d)['tracks']['NG-5']['X']; assert np.array_equal(np.isnan(t), np.isnan(X)) and not np.any(t[~np.isnan(t)] == 150.)


def test_smoke_scores_no_real_terminal_or_track_value(monkeypatch, capsys):
    """Poison every real NG-4/5/7 marker after lineages and NG-2 are built: smoke must not notice."""
    real = O.prepare(); poison = {}
    d = dict(real); d['tracks'] = {u: dict(t, X=np.where(np.isfinite(t['X']), 1e9, np.nan)) if u != O.CONTROL else t for u, t in real['tracks'].items()}
    d['others'] = {u: dict(t, X=np.where(np.isfinite(t['X']), 1e9, np.nan)) for u, t in real['others'].items()}
    monkeypatch.setattr(O, 'prepare', lambda: d); monkeypatch.setattr(O, 'data_checks', lambda d: {})
    seen = []; fs = O.fold_summary; tr = O.terminal_readings
    monkeypatch.setattr(O, 'fold_summary', lambda X, *a, **k: (seen.append(float(np.nanmax(X))), fs(X, *a, **k))[1])
    monkeypatch.setattr(O, 'terminal_readings', lambda m: (seen.append(0.) if m['unit'] == O.CONTROL else pytest.fail('real terminal readings used'), tr(m))[1])
    O.main(['--mode', 'smoke']); assert seen and max(seen) < 1e8 and '"two_implementations": true' in capsys.readouterr().out


def test_values_mode_never_reads_an_end_window_or_a_test_terminal(monkeypatch, capsys):
    monkeypatch.setattr(O, 'terminal_readings', lambda m, _t=O.terminal_readings: _t(m) if m['unit'] == O.CONTROL else pytest.fail('terminal'))
    monkeypatch.setattr(O, 'part_b', lambda *a, **k: pytest.fail('part b')); monkeypatch.setattr(O, 'part_c', lambda *a, **k: pytest.fail('part c'))
    ref = O.reference; monkeypatch.setattr(O, 'reference', lambda c, r, n, f, draws, seed: ref(c, r, n, f, 20, seed))
    fs = O.fold_summary
    monkeypatch.setattr(O, 'fold_summary', lambda X, *a, **k: pytest.fail('movie track scored') if float(np.nanmax(X)) > 50 else fs(X, *a, **k))
    O.main(['--mode', 'values']); v = json.loads(capsys.readouterr().out); assert v['control_passes'] and set(v['limits']) == set(LIM) and len(v['input_sha256']) == 10


def test_run_refuses_without_or_with_changed_registration(tmp_path, monkeypatch):
    out = tmp_path/'o'; monkeypatch.setattr(O, 'PROTOCOL', tmp_path/'p.json')
    with pytest.raises(SystemExit, match='not registered'): O.main(['--mode', 'run', '--output', str(out)])
    (tmp_path/'p.json').write_text('{"input_sha256": {}}')
    with pytest.raises(SystemExit, match='inputs differ'): O.main(['--mode', 'run', '--output', str(out)])
    assert not out.exists()


def test_full_run_path_on_invented_values(tmp_path, monkeypatch):
    real = O.prepare(); rng = np.random.default_rng(5)
    fake = lambda t: dict(t, X=np.where(np.isfinite(t['X']), rng.normal((165., 145.), (12., 5.), t['X'].shape), np.nan))
    d = dict(real); d['tracks'] = {u: fake(t) if u != O.CONTROL else t for u, t in real['tracks'].items()}; d['others'] = {u: fake(t) for u, t in real['others'].items()}
    d['term'] = {u: (m if u == O.CONTROL else dict(m, markers=np.where(np.isfinite(m['markers']), rng.normal((165., 145.), (12., 5.), m['markers'].shape), np.nan)))
                 for u, m in real['term'].items()}
    monkeypatch.setattr(O, 'prepare', lambda: d); monkeypatch.setattr(O, 'data_checks', lambda d: dict(x=True)); monkeypatch.setattr(O, 'DRAWS', 30)
    lt = O.long_tracks(real); monkeypatch.setattr(O, 'long_tracks', lambda d: {u: (h, rng.normal((165., 145.), (12., 5.), X.shape), w) for u, (h, X, w) in lt.items()})
    al = O.all_limits; monkeypatch.setattr(O, 'all_limits', lambda c, d, draws=None, **k: al(c, d, 30, **k)); sc = O.synthetic_checks
    monkeypatch.setattr(O, 'synthetic_checks', lambda a, b, c: sc(a, b, c, reps=15))
    p = tmp_path/'p.json'; monkeypatch.setattr(O, 'PROTOCOL', p); val = dict(floor={u: d['floor'][u].tolist() for u in O.LEVELS}, jitter={u: d['jitter'][u].tolist() for u in O.LEVELS},
        entry_mean={u: O.entry_mean(d['tracks'][u]['X'], d['tracks'][u]['w'], d['floor'][u]).tolist() for u in O.TEST}, limits=O.all_limits(O.load_circuit()[0], d))
    p.write_text(json.dumps(dict(input_sha256={str(q): C.sha(q) for q in O.input_paths()}, registered_values=val)))
    O.main(['--mode', 'run', '--output', str(tmp_path/'o')]); r = json.loads((tmp_path/'o/result.json').read_text())
    assert r['checks']['floors'] and r['checks']['limits'] and r['checks']['two_implementations'] and set(r['items']) == set(S.ITEMS)-{'checks_pass'}
    assert (tmp_path/'o/branches.json').exists() and set(r['grid']) == set(LIM)
    S.main(str(tmp_path/'o'), forecasts={k: .5 for k in S.ITEMS})
    with pytest.raises(FileExistsError): O.main(['--mode', 'run', '--output', str(tmp_path/'o')])


def test_scorer_drops_c1_when_unavailable_and_reads_outcomes():
    it = dict.fromkeys([k for k in S.ITEMS if k not in ('checks_pass',)], False); it['C1'] = None
    assert 'C1' not in S.outcomes(it, True) and 'C1' in S.outcomes(dict(it, C1=True), True)
    r = S.reading(it); assert any('no measurable resolved levels' in v for v in r) and any('co-rise not established' in v for v in r)
    r = S.reading(dict(it, A2=True, B1_nominal=True, B1_robust=True, B5=True, C1=True)); assert any('supplies levels' in v for v in r) and any('better explanation' in v for v in r) and any('not coexpressing at entry' in v for v in r)
    r = S.reading(dict(it, A2=True, B4_nominal=True)); assert any('dependent' in v for v in r)
    with pytest.raises(SystemExit): S.brier({'A1': .5}, {'A1': True, 'A2': False})
    assert S.brier({'A1': .5}, {'A1': True}) == .25 and not math.isnan(.25)
