import importlib.util
import json
import math

import numpy as np
import pytest

from benchmarks.stage_response import calibrated_formation_check as F

spec = importlib.util.spec_from_file_location('score_cf', F.REPO/'archive/study-launches/2026-11-24-calibrated-formation-check/design/score_calibrated_formation.py')
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
LIM = dict(sum0=1., move=.3, exit=.3, exitG=.2)


def tree(divide_at=30, lose=None):
    """One founder for 65 frames; optional division, optional loss of daughter B at a frame; one unrelated track."""
    names, edges, children, frames = [], [], [], []
    def add(f, k):
        names.append(f'{f:03d}_{k}'); frames.append(f); children.append([]); return len(names)-1
    prev = [add(10, 0)]
    for f in range(11, 75):
        new = []
        for j, p in enumerate(prev):
            for k in ((0, 1) if f == 10+divide_at else (j,)):
                if lose is not None and k == 1 and f >= lose: continue
                i = add(f, k); edges.append((p, i)); children[p].append(i); new.append(i)
        prev = new
    other = add(10, 9)
    x = np.random.default_rng(0).uniform(100, 200, (len(names), 2))
    return dict(unit='NG-5', names=np.array(names), frames=np.array(frames), children=children, markers=x, flags=np.zeros(len(names), bool),
                spec=dict(file='f.npz', quality_intervals=[]), entry=10), np.array(edges), other


def save_upstream(tmp_path, monkeypatch, m, edges, x=None):
    x = m['markers'] if x is None else x
    np.savez(tmp_path/'f.npz', Name=m['names'], Nanog_raw=x[:, 0], Gata6_raw=x[:, 1], edge_index=edges[:, ::-1])
    monkeypatch.setattr(F, 'UPSTREAM', tmp_path)


def test_branches_follow_both_daughters_with_split_weight():
    m, _, _ = tree(); b = F.branches(m, [0])
    assert b['X'].shape == (17, 2, 2) and b['w'].tolist() == [.5, .5]
    assert np.array_equal(b['X'][:8, 0], b['X'][:8, 1]) and not np.array_equal(b['X'][8], b['X'][8, ::-1])
    i = [k for k, n in enumerate(m['names']) if n == '074_0'][0]
    assert np.array_equal(b['X'][16, 0], m['markers'][i])
    assert F.coverage(b) == (1., 0.)


def test_lost_branches_stay_in_the_denominator():
    m, _, other = tree(lose=60); b = F.branches(m, [0, other])
    assert b['w'].tolist() == [.5] and b['lost'] == {0: .5, other: 1.}
    assert F.coverage(b) == (.25, 0.)


def test_recount_agrees_and_detects_changes(tmp_path, monkeypatch):
    m, e, other = tree(lose=60); b = F.branches(m, [0, other]); save_upstream(tmp_path, monkeypatch, m, e)
    assert F.recount_matches(m, b)
    x = m['markers'].copy(); x[[k for k, n in enumerate(m['names']) if n == '070_0'][0], 1] += 1e-3
    save_upstream(tmp_path, monkeypatch, m, e, x); assert not F.recount_matches(m, b)
    save_upstream(tmp_path, monkeypatch, m, e); b['w'] = b['w']*2
    assert not F.recount_matches(m, b)


def test_recount_treats_flagged_frames_as_missing(tmp_path, monkeypatch):
    m, e, _ = tree(); m['spec']['quality_intervals'] = [[10, 13]]; m['markers'] = m['markers'].copy()
    raw = m['markers'].copy(); m['markers'][(m['frames'] >= 10) & (m['frames'] <= 13)] = np.nan
    save_upstream(tmp_path, monkeypatch, m, e, raw); b = F.branches(m, [0])
    assert np.isnan(b['X'][0]).all() and F.recount_matches(m, b) and F.scorable(b['X']).all()


def test_scorable_needs_two_joint_readings_at_each_end():
    p = np.zeros((17, 4, 2)); p[0, 1, 0] = np.nan; p[[0, 1], 2, 1] = np.nan; p[[14, 16], 3] = np.nan
    assert F.scorable(p).tolist() == [True, True, False, False]


def test_summary_matches_loop_with_weights_and_gaps():
    rng = np.random.default_rng(3)
    for _ in range(30):
        n = rng.integers(1, 15); p = rng.normal((.6, .4), .5, (17, n, 2)); p[rng.random(p.shape) < .1] = np.nan; w = rng.choice([.25, .5, 1.], n)
        assert F.same(F.summary(p, w), F.loop_summary(p, w))
    assert F.same(F.summary(np.full((17, 2, 2), np.nan)), F.loop_summary(np.full((17, 2, 2), np.nan)))


def path(d0, d1):
    p = np.zeros((17, len(d0), 2)); p[:8, :, 0] = d0; p[8:, :, 0] = d1; return p


def test_exit_lines_and_denominator():
    s = F.summary(path([0, 0, .5, -.5, .49], [.5, -.5, -1, 1, .49]), np.array([1, .5, 1, 1, .5]))
    assert s['unresolved'] == 2. and s['exitN'] == .5 and s['exitG'] == .25 and s['exit'] == .75
    assert F.summary(path([1., -1.], [0., 0.]))['exit'] == 0.


def test_movement_and_common_drift():
    s = F.summary(path([0, 0, 0], [.4, .4, .4])); assert s['move'] == pytest.approx(.4) and s['move_demeaned'] == pytest.approx(0)
    s = F.summary(path([0, 0], [.4, -.4])); assert s['move_demeaned'] == pytest.approx(.4) and s['spread'] == pytest.approx(.4)


def test_position_gain_acts_about_the_floor():
    lo, hi = np.array([130., 130.]), np.array([180., 150.])
    assert F.position(np.array([180., 150.]), lo, hi).tolist() == [1., 1.]
    p = F.position(np.array([F.FLOOR, 160.5]), lo, hi, (1.25, .8)); assert p[0] == pytest.approx((F.FLOOR-130)/50) and p[1] == pytest.approx((152.5-130)/20)


def test_label_anchors_use_class_medians_and_skip_dp():
    x = np.array([[190., 130.]]*3+[[140., 150.]]*3+[[500., 500.]])
    a = F.label_anchors(dict(markers=x, terminal=np.arange(7), labels=['EPI-1', 'EPI-2', 'EPI-1', 'PE', 'PE', 'PE', 'DP']))
    assert a['low'].tolist() == [140., 130.] and a['high'].tolist() == [190., 150.]
    assert (a['epi'], a['pe'], a['epi_called'], a['pe_called'], a['epi_wrong'], a['pe_wrong']) == (3, 3, 3, 3, 0, 0)


def test_jitter_recovers_planted_reading_noise():
    n = 400; rng = np.random.default_rng(4); frames = np.tile(np.arange(9), n); idx = np.arange(9*n)
    ch = [[int(i)+1] if f < 8 else [] for i, f in zip(idx, frames)]; x = 100+frames[:, None]*2.+rng.normal(size=(9*n, 2))*[3., 5.]
    j = F.jitter(dict(icm=np.ones(9*n, bool), frames=frames, children=ch, markers=x, flags=np.zeros(9*n, bool)))
    assert j == pytest.approx([3., 5.], rel=.15)


def test_limits_take_the_stricter_age():
    t = {10: {k: [1., 2., 3.] for k in F.NAMES}, 50: {k: [.5, 2., 4.] for k in F.NAMES}}
    assert F.limits(t) == dict(sum0=.5, move=4., exit=4., exitG=4.)


def test_reference_is_reproducible_and_noise_widens_it():
    pos = np.random.default_rng(0).normal((.8, .5), .05, (2, 2, 3, 17, 6, 16, 2)); a = [np.array([.1, .1])]*2
    r = F.reference(pos, a, (4, 3), 10, 2.3, draws=40); assert np.array_equal(r, F.reference(pos, a, (4, 3), 10, 2.3, draws=40))
    big = F.reference(pos, [3*v for v in a], (4, 3), 10, 2.3, draws=40); k = F.NAMES.index('move')
    assert big[:, k].mean() > r[:, k].mean()


def test_noise_scales_with_gain():
    a = dict(low=np.array([0., 0.]), high=np.array([50., 25.])); j = {'NG-5': np.array([5., 5.]), 'NG-7': np.array([2.5, 2.5])}
    s = F.noise_sd(j, a, (1.25, .8)); assert s[0] == pytest.approx([.125, .16]) and s[1] == pytest.approx([.0625, .08])


def stats(**k):
    return {**dict.fromkeys(F.NAMES, 0.), 'unresolved': 5., **k}


def test_items_are_strict_and_need_enough_unresolved_cells():
    per = {u: stats(sum0=1., move=.3, exit=.3, exitG=.2) for u in F.TEST}
    assert not any(F.items_for(per, LIM)[0].values())
    per = {u: stats(sum0=.9, move=.4, exit=.6, exitN=.3, exitG=.3) for u in F.TEST}
    assert all(F.items_for(per, LIM)[0].values())
    per['NG-7']['unresolved'] = 2.9; it, _, ok = F.items_for(per, LIM)
    assert not ok and it == dict(F1=True, F2=True, F3=False, F4=False, F5=False)
    per['NG-7'].update(unresolved=5., exitG=0.); it = F.items_for(per, LIM)[0]; assert it['F3'] and not it['F5']


def test_unavailable_embryo_holds_nothing():
    per = {u: dict.fromkeys(F.NAMES, math.nan) for u in F.TEST}
    assert not any(F.items_for(per, LIM)[0].values())


def test_robust_requires_all_nine():
    X = np.full((17, 4, 2), 150.); t = {u: dict(X=X, w=np.ones(4)) for u in F.TEST}
    an = dict(low=np.array([137., 130.]), high=np.array([187., 154.])); lim = {F.gain_key(g): dict(LIM, sum0=99.) for g in F.combos()}
    it, grid = F.score_movies(t, an, lim); assert it['F1_nominal'] and it['F1_robust'] and len(grid) == 9
    lim['N1.25_G0.8']['sum0'] = -99.; it, _ = F.score_movies(t, an, lim); assert it['F1_nominal'] and not it['F1_robust']


def test_planted_recovery_passes_and_fails_when_limits_are_wrong():
    sd = [np.array([.1, .1])]*2; assert F.planted_recovery(dict(sum0=1.08, move=.27, exit=.31, exitG=.18), sd)[0]
    assert not F.planted_recovery(dict(sum0=9., move=.27, exit=.31, exitG=.18), sd)[0]


@pytest.mark.parametrize('unit', ['NG-1', 'NG-3', 'NG-4', 'NG-6'])
def test_closed_recordings_are_refused_before_any_array_is_opened(unit, monkeypatch):
    monkeypatch.setattr(F.np, 'load', lambda *a, **k: pytest.fail('opened'))
    with pytest.raises(ValueError, match='not an open recording'):
        F.load_movie(unit)


def test_input_paths_exclude_closed_recordings():
    assert not any(u in str(p) for p in F.input_paths() for u in ('NG-1', 'NG-3', 'NG-4', 'NG-6'))


def test_annotation_rejects_ambiguous_sources(tmp_path, monkeypatch):
    f = tmp_path/'a.m'; monkeypatch.setattr(F, 'AUTHOR', f); sec = "Tree = load('x.mat');\nTree.final_ICM_names = {'001_1','001_2'};\n"
    f.write_text(sec+"Tree = load('y.mat');\nTree.final_ICM_names = {'009_9'};"); assert F.annotation('x.npz') == (['001_1', '001_2'], [])
    with pytest.raises(ValueError): F.annotation('x.npz', need_labels=True)
    f.write_text(sec*2)
    with pytest.raises(ValueError): F.annotation('x.npz')


def test_surrogate_keeps_gaps_and_replaces_every_value():
    x = np.full((17, 3, 2), 150.); x[2, 1] = np.nan; s = F.surrogate({'NG-5': dict(X=x, w=np.ones(3))}, 1)['NG-5']['X']
    assert np.array_equal(np.isnan(s), np.isnan(x)) and not np.any(s == x)


def test_run_refuses_without_or_with_changed_registration(tmp_path, monkeypatch):
    out = tmp_path/'o'; monkeypatch.setattr(F, 'PROTOCOL', tmp_path/'p.json')
    with pytest.raises(SystemExit, match='not registered'): F.main(['--mode', 'run', '--output', str(out)])
    (tmp_path/'p.json').write_text('{"input_sha256": {}}')
    with pytest.raises(SystemExit, match='inputs differ'): F.main(['--mode', 'run', '--output', str(out)])
    assert not out.exists()


def small(monkeypatch):
    ref = F.reference
    monkeypatch.setattr(F, 'reference', lambda pos, sd, f, a, h, level=0, draws=0, seed=F.SEED, self_anchor=False:
                        ref(pos, sd, f, a, h, level, 25, seed, self_anchor))


def spy_on_positions(monkeypatch):
    """Fail if real founder readings ever reach a scoring step."""
    real = []; br = F.branches
    def keep(m, f):
        b = br(m, f); real.append(b['X']); return b
    def check(x):
        assert not any(x.shape == r.shape and np.allclose(x, r, equal_nan=True) for r in real)
    pos, summ = F.position, F.summary
    monkeypatch.setattr(F, 'branches', keep)
    monkeypatch.setattr(F, 'position', lambda x, *a, **k: (check(x), pos(x, *a, **k))[1])
    monkeypatch.setattr(F, 'summary', lambda p, w=None: (check(p), summ(p, w))[1])
    return real


needs_data = pytest.mark.skipif(not F.CIRCUIT.exists(), reason='data drive absent')


@needs_data
def test_smoke_never_scores_real_founders(monkeypatch, capsys):
    small(monkeypatch); real = spy_on_positions(monkeypatch); F.main(['--mode', 'smoke'])
    c = json.loads(capsys.readouterr().out); assert real and set(c) == {'checks', 'seconds'} and c['checks']['recount']


@needs_data
def test_values_mode_never_scores_real_founders(monkeypatch):
    small(monkeypatch); spy_on_positions(monkeypatch); v = F.registration_values(); assert len(v['limits']) == 9


@needs_data
def test_full_run_path_on_invented_movie_values(tmp_path, monkeypatch, capsys):
    small(monkeypatch); real = F.branches; n = [0]
    def fake(m, f):
        n[0] += 1; return F.surrogate({'u': real(m, f)}, n[0])['u']
    monkeypatch.setattr(F, 'branches', fake); monkeypatch.setattr(F, 'recount_matches', lambda *a: True)
    proto = tmp_path/'p.json'; monkeypatch.setattr(F, 'PROTOCOL', proto); v = F.registration_values()
    proto.write_text(json.dumps(dict(input_sha256=v['input_sha256'], registered_values=F.finite(v), forecast_probabilities={k: .5 for k in S.ITEMS})))
    r = F.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    assert all(r['checks'][k] for k in ('anchors', 'limits', 'jitter', 'label_calls', 'replay', 'two_implementations', 'weights'))
    saved = json.loads((tmp_path/'o/result.json').read_text()); assert set(saved['items'])|{'checks_pass'} == set(S.ITEMS)
    S.main(tmp_path/'o', proto); assert 'Brier' in capsys.readouterr().out
    with pytest.raises(FileExistsError): F.main(['--mode', 'run', '--output', str(tmp_path/'o')])
    v['limits']['N1_G1']['exit'] += 1e-3; proto.write_text(json.dumps(dict(input_sha256=v['input_sha256'], registered_values=F.finite(v))))
    assert not F.main(['--mode', 'run', '--output', str(tmp_path/'o2')])['qualified']


def test_scorer_reading_and_brier():
    it = {k: False for k in S.ITEMS}; assert 'no detectable difference' in S.reading(it)[1]
    it.update(F2_nominal=True); assert 'calibration-dependent' in S.reading(it)[1]
    it.update(F2_robust=True); assert 'F2 only' in S.reading(it)[1]
    it.update(F3_nominal=True, F3_robust=True, F1_nominal=True); r = S.reading(it); assert 'move farther' in r[1] and 'depends on reporter gain' in r[0]
    assert S.brier({k: .5 for k in S.ITEMS}, it) == pytest.approx(.25)
    with pytest.raises(SystemExit): S.brier({'F1_nominal': .5}, it)


def comparer():
    sp = importlib.util.spec_from_file_location('cmp_cf', F.REPO/'archive/study-launches/2026-11-24-calibrated-formation-check/design/compare_with_codex.py')
    m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m


def test_comparison_detects_differences_and_rescores_with_fixed_limits():
    C = comparer(); per = {u: stats(sum0=.5, exit=.4) for u in F.TEST}
    mine = dict(grid={F.gain_key(g): dict(embryos=per, mean=stats(sum0=.5, exit=.4, exitG=.1, move=.1)) for g in F.combos()},
                limits={F.gain_key(g): LIM for g in F.combos()},
                items={f'F{i}_{k}': False for i in range(1, 5) for k in ('nominal', 'robust')} | {'F5_nominal': False})
    codex = dict(embryos={u: {f'L_{a:g}_{b:g}': {x: per[u][y] for x, y in C.NAMES.items()} for a, b in F.combos()} for u in F.TEST},
                 decisions={k: dict(nominal=True, robust=False) for k in C.LIMITS}, F5=True)
    r = C.compare(mine, codex); assert r['agree'] and r['statistics'] == 9*2*9 and not r['unavailable']
    assert r['verdicts']['F1']['mine_robust_fixed_limits'] and r['verdicts']['F3']['mine_robust_fixed_limits'] and not r['verdicts']['F2']['mine_robust_fixed_limits']
    codex['embryos']['NG-7']['L_0.8_1.25']['exit'] += 1e-3; r = C.compare(mine, codex)
    assert not r['agree'] and r['worst'] == ('N0.8_G1.25', 'NG-7', 'exit')
    codex['embryos']['NG-5']['L_1_1']['exit_N'] = None; assert C.compare(mine, codex)['unavailable'] == [('N1_G1', 'NG-5', 'exit_N')]
